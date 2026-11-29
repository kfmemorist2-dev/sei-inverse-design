"""Catalog-level evidence/queue inventory; partial labels never imply full completion."""
import json,sqlite3,subprocess
from collections import Counter,defaultdict
from datetime import datetime,timezone
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
def main():
    raw=subprocess.check_output(['ssh','battery-server','cat <HPC_ROOT>/sei_inverse_design/campaigns/sei_continuous_GPU_20261116/*/status.json'],text=True)
    runtime={};decoder=json.JSONDecoder();remaining=raw.lstrip()
    while remaining:
        row,end=decoder.raw_decode(remaining);runtime[row['task']['id']]=row;remaining=remaining[end:].lstrip()
    workers=sorted({r['worker_job'] for r in runtime.values()})
    accounting=subprocess.check_output(['ssh','battery-server','sacct -X -n -P -j '+','.join(workers)+' -o JobIDRaw,State,ExitCode'],text=True)
    actual={v[0]:v[1:] for line in accounting.splitlines() if len(v:=line.strip().split('|'))>=3}
    queues=['sei_continuous_GPU_20261116','sei_catalog_missing_continuous_20261117','sei_large_crystal_continuous_20261117']
    packages={};queued=defaultdict(list);task_count=0;task_ids=set()
    for queue in queues:
        for task in json.loads((ROOT/'deployment'/queue/'tasks.json').read_bytes())['tasks']:
            if task['id'] in task_ids:continue
            task_ids.add(task['id'])
            task_count+=1;name=task['package']
            if name not in packages:packages[name]=json.loads((ROOT/'deployment'/name/'manifest.json').read_bytes())
            entry=packages[name]['materials'][task['index']];material=entry.get('material_id')
            if not material and entry.get('audit'):
                audit=json.loads((ROOT/'deployment'/name/entry['audit']).read_bytes());material=audit.get('material_id') or audit.get('source_case',{}).get('material_id')
            if material:
                state=runtime.get(task['id']);scheduler=actual.get(state['worker_job']) if state else None
                status='awaiting_claim'
                if state:
                    if state.get('finished_utc'):
                        status='terminal_requires_independent_review'
                    elif scheduler and scheduler[0] not in ('RUNNING','PENDING','COMPLETING'):
                        status='interrupted_requires_cause_review'
                    else:status='claimed_running'
                queued[material].append(dict(task=task['id'],queue=queue,property=task.get('property','parent_repair'),case=entry['case'],runtime_status=status,worker_status=state.get('stage') if state else None,scientific_worker_stage=state.get('scientific_worker_status',{}).get('stage') if state else None,scheduler_proof=scheduler))
    db=sqlite3.connect(ROOT/'results/crystal_database_v1/sei_crystal_phases.sqlite');db.row_factory=sqlite3.Row
    rows=[]
    for phase in db.execute('select * from single_phase order by formula,id').fetchall():
        calculations=db.execute('select id,calculation_type from calculation_record where single_phase_id=?',(phase['id'],)).fetchall()
        quantities=db.execute('select distinct o.quantity from property_observation o join calculation_record c on c.id=o.calculation_id where c.single_phase_id=?',(phase['id'],)).fetchall()
        row=dict(material_id=phase['id'],formula=phase['formula'],spacegroup=phase['spacegroup_number'],catalog_status=phase['status'],near_equivalent_to=phase['near_equivalent_to'],accepted_calculation_types=sorted({c['calculation_type'] for c in calculations}),accepted_quantities=sorted(q[0] for q in quantities),continuous_tasks=queued.get(phase['id'],[]),all_SEI_properties_complete=False)
        if phase['status']!='ordered_level0_only':row['action']='source_occupancy_composition_or_motif_review_before_DFT'
        elif not calculations and row['continuous_tasks']:row['action']='no_accepted_database_calculation_yet_continuous_GPU_tasks_submitted'
        elif not calculations:row['action']='dedicated_raw_or_missing_method_requires_case_review'
        elif row['continuous_tasks']:row['action']='partial_accepted_results_more_GPU_tasks_submitted'
        else:row['action']='partial_accepted_results_dedicated_followups_or_modeling_required'
        rows.append(row)
    db.close();ordered=[r for r in rows if r['catalog_status']=='ordered_level0_only'];missing=[r for r in ordered if not r['accepted_calculation_types']]
    report=dict(checked_utc=datetime.now(timezone.utc).isoformat(),catalog_structures=len(rows),ordered_structures=len(ordered),quarantined_structures=len(rows)-len(ordered),structures_with_any_accepted_calculation=sum(bool(r['accepted_calculation_types']) for r in ordered),ordered_without_any_accepted_calculation=len(missing),accepted_neutral_Level1_parents=sum('neutral_Level1_parent_and_sampled_electronic' in r['accepted_calculation_types'] for r in ordered),ordered_with_accepted_elastic_tensor=sum('Cij' in r['accepted_quantities'] for r in ordered),continuous_internal_tasks=task_count,all_SEI_parameters_complete=False,scope='192 current catalog source records; near-equivalent sources remain separate; submission and partial typed observations do not certify full properties',entries=rows)
    out=ROOT/'results/catalog_completion_inventory_20261117.json';out.write_text(json.dumps(report,indent=2,ensure_ascii=False),encoding='utf-8')
    lines=['# SEI 晶体结构未完成清单（2026-11-17）','',f"当前目录 {len(rows)} 份源结构：{len(ordered)} 份有序结构，{len(rows)-len(ordered)} 份待处理源结构。已有至少一种验收计算的有序结构 {report['structures_with_any_accepted_calculation']} 份；这不代表全部性质完成。连续队列内部共 {task_count} 项任务。",'', '## 尚无验收计算记录的有序结构','', '| 物质 | 结构标识 | 源空间群 | 已提交连续任务 |','|---|---|---:|---|']
    for r in missing:
        scopes=Counter((t['property'],t['runtime_status']) for t in r['continuous_tasks']);text='；'.join(f'{k[0]} ×{v}（{k[1]}）' for k,v in scopes.items()) or '专用原始结果/计算路线待核查'
        lines.append(f"| {r['formula']} | {r['material_id']} | {r['spacegroup']} | {text} |")
    lines+=['','## 尚缺弹性验收的有序结构','', '| 物质 | 结构标识 | 弹性连续任务数 |','|---|---|---:|']
    for r in ordered:
        if 'Cij' not in r['accepted_quantities']:
            count=sum(t['property']=='relaxed_ion_native_elastic_tensor' for t in r['continuous_tasks'])
            lines.append(f"| {r['formula']} | {r['material_id']} | {count} |")
    lines+=['','## 源结构待处理','', '| 物质 | 结构标识 | 原因 |','|---|---|---|']
    for r in rows:
        if r['catalog_status']!='ordered_level0_only':lines.append(f"| {r['formula']} | {r['material_id']} | {r['catalog_status']} |")
    lines+=['','全离子电导率、全声子稳定性、断裂韧性及多相界面没有因为母体或弹性任务已提交而自动完成。部分占位必须先建立并审核有序模型；成分/阴离子基团不符的结构不能直接冒用目标化学式。完整逐结构、逐性质记录见同名 JSON。','']
    (ROOT/'results/catalog_completion_inventory_20261117.md').write_text('\n'.join(lines),encoding='utf-8')
    print(json.dumps({k:v for k,v in report.items() if k!='entries'}));print('unaccepted_not_in_continuous',[(r['material_id'],r['formula']) for r in missing if not r['continuous_tasks']])
if __name__=='__main__':main()
