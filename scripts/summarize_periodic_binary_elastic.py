"""Report model-static laminate calculations without promoting them to DFT labels."""
from pathlib import Path
import hashlib
import json
import tarfile

ROOT=Path(__file__).resolve().parents[1]


def main():
    rows=[];sources=[]
    for path in sorted((ROOT/'results/dedicated_hosts').glob('binary_periodic_Cij_shard[01]_v1_20261105_completed.tar.gz')):
        prefix=path.name.replace('_completed.tar.gz','')+'/'
        with tarfile.open(path) as archive:
            result=json.load(archive.extractfile(prefix+'result.json'))
        sources.append(dict(file=path.name,sha256=hashlib.sha256(path.read_bytes()).hexdigest()))
        for row in result['results']:
            reasons=[]
            if not row['baseline_optimizer_converged']:reasons.append('baseline_force_not_converged')
            if not row['baseline_pressure_converged']:reasons.append('baseline_stress_not_converged')
            if row.get('reason'):reasons.append(row['reason'])
            if 'strain_samples' in row and not all(s['force_converged'] for s in row['strain_samples']):reasons.append('some_strained_ion_relaxations_unconverged')
            if row.get('B_G_range_sensitivity',0)>.15:reasons.append('strain_range_sensitivity_above_15_percent')
            if row.get('max_asymmetry_GPa',0)>.5:reasons.append('tensor_asymmetry_above_0.5_GPa')
            row['diagnostic_reasons']=reasons;rows.append(row)
    accepted=[r for r in rows if r.get('accepted_model_elasticity')]
    report=dict(source_archives=sources,result_count=len(rows),accepted_model_static_count=len(accepted),results=rows,
        DFT_labels_created=0,best_fraction=None,production_MD_admitted=False,
        interpretation='Numerical static acceptance within one MLIP; new periodic interfaces lack independent DFT validation')
    (ROOT/'results/periodic_binary_model_elastic_first_pass.json').write_text(json.dumps(report,indent=2))
    lines=['# 周期二元结构：模型静态弹性首轮','',
        f'已收集 {len(rows)} 个真实构型；其中 {len(accepted)} 个通过本模型的静态数值检查。它们尚无对应独立多相DFT验证，不用于确定最佳比例，也不准入生产输运/断裂MD。','',
        '| 构型 | E_VRH / GPa | E_法向 / GPa | E_面内a / GPa | E_面内b / GPa | B/G |',
        '|---|---:|---:|---:|---:|---:|']
    for row in accepted:
        values=row['properties'];directions=row['directional_Young_GPa']
        lines.append(f"| {row['phase']} | {values['E_GPa']:.3f} | {directions['normal']:.3f} | {directions['in_plane_a']:.3f} | {directions['in_plane_b']:.3f} | {values['B_over_G']:.3f} |")
    lines+=['','未通过的构型及原因：','']
    for row in rows:
        if not row.get('accepted_model_elasticity'):lines.append('- '+row['phase']+': '+', '.join(row['diagnostic_reasons']))
    lines+=['','registry1中8个基态未充分收敛的构型，已从保存的最后原子构型继续BFGS弛豫，力/应力阈值不放宽；出现负特征值的构型保留作后续稳定性诊断。',
        '同一名义体积分数随界面平移/堆垛可出现不同响应；这支持分别计算拓扑，而不是对纯相模量加权。B/G仍只是延展性代理。']
    (ROOT/'results/periodic_binary_model_elastic_first_pass.md').write_text('\n'.join(lines)+'\n',encoding='utf-8')
    print('Collected',len(rows),'model static results;',len(accepted),'numerically accepted; DFT labels 0')


if __name__=='__main__':main()
