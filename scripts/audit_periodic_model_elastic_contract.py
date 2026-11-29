"""Independent physical-force and tensor reconstruction audit of model static RVEs."""
from pathlib import Path
import hashlib
import json
import tarfile
import numpy as np
import sys

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from sei import vrh,directional_young


def audit_row(row,config):
    reasons=[];report=dict(case=row['phase'],original_worker_accepted=bool(row.get('accepted_model_elasticity')))
    limit=config['fmax_eV_A']
    checks=dict(baseline_optimizer=bool(row['baseline_optimizer_converged']),
        physical_baseline_force=bool(row['baseline_max_force_eV_A']<=limit),
        baseline_stress=bool(np.abs(row['baseline_Cauchy_stress_GPa']).max()<=config['baseline_stress_limit_GPa']))
    samples=row.get('strain_samples',[])
    checks['complete_strain_grid']=len(samples)==6*2*len(config['engineering_strains'])
    checks['all_physical_strain_forces']=bool(samples and all(s['force_converged'] and s['max_force_eV_A']<=limit for s in samples))
    if checks['complete_strain_grid']:
        x=[];y=[]
        for sample in samples:
            e=np.array(sample['Green_Lagrange_strain']);s=np.array(sample['second_Piola_stress_GPa'])
            x.append([e[0,0],e[1,1],e[2,2],2*e[1,2],2*e[0,2],2*e[0,1]])
            y.append([s[0,0],s[1,1],s[2,2],s[1,2],s[0,2],s[0,1]])
        x=np.array(x);y=np.array(y)
        fit=np.linalg.lstsq(np.column_stack([np.ones(len(x)),x]),y,rcond=None)[0]
        c=fit[1:].T;raw=np.array(row['C_raw_GPa'])
        error=float(np.abs(c-raw).max());asymmetry=float(np.abs(c-c.T).max())
        sym=(c+c.T)/2;minimum=float(np.linalg.eigvalsh(sym).min())
        checks.update(tensor_reconstruction_matches=error<1e-6,
            reciprocal_tensor=asymmetry<=config['asymmetry_limit_GPa'],positive_tensor=minimum>0)
        report.update(C_reconstructed_GPa=c.tolist(),C_reconstruction_max_error_GPa=error,
            maximum_tensor_asymmetry_GPa=asymmetry,minimum_symmetric_C_eigenvalue_GPa=minimum)
        try:
            full=vrh(sym);half=vrh((np.array(row['C_half_range_raw_GPa'])+np.array(row['C_half_range_raw_GPa']).T)/2)
            sensitivity=max(abs(full[k]/half[k]-1) for k in ['B_GPa','G_GPa'])
            checks['strain_range']=sensitivity<=config['range_sensitivity_limit']
            report.update(properties=full,B_G_range_sensitivity=sensitivity)
            a,b=np.array(row['baseline_relaxed_cell_A'])[:2];normal=np.cross(a,b)
            report['directional_Young_GPa']=dict(normal=directional_young(sym,normal),
                in_plane_a=directional_young(sym,a),in_plane_b=directional_young(sym,b))
        except ValueError as exc:
            checks['positive_full_and_half_range_tensor']=False;reasons.append(str(exc))
    reasons += [key for key,value in checks.items() if not value]
    report.update(checks=checks,strict_static_model_accepted=bool(all(checks.values()) and checks['complete_strain_grid']),
        diagnostic_reasons=reasons,actual_baseline_max_force_eV_A=row['baseline_max_force_eV_A'],
        force_limit_eV_A=limit,DFT_label=False,production_MD_admitted=False,source_row=row)
    return report


def main():
    jobs=['binary_periodic_Cij_shard0_v1_20261105','binary_periodic_Cij_shard1_v1_20261105',
        'binary_periodic_Cij_shard2_UUID_v3_20261105','binary_periodic_shard1_continue_v2_20261105',
        'periodic_binary_tight_Cij_v3_20261105']
    selected={};history=[];sources=[]
    for job in jobs:
        path=ROOT/'results/dedicated_hosts'/(job+'_completed.tar.gz')
        if not path.exists():continue
        with tarfile.open(path) as archive:result=json.load(archive.extractfile(job+'/result.json'))
        sources.append(dict(job=job,archive=path.name,sha256=hashlib.sha256(path.read_bytes()).hexdigest()))
        for row in result['results']:
            audited=audit_row(row,result['configuration']);audited['source_job']=job
            history.append(audited);selected[row['phase']]=audited
    rows=[selected[k] for k in sorted(selected)]
    accepted=[r for r in rows if r['strict_static_model_accepted']]
    report=dict(unique_periodic_geometries=len(rows),calculation_attempts=len(history),
        strict_model_static_accepted=len(accepted),sources=sources,results=rows,attempt_history=history,
        DFT_multiphase_labels_created=0,production_MD_admitted=False,best_fraction=None,
        physical_force_guard='Actual force norm is checked independently of the cell-filter optimizer flag',
        scope='One-model numerical static audit; no independent periodic DFT accuracy or transport admission')
    (ROOT/'results/periodic_binary_elastic_contract_audit.json').write_text(json.dumps(report,indent=2))
    lines=['# 周期二元模型静态弹性：独立物理量复核','',
        f'收集{len(rows)}个配比/registry标识的实际周期构型、{len(history)}次计算（含续算）；{len(accepted)}个通过严格模型数值检查。不同registry弛豫后可能等价，不能将该数目当独立统计样本数。尚无这些结构的独立DFT弹性或电导率标签。','',
        '复核直接使用实际原子力、应力和全部应变点，独立最小二乘重建Cij；不只接受优化器/旧worker的布尔标志。表中采用每个构型的最新完整计算，历史结果全部保留。','',
        '| 构型 | 严格数值检查 | E_VRH/GPa | E_法向/GPa | 原因 |','|---|---|---:|---:|---|']
    for row in rows:
        accepted=row['strict_static_model_accepted']
        e=f"{row['properties']['E_GPa']:.3f}" if accepted else '—'
        normal=f"{row['directional_Young_GPa']['normal']:.3f}" if accepted else '—'
        lines.append(f"| {row['case']} | {'通过' if accepted else '待解决'} | {e} | {normal} | {', '.join(row['diagnostic_reasons'])} |")
    lines+=['','晶胞过滤器的优化力与实际原子力可能有轻微差异。实际物理力超过明确阈值的构型仍需继续弛豫，不能为通过检查放宽阈值。',
        'Cij非对称或小应变不稳定的构型需要提高导数精度/检查局域极小值；原始负特征值保留。B/G仍为代理，不等于断裂韧性。']
    (ROOT/'results/periodic_binary_elastic_contract_audit.md').write_text('\n'.join(lines)+'\n',encoding='utf-8')
    print(json.dumps(dict(unique=len(rows),attempts=len(history),accepted=report['strict_model_static_accepted'],
        accepted_flag_changes=[r['case'] for r in rows if r['strict_static_model_accepted']!=r['original_worker_accepted']]),indent=2))


if __name__=='__main__':main()
