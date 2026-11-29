"""Read accepted displacement checks without inventing missing properties."""
from pathlib import Path
import json

ROOT=Path(__file__).resolve().parents[1]

def main():
    rows=[]
    raw_path=ROOT/'results/new_bulk_elastic_QA_raw_audit_v1/analysis.json'
    audits={r['phase']:r for r in json.loads(raw_path.read_text())['materials']} if raw_path.exists() else {}
    geometry_path=ROOT/'results/bulk_parent_geometry_raw_audit_v1/analysis.json'
    geometry_audits={r['phase']:r for r in json.loads(geometry_path.read_text())['materials']} if geometry_path.exists() else {}
    roles={row['phase']:row['role'] for row in json.loads((ROOT/'campaigns/bulk_pilot_v1/manifest.json').read_text())}
    for source in sorted((ROOT/'results/server_snapshots').glob('*/elastic_QA.json')):
        result=json.loads(source.read_text())
        if not result.get('accepted'):continue
        raw=audits.get(result['phase'],{})
        geometry=geometry_audits.get(result['phase'],{})
        gate=geometry.get('stricter_force_0p005_stress_0p05_gate_passed',raw.get('parent_force_0p01_stress_0p05_gate_passed'))
        force=geometry.get('max_force_eV_A',raw.get('parent_relax_max_force_eV_A'))
        stress=geometry.get('max_stress_component_GPa',raw.get('parent_relax_max_stress_component_GPa'))
        reasons=[]
        if force is not None and force>.005:reasons.append('离子力')
        if stress is not None and stress>.05:reasons.append('残余应力')
        rows.append(dict(phase=result['phase'],role=roles[result['phase']],**result['properties'],
            parent_zero_stress_geometry_gate_passed=gate,parent_max_force_eV_A=force,
            parent_max_stress_component_GPa=stress,stricter_geometry_pending_reasons=reasons,
            stricter_geometry_continuation_required=gate is False,
            tensor_halfstep_relative_difference=result['tensor_relative_displacement_difference'],
            gamma_soft_mode_flag=result.get('gamma_soft_mode_flag'),
            full_phonon_stability_verified=False,fracture_toughness=None,ionic_conductivity=None,
            validation_scope='numerical_elastic_pilot_only',source=str(source.relative_to(ROOT))))
    (ROOT/'results/numerically_verified_elastic.json').write_text(json.dumps(dict(materials=rows,
        best_multitarget_material=None,mixture_properties_evaluated=False),indent=2))
    lines=['# 已通过位移减半检查的弹性结果','',
        '| 材料 | 角色 | B / GPa | G / GPa | E / GPa | B/G | 张量位移敏感性 | 几何补充核查 |',
        '|---|---|---:|---:|---:|---:|---:|---|']
    for row in rows:
        role='SEI 相' if row['role']=='SEI_phase_seed' else '金属参照'
        geometry=('需更严复核：'+'/'.join(row['stricter_geometry_pending_reasons'])+'；GPU续算排队' if row['stricter_geometry_continuation_required'] else
            '本次原始弛豫核查通过' if row['parent_zero_stress_geometry_gate_passed'] is True else '参见原始弛豫记录')
        lines.append(f"| {row['phase']} | {role} | {row['B_GPa']:.3f} | {row['G_GPa']:.3f} | {row['E_GPa']:.3f} | {row['B_over_G']:.5f} | {row['tensor_halfstep_relative_difference']:.3%} | {geometry} |")
    lines.extend(['','独立 VASP PBE/PAW54、relaxed-ion Cij、VRH 均匀多晶近似。数值检查涵盖既定截断能/k 点门限与位移减半；不等于全声子谱稳定性验证。','',
        '表中保留通过原位移减半门槛的张量；更严的统一比较基准为Fmax≤0.005eV/Å、每个残余应力分量≤0.05GPa。Li₂CO₃、Li₂O、α-Li₃N、Ag₂S已排更严GPU弛豫/原生Cij复核，原几何数值仍为相应原协议下的结果。', '',
        'E 是杨氏模量，B/G 是延展性代理，均不能直接作为硬度或真实断裂韧性。离子输运、电子泄漏、化学稳定性与多相结构标签尚未齐全，不能据此确定最佳 SEI 材料或配比。'])
    (ROOT/'results/numerically_verified_elastic.md').write_text('\n'.join(lines)+'\n',encoding='utf-8')
    print('Saved',len(rows),'numerically checked elastic materials; multiobjective ranking remains unavailable')

if __name__=='__main__':main()
