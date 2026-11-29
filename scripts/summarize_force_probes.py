"""Summarize correlated structural-family probes without claiming MD validity."""
from pathlib import Path
from statistics import mean
import json

ROOT=Path(__file__).resolve().parents[1]

def main():
    records=[]
    for job in [194737,194742,194744]:
        source=ROOT/f'datasets/interface_snapshot_v1/job_{job}/report.json'
        report=json.loads(source.read_text())
        family=report.get('structure_family')
        if family is None and job==194737 and 'LiF_Li2S_101_101' in report['source_file']:
            family='LiF_Li2S_101_101_interface_termination1'
        if family is None:raise ValueError('Missing structural family provenance')
        for model in ['foundation','bulk_finetune']:
            rows=[row for row in report['rows'] if row['model']==model]
            if not rows:continue
            records.append(dict(job_id=job,family=family,model=model,
                correlated_frames=len(rows),
                mean_force_component_MAE_eV_A=mean(row['force_component_MAE_eV_A'] for row in rows),
                worst_force_component_error_eV_A=max(row['force_component_max_error_eV_A'] for row in rows),
                worst_frame_stress_MAE_GPa=max(row['stress_component_MAE_GPa'] for row in rows),
                snapshot_sha256=report['snapshot_sha256'],source=str(source.relative_to(ROOT))))
    (ROOT/'results/force_probe_summary.json').write_text(json.dumps(dict(records=records,
        distinct_structural_families=3,MD_admitted=False,
        caution='Frames within each trajectory are correlated; no new fracture/transport labels'),indent=2))
    lines=['# 未参与本次微调结构家族的力检查','',
        '每个家族来自一条 DFT 轨迹；Ag₂S 的 24 帧相互关联。基础模型预训练重合情况未知。它们不构成多相 MD、真实断裂或迁移率的验证。','',
        '| 家族 | 模型 | 帧数 | 平均力分量 MAE / eV Å⁻¹ | 最大力分量误差 / eV Å⁻¹ | 最差帧应力 MAE / GPa |',
        '|---|---|---:|---:|---:|---:|']
    for row in records:
        lines.append(f"| {row['family']} | {row['model']} | {row['correlated_frames']} | {row['mean_force_component_MAE_eV_A']:.5f} | {row['worst_force_component_error_eV_A']:.5f} | {row['worst_frame_stress_MAE_GPa']:.5f} |")
    lines.extend(['','候选在训练 bulk 弹性上有明显改善，但这些独立结构探针的力误差未同步改善。保留原始与微调模型并行比较；等待完整化学留出弹性检验和更多真实界面/变形构型后再决定适用域。'])
    (ROOT/'results/force_probe_summary.md').write_text('\n'.join(lines)+'\n',encoding='utf-8')
    print('Saved',len(records),'model/family summaries; MD remains unadmitted')

if __name__=='__main__':main()
