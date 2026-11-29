from pathlib import Path
import hashlib
import json

ROOT=Path(__file__).resolve().parents[1]

def main():
    truth=json.loads((ROOT/'results/numerically_verified_elastic.json').read_text())
    dft={r['phase']:r for r in truth['materials'] if r['role']=='SEI_phase_seed'}
    rows=[]
    for job in ['zeroP_foundation_8phases_v2_20261105','zeroP_FT_8phases_v2_20261105']:
        path=ROOT/'results/dedicated_hosts'/job/'result.json'
        data=json.loads(path.read_text());digest=hashlib.sha256(path.read_bytes()).hexdigest()
        for row in data['results']:
            phase=row['phase'];model=row['model'];properties=row.get('properties',{})
            reference=dft.get(phase)
            error=abs(properties['E_GPa']/reference['E_GPa']-1) if reference and 'E_GPa' in properties else None
            numerical=bool(row.get('accepted_model_elasticity'))
            rows.append(dict(phase=phase,model=model,model_properties=properties,DFT_properties=reference,
                relative_E_error=error,model_numerical_elastic_checks_passed=numerical,
                E_within_15pct_of_available_DFT=bool(numerical and error is not None and error<=.15),
                B_G_range_sensitivity=row.get('B_G_range_sensitivity'),max_asymmetry_GPa=row.get('max_asymmetry_GPa'),
                volume_change_fraction=row['relaxed_volume_A3']/row['initial_volume_A3']-1,
                source=str(path.relative_to(ROOT)),source_sha256=digest,model_sha256=row['model_sha256'],
                production_MD_admitted=False))
    report=dict(results=rows,source_method='de Jong 2015 related static strain-stress protocol; new implementation',
        model_specific_zero_pressure=True,original_Nature_model_version_verified=False,
        absolute_ionic_conductivity_available=False,multiphase_ranking_admitted=False,
        interpretation='Numerical model elasticity validity is separate from DFT accuracy; scalar E check alone is not potential admission')
    (ROOT/'results/zero_pressure_elastic_comparison.json').write_text(json.dumps(report,indent=2))
    lines=['# GPU 零压模型弹性与独立 DFT 对照','',
        '每个模型先独立弛豫晶胞和离子至近零应力，再计算六分量 ±0.5%/±1% Green–Lagrange 应变及离子弛豫；第二 Piola 应力拟合、VRH。模型静态预测不能写入 DFT 真值池。','',
        '| 模型 | 相 | 模型 E / GPa | 独立 DFT E / GPa | E 误差 | 模型数值检查 |',
        '|---|---|---:|---:|---:|---|']
    for row in rows:
        properties=row['model_properties'];reference=row['DFT_properties']
        predicted=f"{properties['E_GPa']:.3f}" if 'E_GPa' in properties else '缺失'
        truth=f"{reference['E_GPa']:.3f}" if reference else '尚未有合格值'
        error=f"{row['relative_E_error']:.2%}" if row['relative_E_error'] is not None else '—'
        numerical='通过' if row['model_numerical_elastic_checks_passed'] else '未通过'
        lines.append(f"| {row['model']} | {row['phase']} | {predicted} | {truth} | {error} | {numerical} |")
    lines.extend(['','foundation 为固定 SevenNet-0 11July2024 上游预训练权重；bulk_finetune 仅用 LiF/Li2S 58帧微调。基础模型预训练重叠未知。',
        '','主要局限：微调模型在 LiF/Li2S 上改善，但 Li2O 和 Ag2S 的零压 E 仍偏离独立 DFT 约18%和20%；尚不足以准入全化学空间的比例搜索。foundation 的 Li2CO3 张量非对称量约0.618 GPa，超过项目0.5 GPa限，列为未通过并保留原始数据。',
        '','AgF 仅模型内部的数值检查通过，不能推翻其独立 PBE DFT 负 C44 结果；Li2CO3/Li3PO4 独立 DFT QA 尚未完成。不把缺失参考的情况写成精度通过。',
        '','上述15%仅为已有 E 的对照标记；尚须全张量、力/应力、界面、大应变、温度和相稳定性验证。原文多晶400 K NPT及输运 MD 未因此准入。'])
    (ROOT/'results/zero_pressure_elastic_comparison.md').write_text('\n'.join(lines)+'\n',encoding='utf-8')
    print('Summarized',len(rows),'GPU model-phase probes; no multiphase or conductivity label admitted')

if __name__=='__main__':main()
