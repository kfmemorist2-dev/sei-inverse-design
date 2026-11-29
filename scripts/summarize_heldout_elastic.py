from pathlib import Path
import json

ROOT=Path(__file__).resolve().parents[1]

def main():
    folder=ROOT/'results/dedicated_hosts'
    old=json.loads((folder/'heldout_elastic_v1_20261105/result.json').read_text())
    corrected=json.loads((folder/'heldout_elastic_PK2_v2_20261105/result.json').read_text())
    rows=[]
    for result in corrected['results']:
        previous=next(row for row in old['results'] if row['phase']==result['phase'] and row['model']==result['model'])
        rows.append(dict(phase=result['phase'],model=result['model'],
            raw_Cauchy_max_asymmetry_GPa=previous['max_tensor_asymmetry_GPa'],
            PK2_max_asymmetry_GPa=result['max_tensor_asymmetry_GPa'],
            PK2_relative_E_error=result['relative_E_error'],PK2_relative_tensor_error=result['relative_tensor_error'],
            passed_material_tangent_pilot=result['passed_elastic_pilot_screen'],
            reference_cell_model_stress_GPa=result['baseline_model_stress_GPa']))
    (ROOT/'results/heldout_elastic_summary.json').write_text(json.dumps(dict(rows=rows,
        scope='Fixed DFT reference cell, model ionic relaxation, stress-measure diagnostics; not model zero-pressure equilibrium moduli',
        production_MD_admitted=False),indent=2))
    lines=['# 新化学体系的模型弹性检查','',
        'Li₂O、alpha-Li₃N 均未参与本次 LiF/Li₂S 微调；基础模型预训练重合情况未知。模型在固定 DFT 晶胞上仍有残余应力，因此先区分 Cauchy 应力切线与参考构形的材料切线，避免把几何应力项误判为非守恒。','',
        '| 相 | 模型 | 原Cauchy非对称 / GPa | PK2非对称 / GPa | PK2张量相对误差 | PK2 E代理误差 |',
        '|---|---|---:|---:|---:|---:|']
    for row in rows:
        lines.append(f"| {row['phase']} | {row['model']} | {row['raw_Cauchy_max_asymmetry_GPa']:.5f} | {row['PK2_max_asymmetry_GPa']:.5f} | {row['PK2_relative_tensor_error']:.2%} | {row['PK2_relative_E_error']:.2%} |")
    lines.extend(['','修正使用 S=det(F)F⁻¹σF⁻ᵀ，有限应变材料切线与未修正 Cauchy 切线分别保留；合成的保守超弹性能量回归检查已验证变换。公式依据：[Bower, Applied Mechanics of Solids](https://solidmechanics.org/Text/Chapter3_5/Chapter3_5.htm)。',
        '', '4项材料切线比较通过既定局部门限。模型参考晶胞残余应力仍达约0.6–1.65 GPa，故表中E代理是固定DFT参考构形的切线量，并非模型自身零压平衡体相杨氏模量；也不代表界面、带电缺陷、有限温度或断裂MD已被验证。旧版Cauchy结果完整保留，不能只报告某个E误差很小便宣布整个模型适用域通过。'])
    (ROOT/'results/heldout_elastic_summary.md').write_text('\n'.join(lines)+'\n',encoding='utf-8')

if __name__=='__main__':main()
