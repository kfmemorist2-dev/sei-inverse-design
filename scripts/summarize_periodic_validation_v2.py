"""Report all held-out GPU comparisons and preserve the one-family limitation."""
from pathlib import Path
import hashlib
import json
import numpy as np

ROOT=Path(__file__).resolve().parents[1]


def main():
    folder=ROOT/'results/periodic_DFT_model_validation_v2'
    data=json.loads((folder/'result.json').read_text())
    if len(data['rows'])!=9 or data['data_manifest']['frames']!=3 or data['training_admitted']:
        raise ValueError('Expected three cases, three models, held out')
    rows=data['rows'];summary=[]
    for model in dict.fromkeys(r['model'] for r in rows):
        selected=[r for r in rows if r['model']==model]
        weights=np.array([3*r['atoms'] for r in selected])
        summary.append(dict(model=model,cases=len(selected),
            force_component_MAE_atom_weighted_eV_A=float(np.average([r['force_component_MAE_eV_A'] for r in selected],weights=weights)),
            stress_component_MAE_case_mean_GPa=float(np.mean([r['stress_component_MAE_GPa'] for r in selected])),
            maximum_force_component_error_eV_A=max(r['maximum_force_component_error_eV_A'] for r in selected),
            maximum_absolute_energy_error_meV_atom=max(abs(r['energy_error_eV_atom'])*1000 for r in selected)))
    payload=dict(models=summary,DFT_geometries=3,independent_chemical_families=1,
        random_same_family_split_allowed=False,training_admitted=False,production_MD_admitted=False,
        independent_DFT_elastic_tensor=False,source_result_sha256=hashlib.sha256((folder/'result.json').read_bytes()).hexdigest())
    (folder/'analysis.json').write_text(json.dumps(payload,indent=2))
    lines=['# 三组周期多相DFT构型的独立模型比较','',
        '三组中性LiF/Li₂S周期构型来自同一层状结构家族，均严格留作验证。50%、70%是输入标识，弛豫后实际几何另存；三个模型对同一构型的预测不增加DFT样本数。基础模型预训练重叠未知。','',
        '| 模型 | 构型 | 能量误差（meV/atom） | 力分量MAE（eV/Å） | 应力分量MAE（GPa） |',
        '|---|---|---:|---:|---:|']
    for r in rows:
        lines.append(f"| {r['model']} | {r['case']} | {r['energy_error_eV_atom']*1000:.4f} | {r['force_component_MAE_eV_A']:.6f} | {r['stress_component_MAE_GPa']:.6f} |")
    lines+=['','四相模型在三个点的应力误差均低于基础模型；两个50原子点的力MAE略高于基础模型，98原子70%点的力MAE高于旧两相模型。不能宣布全面更优。','',
        '冻结模型极小值的DFT残余力分别为0.10549、0.20003、0.16399 eV/Å；第二个50原子构型的最大DFT应力分量约3.76804 GPa。模型零压优化不保证DFT零压。',
        '这些冻结点验证尚不能替代独立DFT弛豫或Cij，也不足以准入有限温度输运、断裂MD或最佳比例排名。首个50原子构型已经另启实际GPU的截断能/k点、全晶胞弛豫和原生弹性半步长检查。']
    (folder/'summary.md').write_text('\n'.join(lines)+'\n',encoding='utf-8')
    print(json.dumps(payload))


if __name__=='__main__': main()
