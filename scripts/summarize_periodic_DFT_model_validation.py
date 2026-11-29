from pathlib import Path
import hashlib
import json

ROOT=Path(__file__).resolve().parents[1]


def main():
    path=ROOT/'results/periodic_DFT_model_validation_v1/result.json';data=json.loads(path.read_text())
    lines=['# 第一个周期多相DFT独立验证点','',
        '50原子LiF/Li₂S周期构型，PBE/PAW54、1050 eV、k6×4×1、NELECT232、中性。原始XML闭合且SCF收敛，E0−F差为0（输出精度内）；该点严格留作验证，未加入训练。',
        '', '这是模型弛豫后的冻结构型。DFT最大残余力0.105495 eV/Å，不能称为DFT极小值，也未得到独立DFT Cij。',
        '', '| 模型 | 能量误差(meV/atom, 模型−DFT) | 力分量MAE(eV/Å) | 最大力分量误差(eV/Å) | 应力分量MAE(GPa) |',
        '|---|---:|---:|---:|---:|']
    for row in data['rows']:
        lines.append(f"| {row['model']} | {row['energy_error_eV_atom']*1000:.4f} | {row['force_component_MAE_eV_A']:.6f} | {row['maximum_force_component_error_eV_A']:.6f} | {row['stress_component_MAE_GPa']:.6f} |")
    lines+=['','四相候选在此点的应力误差低于基础模型，力MAE略高于基础模型。不能只选择改善的指标宣布全面优于基础模型。',
        '一个周期界面冻结构型不足以证明弹性泛化、有限温度输运或断裂MD的精度。其余两个DFT查询继续计算；后续仍需构型/应变/温度扩展和DFT力学验证。',
        '该家族整体未参与本次四相微调；基础模型预训练重叠未知。不同模型对同一DFT点的预测不是三个独立DFT样本。',
        '', '源结果SHA256：'+hashlib.sha256(path.read_bytes()).hexdigest()]
    (ROOT/'results/periodic_DFT_model_validation_v1/summary.md').write_text('\n'.join(lines)+'\n',encoding='utf-8')
    print('One held-out periodic DFT point, three GPU model comparisons; no production MD admission')


if __name__=='__main__':main()
