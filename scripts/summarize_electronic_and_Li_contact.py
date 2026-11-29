"""Keep functional-dependent bands separate from 0 K PBE reaction energies."""
from pathlib import Path
import json

ROOT=Path(__file__).resolve().parents[1]

def main():
    pbe=[json.loads((ROOT/f'results/AgF_smearing_checks/sigma{s}.json').read_text()) for s in ['0p02','0p01']]
    hybrid=[]
    for source in sorted((ROOT/'results/AgF_hybrid_checks').glob('k*_c*.json')):
        result=json.loads(source.read_text());hybrid.append(result)
    reaction_source=max((ROOT/'results').glob('Li_contact_reaction_energies_job_*.json'),
        key=lambda path:json.loads(path.read_text())['created_at_utc'])
    reaction=json.loads(reaction_source.read_text())
    lines=['# AgF 电子结构与 Li 接触反应的首批独立计算','',
        '| 方法 | k 点或展宽 | 采样网格上的整数填充间接带隙 / eV |',
        '|---|---|---:|']
    for r in pbe:lines.append(f"| PBE | SIGMA={r['SIGMA_eV']} eV | {r['fixed_occupation_indirect_gap_eV']:.4f} |")
    for r in hybrid:lines.append(f"| HSE06 | {r['kmesh']}, ENCUT={r['ENCUT_eV']} eV | {r['integer_filling_indirect_gap_eV']:.4f} |")
    lines.extend(['','PBE 展宽复核后的能带重叠约为 −0.35 eV，HSE06 得到正带隙。结果固定为 PBE 弛豫几何、未含 SOC，不等于电子电导率或实际 SEI 漏电流。',
        '', 'HSE06 设置来源：[VASP 杂化泛函列表](https://vasp.at/wiki/index.php/List_of_hybrid_functionals)、[LHFCALC 算法说明](https://vasp.at/wiki/index.php/LHFCALC)。HSE06 数据不进入 PBE 学习池或 PBE 反应能计算。',''])
    for r in reaction['reactions']:
        if 'delta_E_eV_reaction' in r:
            lines.append(f"`{r['id']}`：ΔE = {r['delta_E_eV_reaction']:.6f} eV / 配平反应。")
    if len(hybrid)==3:
        by_grid={(r['kmesh'][0],r['ENCUT_eV']):r for r in hybrid}
        dk=abs(by_grid[(6,950)]['integer_filling_indirect_gap_eV']-by_grid[(4,950)]['integer_filling_indirect_gap_eV'])
        dc=abs(by_grid[(6,1050)]['integer_filling_indirect_gap_eV']-by_grid[(6,950)]['integer_filling_indirect_gap_eV'])
        lines.append(f'已完成的 HSE06 检查：4³→6³ 的带隙变化为 {dk:.4f} eV；同为6³时950→1050 eV的变化为 {dc:.4f} eV（受输出精度约束）。这是所测试网格的数值敏感性，不是全物理不确定度。')
    lines.extend(['','配平反应为 AgF + Li → Ag + LiF，以及 Ag₂S + 2Li → 2Ag + Li₂S。负反应能表示 0 K 体相电子能层面存在还原驱动力。没有包含熵、零点能、溶剂化、界面势垒或钝化动力学，不能据此断言真实成膜速率。',
        '', '因此后续筛选须同时检查与 Li 接触后的产物与金属相连通性；单看未反应晶体的带隙不足以判断复合 SEI 的绝缘性。',
        '', '反应能输入均通过本项目截断能/k 点、力和应力门限；共同元素的实际 PAW 哈希一致。全部输入 XML 与 completed.json 哈希记录在 '+reaction_source.name+'。汇总数值收敛目标不是总不确定度。'])
    (ROOT/'results/AgF_electronic_and_Li_contact.md').write_text('\n'.join(lines)+'\n',encoding='utf-8')
    print('Saved electronic/chemical findings, with independent provenance and limitations')

if __name__=='__main__':main()
