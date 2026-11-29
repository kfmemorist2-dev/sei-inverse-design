"""Read-back verification of atom counts, labels, fractions and CIF geometry."""
from pathlib import Path
import hashlib
import json
import numpy as np
from scipy.optimize import linear_sum_assignment
from monty.serialization import loadfn
from pymatgen.core import Structure

ROOT=Path(__file__).resolve().parents[1]

def main():
    folder=ROOT/'campaigns/mixture_geometry_v1/LiF_Li2S_101_101'
    manifest=json.loads((folder/'manifest.json').read_text())
    rows=[]
    for row in manifest['structures']:
        source=folder/row['case']/'structure.json'
        if hashlib.sha256(source.read_bytes()).hexdigest()!=row['structure_sha256']:
            raise ValueError('Structure hash mismatch')
        canonical=loadfn(source);cif=Structure.from_file(source.with_suffix('.cif'))
        if len(canonical)!=len(cif) or not np.allclose(canonical.lattice.matrix,cif.lattice.matrix,atol=1e-6):
            raise ValueError('CIF/JSON cell or atom count mismatch')
        labels=canonical.site_properties['interface_label']
        amount={}
        for label,phase,anion,li in [('substrate','LiF','F',1),('film','Li2S','S',2)]:
            sites=[site for site,assigned in zip(canonical,labels) if assigned==label]
            species=[s.specie.symbol for s in sites]
            if species.count('Li')!=li*species.count(anion) or len(species)!=(li+1)*species.count(anion):
                raise ValueError('Phase stoichiometry lost in JSON round trip')
            amount[phase]=species.count(anion)*manifest['reference_volume_A3_per_formula'][phase]
        f=amount['LiF']/sum(amount.values())
        if abs(f-row['achieved_nominal_LiF_volume_fraction'])>1e-12 or abs(f-row['target_nominal_LiF_volume_fraction'])>.01:
            raise ValueError('Actual integer composition misses declared fraction')
        max_error=0.
        for element in ['Li','F','S']:
            a=[s.frac_coords for s in canonical if s.specie.symbol==element]
            b=[s.frac_coords for s in cif if s.specie.symbol==element]
            distances=canonical.lattice.get_all_distances(a,b)
            ia,ib=linear_sum_assignment(distances)
            max_error=max(max_error,float(distances[ia,ib].max()))
        if max_error>1e-5:raise ValueError('CIF geometry differs from canonical JSON')
        rows.append(dict(case=row['case'],atoms=len(canonical),nominal_LiF_fraction=f,
            JSON_CIF_max_coordinate_difference_A=max_error,readback_passed=True))
    result=dict(geometry_readback_passed=True,structures=len(rows),rows=rows,
        property_labels=0,physical_phase_stability_verified=False,MD_admitted=False)
    (ROOT/'results/fraction_geometry_audit.json').write_text(json.dumps(result,indent=2))
    lines=['# 首批二元配比原子结构','',
        'LiF/Li₂S (101)/(101)，从已弛豫 DFT 晶胞生成。每个配比有 3 个界面横向位移，共 27 个原子结构；全部通过 JSON/CIF 坐标、原子数及相标签读回核查。','',
        '| 目标 LiF 名义体积分数 | 实际名义体积分数 | 原子数 | LiF / Li₂S 层数 |',
        '|---:|---:|---:|---:|']
    for row in manifest['structures'][::3]:
        lines.append(f"| {row['target_nominal_LiF_volume_fraction']:.0%} | {row['achieved_nominal_LiF_volume_fraction']:.3%} | {row['audit']['atoms']} | {row['substrate_LiF_layers']} / {row['film_Li2S_layers']} |")
    lines.extend(['','名义体积分数按各相化学式单元数乘以未应变 DFT 体相体积计算，排除真空；界面区域没有唯一空间相体积定义。整数层造成的目标偏差均不超过 1 个百分点。',
        '', '每相厚度至少 10 Å，初始界面间距 2 Å、外侧真空 15 Å；各相形式电荷为零，并检查形式法向偶极与原子碰撞。Li₂S 的面内晶格受 LiF 约束，von Mises 应变约 '+f"{manifest['structures'][0]['strain_von_mises']:.3%}"+'。这些检查不证明界面热力学稳定。',
        '', '这批只有几何结构，性能标签为 0。尚未弛豫，未运行多相 MD，未加入 Li 电极，未生成三元或多晶结构。3 个横向位移不等于 3 个随机微结构种子。'])
    (ROOT/'results/fraction_geometry_summary.md').write_text('\n'.join(lines)+'\n',encoding='utf-8')
    print('Verified',len(rows),'structures; no physical property claims')

if __name__=='__main__':main()
