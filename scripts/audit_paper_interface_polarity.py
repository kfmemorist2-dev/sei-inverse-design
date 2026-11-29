"""Explicit neutral-component orientation variants, without altering atoms or formal charges."""
from pathlib import Path
import hashlib
import json
import numpy as np
from monty.serialization import loadfn,dumpfn
from pymatgen.core import Structure
from prepare_paper_Ag2S_interfaces import geometry_audit,OXI

ROOT=Path(__file__).resolve().parents[1]


def invert_components(structure,labels_to_invert):
    normal=np.cross(*structure.lattice.matrix[:2]);normal/=np.linalg.norm(normal)
    cart=structure.cart_coords.copy();labels=structure.site_properties['interface_label']
    for label in labels_to_invert:
        indices=[i for i,value in enumerate(labels) if value==label]
        z=cart[indices]@normal
        translation=structure.lattice.matrix[0]+structure.lattice.matrix[1]+normal*(z.min()+z.max())
        cart[indices]=translation-cart[indices]
    # Do not retain Interface.termination metadata after swapping slab faces.
    return Structure(structure.lattice,[s.specie for s in structure],cart,coords_are_cartesian=True,
        site_properties={'interface_label':labels},to_unit_cell=True)


def main():
    source=ROOT/'campaigns/paper_Ag2S_interface_geometry_v3';manifest=json.loads((source/'manifest.json').read_text())
    out=ROOT/'results/paper_Ag2S_geometry_audit_v1';out.mkdir(exist_ok=False);rows=[];seen={}
    for entry in manifest['pairs']:
        if not entry['candidates']:continue
        original=entry['candidates'][0];path=source/original['file']
        if hashlib.sha256(path.read_bytes()).hexdigest()!=original['structure_sha256']:raise ValueError('Interface source changed')
        structure=loadfn(path);base=geometry_audit(structure)
        if base['atoms']!=original['geometry']['atoms']:raise ValueError('Geometry serialization round trip failed')
        for name,labels in [('original',[]),('film_inverted',['film']),('substrate_inverted',['substrate']),('both_inverted',['film','substrate'])]:
            candidate=invert_components(structure,labels);audit=geometry_audit(candidate)
            if candidate.composition!=structure.composition or not np.allclose(candidate.lattice.matrix,structure.lattice.matrix,atol=1e-9):
                raise ValueError('Orientation variant changed composition or cell')
            identifier=entry['pair']+'_'+entry['search_tier']['name']+'_'+name
            target=out/(identifier+'.json');dumpfn(candidate,target)
            # Only exact coordinate duplicates are grouped here. No claim that
            # other orientations, terminations or periodic cells are independent.
            fingerprint=hashlib.sha256(json.dumps(dict(symbols=[str(s.specie) for s in candidate],
                lattice=np.round(candidate.lattice.matrix,9).tolist(),coordinates=np.round(candidate.frac_coords%1,9).tolist()),sort_keys=True).encode()).hexdigest()
            duplicate=seen.get(fingerprint);seen.setdefault(fingerprint,identifier)
            rows.append(dict(id=identifier,pair=entry['pair'],source_structure_sha256=original['structure_sha256'],
                original_builder_termination=original['termination'],inverted_components=labels,
                maximum_absolute_principal_Green_strain=original['maximum_absolute_principal_Green_strain'],
                exact_coordinate_duplicate_of=duplicate,geometry=audit,DFT_job_submitted=False,
                author_cell_basis_alignment_verified=False,author_indices_assumed_in_registered_CIF_basis=True,
                strain_energy_or_termination_stability_validated=False))
    (out/'audit.json').write_text(json.dumps(dict(candidates=rows,source_manifest_sha256=hashlib.sha256((source/'manifest.json').read_bytes()).hexdigest(),
        candidate_count_is_not_independent_sample_count=True,property_labels_created=0,
        original_author_atomic_structure_recovered=False),indent=2))
    lines=['# 原文取向的Ag₂S界面几何检查','',
        '文献给出晶面指数，但作者原始晶胞基矢和界面原子输入未取得；这里按已核COD参考晶胞解释这些指数，并显式恢复该参考晶胞到独立DFT原胞的整数基矢桥。该桥保证内部晶面一致性，不证明与作者未公开基矢一一对应。','',
        '只对每级窗口的首个候选生成四种中性组分朝向组合，未改变原子组成或形式价态；源张量属性已用Monty保存并读回复核。未作界面基态搜索。','',
        '| 配对/窗口 | 原子数 | 最大主Green应变 | 四种朝向的形式偶极密度范围 e/Å | 几何门槛通过数 |',
        '|---|---:|---:|---:|---:|']
    for pair in manifest['pairs']:
        label=pair['pair']+'_'+pair['search_tier']['name']
        selected=[r for r in rows if r['id'].startswith(label+'_')]
        if not selected:lines.append(f'| {label} | — | — | 此窗口无ZSL匹配 | 0 |');continue
        values=[r['geometry']['formal_dipole_density_e_A'] for r in selected]
        lines.append(f"| {label} | {selected[0]['geometry']['atoms']} | {selected[0]['maximum_absolute_principal_Green_strain']:.5f} | {min(values):.5f} ～ {max(values):.5f} | {sum(r['geometry']['geometric_screen_passed'] for r in selected)} |")
    lines+=['','形式价态偶极是有限slab的几何诊断，不是DFT电荷密度、Bader电荷或真实极化。无匹配只针对所列面积/长度/角度窗口，不是物理不存在的证明。较大应变候选须核应变能与匹配参考。',
        'Li₂S/Ag₂S仍需检查补偿终止、对称或周期双界面边界、真空及偶极处理的收敛，并与取得的作者输入对照。所有候选都是几何，没有新DFT属性、迁移势垒、MD准入或最佳比例。',
        'v1准备在Strain默认JSON序列化处退出，v2已修复序列化但遇无ZSL匹配；两个preflight目录保留，完整分级结果以campaigns/paper_Ag2S_interface_geometry_v3为准。']
    (out/'summary.md').write_text('\n'.join(lines)+'\n',encoding='utf-8')
    print(json.dumps(dict(variants=len(rows),geometric_passes=sum(r['geometry']['geometric_screen_passed'] for r in rows),
        Li2S_Ag2S_passes=sum(r['pair']=='Li2S_Ag2S' and r['geometry']['geometric_screen_passed'] for r in rows),DFT_labels_created=0)))


if __name__=='__main__':main()
