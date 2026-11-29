"""Directional compliance derived from retained, displacement-checked bulk DFT.

No new quantum labels or fracture/transport properties are created. Sampled
directional extrema are not claimed to be rigorous global extrema.
"""
from pathlib import Path
import hashlib
import json
import sys
import tempfile
import zipfile
import numpy as np
from ase.io import read
from pymatgen.io.vasp import Incar

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from sei import vrh,directional_young
from analyze_elastic import read_tensor
from queue_dedicated_DFT_parity import charge_and_result


def main():
    catalog=json.loads((ROOT/'results/server_bundles/manifest_20261105T122302Z.json').read_text())
    admitted=json.loads((ROOT/'results/numerically_verified_elastic.json').read_text())['materials']
    parents={r['phase']:r for r in json.loads((ROOT/'results/bulk_parent_geometry_raw_audit_v1/analysis.json').read_text())['materials']}
    output=ROOT/'results/bulk_directional_elastic_v2';output.mkdir(exist_ok=False)
    count=1024
    z=1-2*(np.arange(count)+.5)/count;phi=np.arange(count)*np.pi*(3-np.sqrt(5))
    sphere=np.column_stack([np.sqrt(1-z*z)*np.cos(phi),np.sqrt(1-z*z)*np.sin(phi),z])
    rows=[]
    for material in admitted:
        phase=material['phase'];source=next(r for r in catalog['archives'] if r['phase']==phase and not r.get('kind'))
        archive=ROOT/'results/server_bundles'/source['file']
        if hashlib.sha256(archive.read_bytes()).hexdigest()!=source['sha256']:raise ValueError('Raw DFT archive differs')
        prefix='campaigns/bulk_pilot_v1/'+phase+'/'
        tensors=[];evidence=[]
        with zipfile.ZipFile(archive) as raw,tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);qa=json.loads(raw.read(prefix+'elastic_QA.json'))
            if not qa['accepted']:raise ValueError('Unaccepted bulk tensor')
            for stage,potim in [('elastic',.015),('elastic_halfstep',.0075)]:
                leaf=root/stage;leaf.mkdir()
                for name in ['OUTCAR','vasprun.xml','INCAR','POSCAR']:(leaf/name).write_bytes(raw.read(prefix+stage+'/'+name))
                incar=Incar.from_file(leaf/'INCAR')
                if (incar['IBRION'],incar['ISIF'],incar['NFREE'])!=(6,3,2) or abs(incar['POTIM']-potim)>1e-12:raise ValueError('Native displacement workflow differs')
                if raw.read(prefix+stage+'/POSCAR')!=raw.read(prefix+'relax/CONTCAR'):raise ValueError('Tensor parent differs')
                quantum=charge_and_result(leaf)
                if quantum['charge_e']!=0:raise ValueError('Bulk reference charge differs')
                c=read_tensor(leaf/'OUTCAR')
                if np.abs(c-c.T).max()>.1:raise ValueError('Tensor asymmetry failed')
                tensors.append((c+c.T)/2)
                evidence.append(dict(stage=stage,OUTCAR_sha256=hashlib.sha256((leaf/'OUTCAR').read_bytes()).hexdigest(),
                    XML_sha256=hashlib.sha256((leaf/'vasprun.xml').read_bytes()).hexdigest(),all_displacement_SCF_checks_passed=True))
            cell=read(root/'elastic_halfstep/POSCAR',format='vasp').cell.array
        half=tensors[1];properties=vrh(half)
        if np.linalg.norm(tensors[0]-half)/np.linalg.norm(half)>.05 or not np.allclose(half,qa['Cij_GPa'],atol=1e-8,rtol=0):raise ValueError('Raw displacement comparison failed')
        if abs(properties['E_GPa']-material['E_GPa'])>1e-7:raise ValueError('Existing bulk property differs')
        vectors=dict(Cartesian_x=[1,0,0],Cartesian_y=[0,1,0],Cartesian_z=[0,0,1],
            DFT_cell_a=cell[0],DFT_cell_b=cell[1],DFT_cell_c=cell[2],normal_to_DFT_ab=np.cross(cell[0],cell[1]))
        directions={}
        for name,n in vectors.items():
            n=np.asarray(n,float);n/=np.linalg.norm(n);a,b=[directional_young(c,n) for c in tensors]
            directions[name]=dict(unit_Cartesian_direction=n.tolist(),E_halfstep_GPa=b,E_original_step_GPa=a,relative_step_change=(b-a)/b)
        values=np.array([directional_young(half,n) for n in sphere]);lo=int(values.argmin());hi=int(values.argmax())
        original_values=np.array([directional_young(tensors[0],n) for n in sphere])
        relative=np.abs(values-original_values)/values;worst=int(relative.argmax())
        row=dict(phase=phase,role=material['role'],source_archive=source,raw_evidence=evidence,Cij_GPa=half.tolist(),
            original_parent_geometry=parents[phase],original_VRH_E_GPa=properties['E_GPa'],directions=directions,
            sampled_minimum=dict(E_GPa=float(values[lo]),unit_Cartesian_direction=sphere[lo].tolist()),
            sampled_maximum=dict(E_GPa=float(values[hi]),unit_Cartesian_direction=sphere[hi].tolist()),
            sampled_anisotropy_ratio=float(values[hi]/values[lo]),global_extrema_proven=False,
            sampled_displacement_sensitivity=dict(maximum_relative_E_change=float(relative[worst]),
                unit_Cartesian_direction=sphere[worst].tolist(),E_original_step_GPa=float(original_values[worst]),
                E_halfstep_GPa=float(values[worst]),automatic_directional_precision_admission=False),
            stricter_geometry_continuation_required=material['stricter_geometry_continuation_required'],
            original_tensor_QA_replaced=False,full_phonon_stability_verified=False,
            fracture_toughness=None,ionic_conductivity_S_cm=None,new_quantum_calculations=0)
        rows.append(row)
    report=dict(materials=rows,sampled_unit_directions_Cartesian=sphere.tolist(),
        executed_analyzer_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        sample_count=count,sampling='deterministic_Fibonacci_sphere',
        crystal_axis_convention='a,b,c of each retained DFT POSCAR, not conventional CIF indices or author Miller planes',
        comparison_scope='derived compliance at original parent geometries; pending strict-geometry continuations remain pending',
        excluded_AgF='negative PBE shear eigenvalue, no stable directional modulus',
        excluded_Ag_reference='halfstep check still running',best_material=None,best_mixture_fraction=None)
    (output/'analysis.json').write_text(json.dumps(report,indent=2,allow_nan=False))
    (output/'executed_analyzer.py').write_bytes(Path(__file__).read_bytes())
    lines=['# 原始单相 DFT 张量的方向刚度派生量','',
        '从实际 OUTCAR 重建两位移 Cij，核 SCF、原子几何和原报告，再用工程剪切柔度求 E(n)。没有新增量子计算。',
        'a/b/c 是各自 DFT 原胞的直接基矢；不得当作常规晶胞指数或原作者晶面。采样范围来自1024个方向，不保证覆盖真正极值。','',
        '| 相 | VRH E / GPa | 沿DFT a | 沿DFT b | 沿DFT c | 采样 E 范围 / GPa | 采样最大位移敏感性 | 严格母体几何 |',
        '|---|---:|---:|---:|---:|---|---:|---|']
    for row in rows:
        d=row['directions'];values=[d['DFT_cell_'+a]['E_halfstep_GPa'] for a in 'abc']
        lines.append(f"| {row['phase']} | {row['original_VRH_E_GPa']:.3f} | {values[0]:.3f} | {values[1]:.3f} | {values[2]:.3f} | {row['sampled_minimum']['E_GPa']:.3f}–{row['sampled_maximum']['E_GPa']:.3f} | {100*row['sampled_displacement_sensitivity']['maximum_relative_E_change']:.2f}% | {'待GPU复核' if row['stricter_geometry_continuation_required'] else '通过原母体严格几何检查'} |")
    lines+=['','方向杨氏模量仍是小应变刚度，不能代替断裂韧性、延展应变、电子绝缘或离子电导率。较软方向不等于容易塑性变形。',
        'AgF 因负剪切本征值排除；Ag 参照尚待半步核查。表中 Li 是金属参照，不能列为绝缘 SEI 候选。',
        '每方向同时保留两位移 E 的变化；原 Cij 的相对范数检查并不自动给出每个方向 E 的同等误差保证。尚未确定最佳材料或配比。']
    (output/'summary.md').write_text('\n'.join(lines)+'\n',encoding='utf-8')
    print(json.dumps([dict(phase=r['phase'],a=r['directions']['DFT_cell_a']['E_halfstep_GPa'],
        b=r['directions']['DFT_cell_b']['E_halfstep_GPa'],c=r['directions']['DFT_cell_c']['E_halfstep_GPa'],
        sampled_range=[r['sampled_minimum']['E_GPa'],r['sampled_maximum']['E_GPa']]) for r in rows]))


if __name__=='__main__':main()
