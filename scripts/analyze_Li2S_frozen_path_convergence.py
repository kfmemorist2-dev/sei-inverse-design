"""Analyze frozen-path numerical sensitivity without relabelling it as a new NEB."""
from pathlib import Path
import hashlib
import json
import tarfile
import zipfile
import io
import numpy as np
from pymatgen.io.vasp import Poscar

ROOT=Path(__file__).resolve().parents[1]


def main():
    source=ROOT/'results/Li2S_frozen_path_convergence_v1'
    result=json.loads((source/'result.json').read_text()); meta=result['metadata']
    archive=ROOT/'results/dedicated_hosts/Li2S_frozen_path_convergence_GPU_v1_20261105_completed.tar.gz'
    rows=[]; geometries={}
    with tarfile.open(archive) as tar:
        for row in result['results']:
            label=row['endpoint']
            member=next(m for m in tar.getmembers() if m.name.endswith('/'+label+'_raw.zip'))
            with zipfile.ZipFile(io.BytesIO(tar.extractfile(member).read())) as z:
                if hashlib.sha256(z.read('vasprun.xml')).hexdigest()!=row['XML_sha256']:
                    raise ValueError('Frozen static XML differs')
                geometry=Poscar.from_str(z.read('POSCAR').decode()).structure
                final=Poscar.from_str(z.read('CONTCAR').decode()).structure
                delta=geometry.frac_coords-final.frac_coords; delta-=np.rint(delta)
                if not np.allclose(geometry.lattice.matrix,final.lattice.matrix,atol=1e-7,rtol=0) or abs(delta).max()>1e-7:
                    raise ValueError('A frozen geometry changed')
                geometries[label]=geometry
    for setting in ['k5','cut950']:
        initial=next(r for r in result['results'] if r['endpoint']==setting+'_initial')
        saddle=next(r for r in result['results'] if r['endpoint']==setting+'_saddle')
        for row in [initial,saddle]:
            if row['NELECT']!=94 or row['charge_e']!=-1 or row['calculation_kind']!='static_path_convergence':
                raise ValueError('Wrong electron/frozen-static contract')
        difference=saddle['energy_eV']-initial['energy_eV']
        change=difference-meta['reference_pilot_barrier_eV']
        rows.append(dict(setting=setting,ENCUT_eV=initial['source_record']['ENCUT_eV'],
            kmesh=initial['source_record']['kmesh'],frozen_saddle_minus_initial_eV=difference,
            change_from_reference_eV=change,accepted_frozen_energy_difference=abs(change)<=meta['convergence_target_frozen_energy_difference_eV']))
    for geometry in ['initial','saddle']:
        a,b=geometries['k5_'+geometry],geometries['cut950_'+geometry]
        if not np.allclose(a.lattice.matrix,b.lattice.matrix,atol=1e-10,rtol=0) or not np.allclose(a.frac_coords,b.frac_coords,atol=1e-10,rtol=0):
            raise ValueError('The two numerical checks used different geometries')
    report=dict(reference_pilot_barrier_eV=meta['reference_pilot_barrier_eV'],checks=rows,
        frozen_geometry_numerical_sensitivity_accepted=all(r['accepted_frozen_energy_difference'] for r in rows),
        source_result_sha256=hashlib.sha256((source/'result.json').read_bytes()).hexdigest(),
        raw_archive_sha256=hashlib.sha256(archive.read_bytes()).hexdigest(),
        reoptimized_NEB_at_stronger_settings=False,size_convergence=False,charge_concentration_convergence=False,
        complete_migration_network=False,ionic_conductivity=None,production_transport_admitted=False)
    (source/'analysis.json').write_text(json.dumps(report,indent=2))
    lines=['# Li₂S 已收敛试算路径的冻结构型数值检查','',
        '原23原子、q=−1/NELECT94的单路径CI-NEB势垒为0.35643908 eV。以下只重新计算同一初态和峰值构型；XML哈希、电子数、静态几何不变及两组检查使用同一几何均已核查。','',
        '| 检查 | 峰值−初态（eV） | 相对原路径变化（meV） |','|---|---:|---:|']
    lines += [f"| {r['ENCUT_eV']} eV / k{'×'.join(map(str,r['kmesh']))} | {r['frozen_saddle_minus_initial_eV']:.8f} | {r['change_from_reference_eV']*1000:.6f} |" for r in rows]
    lines += ['','两项均小于预设0.01 eV门槛。这支持所检查构型的数值能差稳定性；不代表更强设置下重新优化过整条路径，仍需超胞尺寸、电荷浓度和迁移网络检查。尚无绝对离子电导率。']
    (source/'analysis.md').write_text('\n'.join(lines)+'\n',encoding='utf-8')
    print(json.dumps(report))


if __name__=='__main__':main()
