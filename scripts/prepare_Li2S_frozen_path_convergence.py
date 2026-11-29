"""Independent cutoff/k-mesh checks at the converged pilot's frozen geometries."""
from pathlib import Path
import hashlib
import io
import json
import zipfile
import numpy as np
from ase.io import read,write
from pymatgen.io.vasp import Incar,Kpoints

ROOT=Path(__file__).resolve().parents[1]


def main():
    bundles=ROOT/'results/server_bundles';manifest=json.loads((bundles/'manifest.json').read_text())
    entry=next(x for x in manifest['archives'] if x.get('kind')=='diffusion_endpoints_and_closed_image_calls')
    raw=bundles/entry['file']
    if hashlib.sha256(raw.read_bytes()).hexdigest()!=entry['sha256']:raise ValueError('Source archive differs')
    prefix='campaigns/diffusion_pilot_v1/Li2S_VLi_minus1/neb_attempt_194786_r0/'
    with zipfile.ZipFile(raw) as archive:
        result=json.loads(archive.read(prefix+'neb_result.json'));trajectory=archive.read(prefix+'climb.traj')
    if not result['force_converged']:raise ValueError('Source NEB is not force converged')
    images=read(io.BytesIO(trajectory),format='traj',index='-7:')
    if len(images)!=7 or any(len(a)!=23 for a in images):raise ValueError('Unexpected source path')
    peak=int(np.argmax(result['energies_eV']))
    if peak in [0,6]:raise ValueError('Source has no intermediate saddle candidate')
    out=ROOT/'deployment/Li2S_frozen_path_convergence_v1';out.mkdir(exist_ok=False)
    records=[]
    for label,cutoff,mesh in [('k5',750,[5,5,5]),('cut950',950,[4,4,4])]:
        for geometry,index in [('initial',0),('saddle',peak)]:
            name=label+'_'+geometry;folder=out/name;folder.mkdir()
            write(folder/'POSCAR',images[index],format='vasp',direct=True,vasp5=True)
            incar=Incar.from_file(ROOT/'campaigns/diffusion_pilot_v1/Li2S_VLi_minus1/INCAR.endpoints')
            incar.update(ENCUT=cutoff,IBRION=-1,NSW=0,NCORE=1,NPAR=1,KPAR=1)
            incar.write_file(folder/'INCAR');Kpoints.gamma_automatic(mesh).write_file(folder/'KPOINTS')
            records.append(dict(endpoint=name,folder=name,setting=label,geometry=geometry,image_index=index,
                ENCUT_eV=cutoff,kmesh=mesh,reference_energy_eV=result['energies_eV'][index]))
    for path in out.rglob('*'):
        if path.is_file():path.write_bytes(path.read_bytes().replace(b'\r\n',b'\n'))
    meta=dict(case=out.name,phase='Li2S',atoms=23,charge_e=-1,NELECT=94,expected_paw_valence={'Li':3,'S':6},
        original_neb_job=194786,reference_pilot_barrier_eV=result['forward_barrier_eV'],
        source_archive=entry,source_trajectory_sha256=hashlib.sha256(trajectory).hexdigest(),
        reference_geometry_indices=[0,peak],convergence_target_frozen_energy_difference_eV=.01,
        limitation='Frozen initial/saddle energy differences; this is not an independently reoptimized NEB barrier or conductivity')
    config=dict(metadata=meta,records=records,private_PAW_source='parity_inputs/charged_vacancy_endpoint/POTCAR',
        calculation_kind='static_path_convergence',force_acceptance_eV_A=.025,
        files={str(path.relative_to(out)).replace('\\','/'):hashlib.sha256(path.read_bytes()).hexdigest() for path in out.rglob('*') if path.is_file()},
        production_transport_admitted=False,training_admitted=False)
    (out/'manifest.json').write_text(json.dumps(config,indent=2));print('Prepared',len(records),'actual frozen-geometry convergence tasks')


if __name__=='__main__':main()
