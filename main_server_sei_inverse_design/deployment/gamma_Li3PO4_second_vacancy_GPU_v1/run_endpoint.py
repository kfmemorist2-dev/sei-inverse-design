"""Run the independent gamma-phosphate vacancy-site 40 relaxation on two Slurm GPUs."""
import json
import os
from pathlib import Path
import shutil

import numpy as np
from ase.io import read
from ase.geometry import find_mic
from scipy.optimize import linear_sum_assignment

from crystal_level1_contract import require_GPU_environment
from neb_raw_identity_contract import paw_signature, require_normal_gpu_termination, require_same_paw
from queue_dedicated_DFT_parity import charge_and_result
from run_bulk_pilot import run
import hashlib

ROOT = Path('<MAIN_SERVER_ROOT>/sei_inverse_design')


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def save(path, data):
    temporary = path.with_suffix('.json.tmp')
    temporary.write_text(json.dumps(data,indent=2,allow_nan=False))
    temporary.replace(path)


def main():
    require_GPU_environment(os.environ)
    if len(os.environ['CUDA_VISIBLE_DEVICES'].split(',')) != 2 or os.environ.get('SLURM_NTASKS') != '2':
        raise RuntimeError('Two allocated GPUs and two MPI ranks required')
    package = Path(__file__).resolve().parent
    manifest = package/'manifest.json'
    config = json.loads(manifest.read_bytes())
    for name, expected in config['files'].items():
        if sha(package/name)!=expected:
            raise ValueError('Frozen control file differs: '+name)
    if config['case']!=package.name or config['expected_vacancy_site_zero_based']!=40 or len(config['records'])!=1:
        raise ValueError('Wrong gamma phosphate capacity case')
    approval = json.loads(Path(os.environ['SEI_VASP_GPU_APPROVAL']).read_bytes())
    if not approval['accepted'] or approval['binary_sha256']!=config['required_GPU_binary_sha256']:
        raise ValueError('Approved GPU backend differs')
    paw = ROOT/config['private_PAW_source']
    if sha(paw)!=config['expected_PAW_sha256']:
        raise ValueError('Actual PAW differs from source path')
    source_xml = package/'source_parent_vasprun.xml'
    signature = paw_signature(source_xml.read_bytes())
    for row, count in zip(signature, (47,16,64)):
        row['atomspertype'] = count

    job = os.environ['SLURM_JOB_ID']
    work = ROOT/'campaigns'/config['case']/('job_'+job)
    work.mkdir(parents=True,exist_ok=False)
    shutil.copy2(Path(__file__),work/'executed_driver.py')
    state = dict(stage='starting',Slurm_job=job,package_manifest_sha256=sha(manifest),CPU_fallback_allowed=False)
    save(work/'status.json',state)
    save(work/'provenance.json',dict(PAW_sha256=sha(paw),actual_PAW_signature=signature,binary_sha256=approval['binary_sha256']))
    rows = {}
    position=package/'initial_seed_POSCAR'
    perfect=read(package/'perfect_reference_POSCAR',format='vasp')
    li_coordinates=perfect.positions[np.array(perfect.get_chemical_symbols())=='Li']
    li_site_indices=np.flatnonzero(np.array(perfect.get_chemical_symbols())=='Li')
    consecutive=0
    try:
        for step in range(65):
            final=consecutive>=2
            if step==64 and not final:
                raise RuntimeError('Vacancy endpoint still exceeds force threshold after 64 chunks')
            label='final_static' if final else f'relax_chunk_{step+1:02d}'
            spec=dict(folder=label,relax=not final)
            leaf = work/label
            leaf.mkdir()
            from pymatgen.io.vasp import Incar
            inc=Incar.from_file(package/'initial_static/INCAR')
            inc.update(IBRION=-1 if final else 2,NSW=0 if final else 8,ISIF=2,EDIFFG=-.001,POTIM=.15)
            inc.write_file(leaf/'INCAR')
            shutil.copy2(package/'initial_static/KPOINTS',leaf/'KPOINTS')
            state['stage'] = 'actual_GPU_'+label
            save(work/'status.json',state)
            values = run(leaf,position,paw)
            xml = (leaf/'vasprun.xml').read_bytes()
            require_same_paw(xml,signature)
            require_normal_gpu_termination((leaf/'OUTCAR').read_bytes(),(leaf/'vasp.stdout').read_bytes())
            q = charge_and_result(leaf)
            initial = read(leaf/'POSCAR',format='vasp')
            actual = read(leaf/'vasprun.xml',format='vasp-xml')
            if len(actual)!=127 or q['charge_e']!=-1 or q['NELECT']!=606 or not 1<=values['ionic_steps']<=(1 if final else 8):
                raise ValueError('Wrong actual static model')
            if actual.get_chemical_symbols()!=initial.get_chemical_symbols() or not np.allclose(actual.cell.array,initial.cell.array,atol=1e-7,rtol=0):
                raise ValueError('Frozen identity differs')
            _,distance = find_mic(actual.positions-initial.positions,initial.cell,pbc=True)
            if (final and max(distance)>1e-6) or not np.isfinite(q['forces_eV_A']).all() or not np.isfinite(q['stress_VASP_kbar']).all():
                raise ValueError('Frozen geometry or derivatives invalid')
            coordinates=actual.positions[np.array(actual.get_chemical_symbols())=='Li']
            shifts=(coordinates[:,None,:]-li_coordinates[None,:,:]).reshape((-1,3))
            _,lengths=find_mic(shifts,perfect.cell,pbc=True)
            distances=lengths.reshape((len(coordinates),len(li_coordinates)))
            atom_indices,site_indices=linear_sum_assignment(distances**2)
            vacant,=set(range(len(li_coordinates)))-set(site_indices)
            if li_site_indices[vacant]!=config['expected_vacancy_site_zero_based']:
                raise ValueError('Independent endpoint no longer occupies its defined vacancy basin')
            rows[label] = dict(spec=spec,energy_eV=q['energy_eV'],XML_sha256=sha(leaf/'vasprun.xml'),
                               actual_NELECT=q['NELECT'],actual_charge_e=q['charge_e'],
                               assigned_vacancy_zero_based=int(li_site_indices[vacant]),
                               Li_assignment_max_A=float(distances[atom_indices,site_indices].max()))
            save(work/'partial_result.json',rows)
            maximum=float(np.linalg.norm(q['forces_eV_A'],axis=1).max())
            if final:
                if maximum>.001:raise ValueError('Independent final force gate failed')
                break
            consecutive=consecutive+1 if maximum<=.001 else 0
            position=leaf/'CONTCAR'
        save(work/'result.json',dict(calls=rows,requires_independent_raw_audit=True,endpoint_relaxed=True))
        state['stage'] = 'closed_requires_independent_raw_audit'
        save(work/'status.json',state)
    except Exception as error:
        state.update(stage='failed_requires_review',error=str(error))
        save(work/'status.json',state)
        raise


if __name__=='__main__':
    main()
