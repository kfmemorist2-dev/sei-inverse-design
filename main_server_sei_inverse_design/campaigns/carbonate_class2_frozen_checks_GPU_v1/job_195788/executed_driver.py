"""Run the six carbonate class-2 frozen controls in an allocated GPU job."""
import json
import os
from pathlib import Path
import shutil

import numpy as np
from ase.io import read
from ase.geometry import find_mic

from crystal_level1_contract import require_GPU_environment
from neb_raw_identity_contract import paw_signature, require_normal_gpu_termination, require_same_paw
from queue_dedicated_DFT_parity import charge_and_result
from run_bulk_pilot import run
from frozen_barrier_contract import summarize_pairs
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
    package = Path(__file__).resolve().parent
    manifest = package/'manifest.json'
    config = json.loads(manifest.read_bytes())
    for name, expected in config['files'].items():
        if sha(package/name)!=expected:
            raise ValueError('Frozen control file differs: '+name)
    if config['case']!=package.name or config['source_job']!=194979 or len(config['records'])!=6:
        raise ValueError('Wrong carbonate control case')
    approval = json.loads(Path(os.environ['SEI_VASP_GPU_APPROVAL']).read_bytes())
    if not approval['accepted'] or approval['binary_sha256']!=config['required_GPU_binary_sha256']:
        raise ValueError('Approved GPU backend differs')
    paw = ROOT/'campaigns/bulk_pilot_v1/Li2CO3/POTCAR'
    if sha(paw)!=config['expected_PAW_sha256']:
        raise ValueError('Actual PAW differs from source path')
    source_xml = package/'source_initial_vasprun.xml'
    signature = paw_signature(source_xml.read_bytes())

    job = os.environ['SLURM_JOB_ID']
    work = ROOT/'campaigns'/config['case']/('job_'+job)
    work.mkdir(parents=True,exist_ok=False)
    shutil.copy2(Path(__file__),work/'executed_driver.py')
    state = dict(stage='starting',Slurm_job=job,package_manifest_sha256=sha(manifest),CPU_fallback_allowed=False)
    save(work/'status.json',state)
    save(work/'provenance.json',dict(PAW_sha256=sha(paw),actual_PAW_signature=signature,binary_sha256=approval['binary_sha256']))
    rows = {}
    try:
        for spec in config['records']:
            label = spec['folder']
            leaf = work/label
            leaf.mkdir()
            for name in ('INCAR','KPOINTS'):
                shutil.copy2(package/label/name,leaf/name)
            state['stage'] = 'actual_GPU_'+label
            save(work/'status.json',state)
            values = run(leaf,package/label/'POSCAR',paw)
            xml = (leaf/'vasprun.xml').read_bytes()
            require_same_paw(xml,signature)
            require_normal_gpu_termination((leaf/'OUTCAR').read_bytes(),(leaf/'vasp.stdout').read_bytes())
            q = charge_and_result(leaf)
            initial = read(leaf/'POSCAR',format='vasp')
            actual = read(leaf/'vasprun.xml',format='vasp-xml')
            if len(actual)!=95 or q['charge_e']!=-1 or q['NELECT']!=446 or values['ionic_steps']!=1:
                raise ValueError('Wrong actual static model')
            if actual.get_chemical_symbols()!=initial.get_chemical_symbols() or not np.allclose(actual.cell.array,initial.cell.array,atol=1e-7,rtol=0):
                raise ValueError('Frozen identity differs')
            _,distance = find_mic(actual.positions-initial.positions,initial.cell,pbc=True)
            if max(distance)>1e-6 or not np.isfinite(q['forces_eV_A']).all() or not np.isfinite(q['stress_VASP_kbar']).all():
                raise ValueError('Frozen geometry or derivatives invalid')
            rows[label] = dict(spec=spec,energy_eV=q['energy_eV'],XML_sha256=sha(leaf/'vasprun.xml'),
                               actual_NELECT=q['NELECT'],actual_charge_e=q['charge_e'])
            save(work/'partial_result.json',rows)
        expected = [dict(spec,endpoint=spec['folder']) for spec in config['records']]
        summary = summarize_pairs(rows,expected,config['frozen_difference_target_eV'],config['reference_pilot_barrier_eV'])
        save(work/'result.json',dict(calls=rows,summary=summary,requires_independent_raw_audit=True))
        state['stage'] = 'closed_requires_independent_raw_audit'
        save(work/'status.json',state)
    except Exception as error:
        state.update(stage='failed_requires_review',error=str(error))
        save(work/'status.json',state)
        raise


if __name__=='__main__':
    main()
