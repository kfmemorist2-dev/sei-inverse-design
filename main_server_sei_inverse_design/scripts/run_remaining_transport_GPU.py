"""GPU Slurm endpoint calculations for all carbonate/phosphate path classes."""
from pathlib import Path
import hashlib
import json
import os
import shutil
import sys
import tarfile
import numpy as np

ROOT=Path('<MAIN_SERVER_ROOT>/sei_inverse_design')
sys.path.insert(0,str(ROOT/'scripts'))
from run_bulk_pilot import run,save
from validate_interface_snapshot import electron_charge_from_xml


def main():
    if not os.getenv('SLURM_JOB_ID') or not os.getenv('CUDA_VISIBLE_DEVICES') or not os.getenv('SEI_VASP_GPU_APPROVAL'):
        raise RuntimeError('Actual approved Slurm GPU allocation required')
    campaign=ROOT/'campaigns/remaining_transport_classes_v1'
    rows=json.loads((campaign/'manifest.json').read_text())['cases']
    index=int(os.environ['SLURM_ARRAY_TASK_ID']);row=rows[index//2];endpoint=['initial','final'][index%2]
    source=campaign/row['case'];leaf=source/endpoint
    for name in ['POSCAR','INCAR','KPOINTS']:
        if hashlib.sha256((leaf/name).read_bytes()).hexdigest()!=row['files'][endpoint+'/'+name]:
            raise ValueError('Frozen transport input differs')
    out=leaf/('job_'+os.environ['SLURM_JOB_ID']);out.mkdir(exist_ok=False)
    status=dict(stage='GPU_preflight',case=row['case'],endpoint=endpoint,source_record=row,
        CPU_fallback_allowed=False,production_transport_admitted=False)
    save(out/'status.json',status)
    try:
        for name in ['INCAR','KPOINTS']:shutil.copy2(leaf/name,out/name)
        species=(leaf/'POSCAR').read_text().splitlines()[5].split()
        versions=json.loads((ROOT/'campaigns/bulk_pilot_v1'/row['phase']/'paw_metadata.json').read_text())
        mapping={'Li':'Li_sv','C':'C','P':'P','O':'O'};blocks=[]
        with tarfile.open('/public/software/somepackages/VASP/potpaw_PBE.54.tar_0_0.gz','r:gz') as archive:
            for symbol in species:
                name=mapping[symbol];payload=archive.extractfile(name+'/POTCAR').read()
                expected=next(r['sha256'] for r in versions if r['species']==name)
                if hashlib.sha256(payload).hexdigest()!=expected:raise ValueError('PAW differs from bulk reference')
                blocks.append(payload)
        private=ROOT/'runtime/private_PAW_assemblies'/('job_'+os.environ['SLURM_JOB_ID'])
        private.mkdir(parents=True,exist_ok=False)
        paw=private/'POTCAR';paw.write_bytes(b''.join(blocks));save(out/'paw_metadata.json',versions)
        status['stage']='actual_GPU_endpoint_relaxation';save(out/'status.json',status)
        result=run(out,leaf/'POSCAR',paw)
        payload=(out/'vasprun.xml').read_bytes()
        if electron_charge_from_xml(payload)!=-1:raise ValueError('Actual electron charge differs')
        result.update(charge_e=-1,XML_sha256=hashlib.sha256(payload).hexdigest(),
            force_accepted=result['max_force_eV_A']<=.025,vacancy_identity_verified=False,
            NEB_ready=False,production_transport_admitted=False)
        save(out/'result.json',result)
        status['stage']='complete_requires_vacancy_identity_audit';save(out/'status.json',status)
    except Exception as exc:
        status.update(stage='failed_requires_review',error=str(exc));save(out/'status.json',status);raise


if __name__=='__main__':main()
