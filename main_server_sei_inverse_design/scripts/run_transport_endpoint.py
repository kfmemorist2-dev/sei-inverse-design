from pathlib import Path
import json
import os
import re
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from run_bulk_pilot import run,save
from validate_interface_snapshot import electron_charge_from_xml

ROOT=Path('<MAIN_SERVER_ROOT>/sei_inverse_design')

def main():
    if not os.getenv('SLURM_JOB_ID'):raise RuntimeError('Slurm allocation required')
    campaign=ROOT/'campaigns/transport_endpoints_v2'
    entry=json.loads((campaign/'manifest.json').read_text())[int(os.environ['SLURM_ARRAY_TASK_ID'])]
    case=campaign/entry['case'];folder=case/entry['endpoint']
    meta=json.loads((case/'metadata.json').read_text())
    status=dict(job_id=os.environ['SLURM_JOB_ID'],entry=entry,stage='endpoint_relaxation',production_transport_admitted=False)
    save(folder/'status.json',status)
    try:
        parent=ROOT/'campaigns/bulk_pilot_v1'/entry['phase']
        paw=parent/'POTCAR'
        actual_valences=[float(x) for x in re.findall(r'ZVAL\s*=\s*([\d.]+)',paw.read_text(errors='replace'))]
        lines=(folder/'POSCAR').read_text().splitlines();species=lines[5].split();counts=[int(x) for x in lines[6].split()]
        if actual_valences!=[meta['expected_paw_valence'][s] for s in species]:raise ValueError('Actual PAW valence mismatch')
        if sum(n*z for n,z in zip(counts,actual_valences))-meta['charge_e']!=meta['NELECT']:
            raise ValueError('Endpoint electron count mismatch')
        calculation=folder/'relax';calculation.mkdir(exist_ok=True)
        import shutil
        for name in ['INCAR','KPOINTS']:shutil.copy2(folder/name,calculation/name)
        result=run(calculation,folder/'POSCAR',paw)
        charge=electron_charge_from_xml((calculation/'vasprun.xml').read_bytes())
        if charge!=meta['charge_e']:raise ValueError('Actual VASP charge differs from contract')
        result.update(charge_e=charge,force_converged=result['max_force_eV_A']<=.025,
            vacancy_identity_verified=False,NEB_ready=False,metadata=meta,
            stage='endpoint_complete_requires_vacancy_identity_audit',production_transport_admitted=False)
        save(folder/'result.json',result);save(folder/'status.json',result)
    except Exception as exc:
        save(folder/'status.json',dict(status,stage='failed',error=str(exc)));raise

if __name__=='__main__':main()
