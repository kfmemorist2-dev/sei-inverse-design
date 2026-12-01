from pathlib import Path
import json
import os
import sys
import shutil

ROOT=Path('<MAIN_SERVER_ROOT>/sei_inverse_design')
sys.path.insert(0,str(ROOT/'scripts'))
from run_bulk_pilot import run,save

def main():
    if not os.getenv('SLURM_JOB_ID'): raise RuntimeError('Slurm allocation required')
    campaign=ROOT/'campaigns'/os.environ.get('SEI_CLEAVAGE_CAMPAIGN','cleavage_pilot_v1')
    entries=json.loads((campaign/'manifest.json').read_text())
    entry=entries[int(os.environ['SLURM_ARRAY_TASK_ID'])]
    d=campaign/entry['case']
    sd=d/'static'; sd.mkdir(exist_ok=True)
    for f in ['INCAR','KPOINTS']:shutil.copy2(d/f,sd/f)
    save(d/'status.json',dict(stage='rigid_static',job_id=os.environ['SLURM_JOB_ID']))
    result=run(sd,d/'POSCAR',ROOT/'campaigns/bulk_pilot_v1'/entry['phase']/'POTCAR')
    result.update(metadata=entry,stage='rigid_cleavage_energy_complete_not_fracture_toughness',production_accepted=False)
    save(d/'result.json',result);save(d/'status.json',result)

if __name__=='__main__':main()
