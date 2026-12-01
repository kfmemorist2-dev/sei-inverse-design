"""Allocated-node endpoint relaxation and ASE CI-NEB with VASP forces."""
from pathlib import Path
import json
import os
import re
import shutil
import subprocess
import sys

if not os.getenv('SLURM_JOB_ID'): raise RuntimeError('Slurm allocation required')
ROOT=Path('<MAIN_SERVER_ROOT>/sei_inverse_design')
sys.path.insert(0,str(ROOT/'scripts'))
from run_bulk_pilot import parse_static,save

def main():
    import ase
    from ase.io import read,write
    from ase.calculators.vasp import Vasp
    from ase.mep import NEB
    from ase.optimize import FIRE
    d=ROOT/'campaigns/diffusion_pilot_v1/Li2S_VLi_minus1'
    meta=json.loads((d/'metadata.json').read_text())
    status=dict(stage='endpoint_relaxation',job_id=os.environ['SLURM_JOB_ID'],
        method='ASE_CI_NEB',ase_version=ase.__version__,production_accepted=False)
    save(d/'status.json',status)
    paw=ROOT/'campaigns/bulk_pilot_v1/Li2S/POTCAR'
    # Confirm the physical electron count against the actual PAW metadata.
    text=paw.read_text(errors='replace')
    zval=[float(x) for x in re.findall(r'ZVAL\s*=\s*([\d.]+)',text)]
    if zval != [3.0,6.0]: raise ValueError('Unexpected Li_sv/S valence order')
    command='mpirun -np '+os.environ['SLURM_NTASKS']+' /public/software/somepackages/VASP/vasp.6.4.2/bin/vasp_std > vasp.stdout'
    endpoints=[]
    for name in ['initial','final']:
        sd=d/name
        if not (sd/'completed.json').exists():
            shutil.copy2(d/'INCAR.endpoints',sd/'INCAR'); shutil.copy2(d/'KPOINTS',sd/'KPOINTS'); shutil.copy2(paw,sd/'POTCAR')
            subprocess.run(command,cwd=sd,shell=True,check=True)
            result=parse_static(sd)
            if result['max_force_eV_A']>.025: raise ValueError(name+' endpoint force not converged')
            save(sd/'completed.json',result)
        endpoints.append(read(sd/'CONTCAR',format='vasp'))
    initial,final=endpoints
    images=[initial]+[initial.copy() for _ in range(meta['intermediate_images'])]+[final]
    neb=NEB(images,climb=False,method='improvedtangent',parallel=False)
    neb.interpolate(mic=True)
    # ASE can use a task-local PAW tree prepared on the allocated node only.
    pproot=ROOT/'runtime/paw54/potpaw_PBE'
    pproot.mkdir(parents=True,exist_ok=True)
    # Reuse already prepared PAW blocks; do not expose them in result exports.
    blocks=text.split('End of Dataset')
    for species,block in zip(['Li_sv','S'],blocks):
        pd=pproot/species; pd.mkdir(exist_ok=True)
        (pd/'POTCAR').write_text(block+'End of Dataset\n')
    os.environ['VASP_PP_PATH']=str(pproot.parent)
    for i,atoms in enumerate(images):
        atoms.calc=Vasp(directory=str(d/f'neb/image{i:02d}'),command=command,
            xc='PBE',setups={'Li':'_sv'},encut=750,kpts=[4,4,4],gamma=True,
            ediff=1e-7,ismear=0,sigma=.05,lreal=False,lasph=True,addgrid=True,
            isym=0,ispin=1,nelect=meta['NELECT'],nelm=160,algo='Normal',
            lwave=False,lcharg=False,ibrion=-1,nsw=0)
    status['stage']='NEB_precondition'; save(d/'status.json',status)
    optimizer=FIRE(neb,trajectory=str(d/'neb_precondition.traj'),logfile=str(d/'neb_precondition.log'))
    pre=optimizer.run(fmax=.12,steps=80)
    status.update(stage='CI_NEB',precondition_converged=bool(pre)); save(d/'status.json',status)
    neb.climb=True
    optimizer=FIRE(neb,trajectory=str(d/'neb_climb.traj'),logfile=str(d/'neb_climb.log'))
    ok=optimizer.run(fmax=.04,steps=160)
    energies=[float(a.get_potential_energy()) for a in images]
    result=dict(energies_eV=energies,forward_barrier_eV=max(energies)-energies[0],
        reverse_barrier_eV=max(energies)-energies[-1],force_converged=bool(ok),
        metadata=meta,status='pilot_path_requires_size_and_charge_validation')
    save(d/'neb_result.json',result)
    status.update(stage='CI_NEB_complete' if ok else 'CI_NEB_needs_more_optimization',
                  force_converged=bool(ok)); save(d/'status.json',status)

if __name__=='__main__':
    try: main()
    except Exception as exc:
        save(ROOT/'campaigns/diffusion_pilot_v1/Li2S_VLi_minus1/error.json',dict(error=str(exc)))
        raise
