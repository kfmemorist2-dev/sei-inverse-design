"""Independent XC-sensitivity lane after PBE AgF fails positive stiffness.

Never replace/mix PBE reaction, elastic or MLFF labels with these results.
"""
from pathlib import Path
import hashlib
import json
import os
import re
import shutil
import sys
import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parent))
from run_bulk_pilot import run,save
from analyze_elastic import read_tensor
from validate_interface_snapshot import electron_charge_from_xml
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from sei import vrh

ROOT=Path('<MAIN_SERVER_ROOT>/sei_inverse_design')

def set_tags(text,values):
    for key,value in values.items():
        pattern=r'^'+re.escape(key)+r'\s*=.*$'
        if re.search(pattern,text,re.M):text=re.sub(pattern,f'{key} = {value}',text,flags=re.M)
        else:text+='\n'+key+' = '+str(value)+'\n'
    return text

def main():
    if not os.getenv('SLURM_JOB_ID'):raise RuntimeError('Slurm required')
    base=ROOT/'campaigns/electronic_hybrid_v1/AgF_k6_c1050'
    if not (base/'result.json').exists():raise ValueError('Need completed HSE06 parent probe')
    parent=ROOT/'campaigns/bulk_pilot_v1/AgF'
    d=ROOT/'campaigns/hybrid_mechanics_v1/AgF';d.mkdir(parents=True,exist_ok=True)
    provenance=dict(job_id=os.environ['SLURM_JOB_ID'],method='HSE06_PAW54_scalar_relativistic_no_SOC',
        ENCUT_eV=1050,kmesh=[6,6,6],
        initial_CONTCAR_sha256=hashlib.sha256((parent/'relax/CONTCAR').read_bytes()).hexdigest(),
        trigger='PBE native and halfstep AgF C44 negative; independent functional sensitivity check',
        PBE_learning_pool_admitted=False,PBE_reaction_energy_admitted=False,production_admitted=False,
        citations=['https://vasp.at/wiki/Phonons_from_finite_differences',
            'https://vasp.at/wiki/index.php/List_of_hybrid_functionals'])
    save(d/'provenance.json',provenance)
    def status(stage,**fields):save(d/'status.json',dict(stage=stage,**provenance,**fields))
    try:
        text=(base/'INCAR').read_text()
        relaxed=d/'relax';relaxed.mkdir(exist_ok=True)
        (relaxed/'INCAR').write_text(set_tags(text,dict(IBRION=2,NSW=160,ISIF=3,EDIFFG=-.005,POTIM=.3)))
        shutil.copy2(base/'KPOINTS',relaxed/'KPOINTS')
        status('HSE06_cell_and_ion_relaxation')
        relaxation=run(relaxed,parent/'relax/CONTCAR',parent/'POTCAR')
        if electron_charge_from_xml((relaxed/'vasprun.xml').read_bytes())!=0:raise ValueError('Nonneutral hybrid AgF')
        if relaxation['max_force_eV_A']>.012 or max(abs(x) for row in relaxation['stress_GPa'] for x in row)>.1:
            status('HSE06_relaxation_gate_failed',relaxation=relaxation);return
        tensors=[]
        for name,step in [('elastic',.015),('elastic_halfstep',.0075)]:
            folder=d/name;folder.mkdir(exist_ok=True)
            (folder/'INCAR').write_text(set_tags(text,dict(IBRION=6,NSW=1,ISIF=3,NFREE=2,POTIM=step)))
            shutil.copy2(base/'KPOINTS',folder/'KPOINTS')
            status('HSE06_'+name)
            run(folder,relaxed/'CONTCAR',parent/'POTCAR')
            tensors.append(read_tensor(folder/'OUTCAR'))
        a,b=tensors;difference=float(np.linalg.norm(a-b)/np.linalg.norm(b))
        asym=max(float(np.abs(c-c.T).max()) for c in tensors);sym=(b+b.T)/2
        result=dict(**provenance,Cij_GPa=sym.tolist(),tensor_halfstep_difference=difference,
            max_tensor_asymmetry_GPa=asym,relaxation=relaxation,
            kgrid_elastic_convergence_verified=False,full_phonon_stability_verified=False)
        try:
            result['properties']=vrh(sym)
            result['passed_halfstep_elastic_pilot']=bool(difference<=.05 and asym<=.1)
        except ValueError as exc:result.update(passed_halfstep_elastic_pilot=False,error=str(exc))
        result['stage']='HSE06_elastic_pilot_complete_requires_kgrid_and_physical_validation'
        save(d/'result.json',result);save(d/'status.json',result)
    except Exception as exc:status('failed',error=str(exc));raise

if __name__=='__main__':main()
