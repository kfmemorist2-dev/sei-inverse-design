"""Direct model Cij comparison, beyond near-zero equilibrium force tests."""
from pathlib import Path
import hashlib
import json
import os
import sys
import numpy as np

ROOT=Path('<MAIN_SERVER_ROOT>/sei_inverse_design')
sys.path.insert(0,str(ROOT));sys.path.insert(0,str(ROOT/'scripts'))
from sei import vrh
from analyze_elastic import read_tensor

def main():
    if not os.getenv('SLURM_JOB_ID'):raise RuntimeError('Slurm allocation required')
    import torch,sevenn
    from sevenn.calculator import SevenNetCalculator
    from ase.io import read
    from ase.optimize import BFGS
    torch.set_num_threads(int(os.environ['SLURM_CPUS_PER_TASK']))
    default_checkpoint=Path(sevenn.__file__).parent/'pretrained_potentials/SevenNet_0__11Jul2024/checkpoint_sevennet_0.pth'
    checkpoint=Path(os.environ.get('SEI_MODEL_CHECKPOINT',str(default_checkpoint)))
    suffix=os.environ.get('SEI_MODEL_REPORT_SUFFIX','')
    calc=SevenNetCalculator(model=str(checkpoint),device='cpu')
    rows=[];delta=.005
    manifest=json.loads((ROOT/'campaigns/bulk_pilot_v1/manifest.json').read_text())
    for phase in [x['phase'] for x in manifest if x['role']=='SEI_phase_seed']:
        d=ROOT/'campaigns/bulk_pilot_v1'/phase
        if not (d/'elastic/completed.json').exists():continue
        reference=read(d/'relax/CONTCAR',format='vasp')
        c=np.zeros((6,6)); cases=[]
        for j in range(6):
            stress=[]
            for sign in [-1,1]:
                eps=np.zeros((3,3))
                if j<3:eps[j,j]=sign*delta
                else:
                    a,b=[(1,2),(0,2),(0,1)][j-3]
                    eps[a,b]=eps[b,a]=sign*delta/2
                atoms=reference.copy();atoms.set_cell(reference.cell@(np.eye(3)+eps).T,scale_atoms=True)
                atoms.calc=calc
                opt=BFGS(atoms,logfile=None)
                ok=bool(opt.run(fmax=.001,steps=100))
                stress.append(atoms.get_stress()*160.21766208)
                cases.append(dict(component=j,sign=sign,force_converged=ok,
                    max_force_eV_A=float(np.linalg.norm(atoms.get_forces(),axis=1).max())))
            c[:,j]=(stress[1]-stress[0])/(2*delta)
        truth=read_tensor(d/'elastic/OUTCAR');truth=(truth+truth.T)/2
        sym=(c+c.T)/2
        entry=dict(phase=phase,C_model_GPa=c.tolist(),C_DFT_GPa=truth.tolist(),
            phase_used_in_finetune_training=bool(suffix and phase in ['LiF','Li2S']),
            max_asymmetry_GPa=float(abs(c-c.T).max()),
            relative_tensor_error=float(np.linalg.norm(sym-truth)/np.linalg.norm(truth)),
            strain_amplitude=delta,cases=cases)
        try:
            model_props,truth_props=vrh(sym),vrh(truth)
            entry.update(model_properties=model_props,DFT_properties=truth_props,
                relative_E_error=abs(model_props['E_GPa']/truth_props['E_GPa']-1),
                relative_B_over_G_error=abs(model_props['B_over_G']/truth_props['B_over_G']-1))
            entry['passed_elastic_pilot_screen']=bool(all(x['force_converged'] for x in cases)
                and entry['relative_tensor_error']<=.15 and entry['relative_E_error']<=.15
                and entry['relative_B_over_G_error']<=.20 and entry['max_asymmetry_GPa']<=.5)
        except ValueError as exc:entry.update(passed_elastic_pilot_screen=False,error=str(exc))
        rows.append(entry)
    report=dict(checkpoint=str(checkpoint),sha256=hashlib.sha256(checkpoint.read_bytes()).hexdigest(),
        results=rows,screen_limits=dict(tensor_relative=.15,E_relative=.15,B_over_G_relative=.20),
        interface_or_fracture_MD_admitted=False,
        interpretation='Model derivatives at DFT reference cells, with model ionic relaxation; not full domain validation')
    report['evaluation_relation']='LiF/Li2S in-sample, other chemical families held out from this fine-tune; foundation overlap unknown' if suffix else 'Foundation training overlap unknown'
    (ROOT/f'reports/SevenNet_elastic_validation{suffix}.json').write_text(json.dumps(report,indent=2,allow_nan=False))
    print(json.dumps([{k:v for k,v in r.items() if k not in ['C_model_GPa','C_DFT_GPa','cases']} for r in rows],indent=2))

if __name__=='__main__':main()
