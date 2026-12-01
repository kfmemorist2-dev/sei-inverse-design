"""Tighten completed seed cells to a consistent force/stress comparison baseline."""
from pathlib import Path
import argparse
import hashlib
import json
import os
import shutil
import sys
import numpy as np

ROOT=Path('<MAIN_SERVER_ROOT>/sei_inverse_design')
sys.path.insert(0,str(ROOT/'scripts'));sys.path.insert(0,str(ROOT))
from run_bulk_pilot import run,save
from native_elastic_contract import read_native_tensor,assess_tensor
from qualify_main_native_elastic import qualify
from sei import vrh


def main():
    if not os.getenv('SLURM_JOB_ID') or not os.getenv('CUDA_VISIBLE_DEVICES') or not os.getenv('SEI_VASP_GPU_APPROVAL'):
        raise RuntimeError('Actual Slurm GPU allocation and approved backend required')
    parser=argparse.ArgumentParser();parser.add_argument('--phase',choices=['Li2O'],required=True);args=parser.parse_args()
    parent=ROOT/'campaigns/bulk_pilot_v1'/args.phase
    convergence=json.loads((parent/'convergence.json').read_text())
    status=json.loads((parent/'status.json').read_text())
    qa=json.loads((parent/'elastic_QA.json').read_text())
    if not convergence['accepted'] or not qa['accepted'] or status['stage']!='elastic_complete_requires_tensor_QA':
        raise ValueError('Expected a closed, numerically converged parent; never duplicate a live calculation')
    work=ROOT/'campaigns/bulk_seed_relax_continuation_v1'/args.phase/('job_'+os.environ['SLURM_JOB_ID'])
    work.mkdir(parents=True,exist_ok=False)
    state=dict(stage='continuation_preflight',parent_status=status,parent_convergence=convergence,
        source_CONTCAR_sha256=hashlib.sha256((parent/'relax/CONTCAR').read_bytes()).hexdigest(),
        original_halfstep_QA=qa,reason='Consistent comparison baseline: final force <=.005eV/A and each residual-stress component <=.05GPa',
        Slurm_job=os.environ['SLURM_JOB_ID'],CPU_fallback_allowed=False,production_MD_admitted=False)
    save(work/'status.json',state)
    try:
        reviewed=ROOT/'campaigns/bulk_seed_relax_continuation_v1/Li2O/job_194873'
        old=json.loads((reviewed/'status.json').read_text())
        if old['stage']!='relaxation_requires_further_review':raise ValueError('Expected closed force/stress review stage, never a live calculation')
        position=reviewed/'relax2/CONTCAR'
        state.update(continuation_source=str(position),continuation_source_CONTCAR_sha256=hashlib.sha256(position.read_bytes()).hexdigest(),
            new_relaxation_stage_count=1,final_relaxation_stage='relax1',EDIFFG_eV_A=-.001,
            reason='Previous force-only stopping criterion left cubic residual stress .056515713GPa above unchanged .05GPa gate')
        save(work/'status.json',state)
        text=(parent/'relax/INCAR').read_text()
        changes=dict(EDIFF=1e-8,EDIFFG=-.001,NSW=200,POTIM=.2)
        text='\n'.join(line for line in text.splitlines() if line.split('=',1)[0].strip() not in changes)+'\n'
        text+=''.join(k+' = '+str(v)+'\n' for k,v in changes.items())
        for index in [1]:
            folder=work/('relax'+str(index));folder.mkdir()
            (folder/'INCAR').write_text(text);shutil.copy2(parent/convergence['chosen']/'KPOINTS',folder/'KPOINTS')
            state['stage']='GPU_relax'+str(index);save(work/'status.json',state)
            row=run(folder,position,parent/'POTCAR');position=folder/'CONTCAR'
        maximum_stress=max(abs(v) for r in row['stress_GPa'] for v in r)
        state.update(relaxation=row,maximum_stress_component_GPa=maximum_stress)
        if row['max_force_eV_A']>.005 or maximum_stress>.05:
            state['stage']='relaxation_requires_further_review';save(work/'status.json',state);return
        state['stage']='actual_node_native_elastic_qualification';save(work/'status.json',state)
        os.environ['SEI_GPU_ELASTIC_WORKFLOW_APPROVED']=str(qualify(ROOT))
        tensors=[]
        for index,potim in enumerate([.015,.0075]):
            folder=work/('elastic'+str(index));folder.mkdir()
            original=(parent/'INCAR.elastic').read_text()
            changes=dict(ENCUT=int(''.join(c for c in convergence['chosen'] if c.isdigit())),
                POTIM=potim,NCORE=1,NPAR=1,KPAR=1)
            text='\n'.join(line for line in original.splitlines() if line.split('=',1)[0].strip() not in changes)+'\n'
            text+=''.join(k+' = '+str(v)+'\n' for k,v in changes.items())
            (folder/'INCAR').write_text(text);shutil.copy2(parent/convergence['chosen']/'KPOINTS',folder/'KPOINTS')
            state['stage']='actual_GPU_elastic'+str(index);save(work/'status.json',state)
            run(folder,position,parent/'POTCAR');tensors.append(read_native_tensor(folder/'OUTCAR'))
        comparison=assess_tensor(tensors[0],tensors[1],.05,denominator='result')
        save(work/'result.json',dict(phase=args.phase,accepted=comparison['accepted'],
            Cij_GPa=tensors[1].tolist(),tensor_comparison=comparison,
            properties=vrh((tensors[1]+tensors[1].T)/2) if comparison['accepted'] else None,
            full_phonon_stability_verified=False,production_MD_admitted=False,
            ionic_conductivity=None,fracture_toughness=None,
            structure_scope='Original ordered COD seed '+args.phase+', stricter fully relaxed cell; previous raw tensors retained'))
        state['stage']='elastic_QA_complete' if comparison['accepted'] else 'elastic_QA_failed';save(work/'status.json',state)
    except Exception as exc:
        state.update(stage='failed_requires_review',error=str(exc));save(work/'status.json',state);raise


if __name__=='__main__':main()
