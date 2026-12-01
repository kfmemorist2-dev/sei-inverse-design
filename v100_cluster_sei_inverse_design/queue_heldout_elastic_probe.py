from pathlib import Path
from datetime import datetime,timezone
import argparse
import fcntl
import hashlib
import json
import os
import subprocess
import time

def main():
    p=argparse.ArgumentParser();p.add_argument('--project',type=Path,required=True)
    p.add_argument('--job',required=True);p.add_argument('--gpu',type=int,required=True)
    p.add_argument('--required-parity',type=Path,required=True)
    p.add_argument('--probe-package',default='heldout_elastic_v1')
    p.add_argument('--stress-measure',choices=['cauchy','PK2'],default='cauchy')
    args=p.parse_args();root=args.project
    out=root/'queue'/args.job;out.mkdir(parents=True,exist_ok=False)
    state=dict(pid=os.getpid(),stage='waiting_for_queue_lock',job=args.job,physical_gpu=args.gpu,
        created_utc=datetime.now(timezone.utc).isoformat(),production_MD_admitted=False)
    def update(**fields):
        state.update(fields);temp=out/'status.json.tmp';temp.write_text(json.dumps(state,indent=2));temp.replace(out/'status.json')
    update();lock=(root/'queue/worker.lock').open('a');fcntl.flock(lock,fcntl.LOCK_EX)
    try:
        if json.loads(args.required_parity.read_text())['all_comparisons_passed'] is not True:raise ValueError('GPU portability prerequisite failed')
        update(stage='GPU_health_gate')
        while True:
            subprocess.run(['/usr/bin/python3','<V100_SERVER_ROOT>/dft_truthset/v100_health_gate_v1.py',
                '--mode','wait-launch','--gpu',str(args.gpu),'--stable-samples','3','--interval-sec','60',
                '--jsonl',str(out/'health.jsonl')],check=True)
            memory=int(subprocess.check_output(['/usr/lib/wsl/lib/nvidia-smi','--id='+str(args.gpu),
                '--query-gpu=memory.used','--format=csv,noheader,nounits'],text=True).strip())
            if memory<256:break
            update(stage='waiting_for_free_GPU',observed_memory_used_MiB=memory);time.sleep(60)
        os.environ['CUDA_VISIBLE_DEVICES']=str(args.gpu)
        import numpy as np
        import torch
        from ase.io import read
        from ase.optimize import BFGS
        from sevenn.calculator import SevenNetCalculator
        package=root/'deployment'/args.probe_package
        import sys
        sys.path.insert(0,str(package));from sei import vrh
        if args.stress_measure=='PK2':from sei import cauchy_to_second_piola
        torch.set_num_threads(2)
        config=json.loads((package/'manifest.json').read_text())
        if hashlib.sha256((package/'sei.py').read_bytes()).hexdigest()!=config['sei_py_sha256']:raise ValueError('Numerical helper changed')
        models=root/'deployment/portable_probe_v1'
        model_manifest=json.loads((models/'manifest.json').read_text())
        for name,digest in model_manifest['files'].items():
            if hashlib.sha256((models/name).read_bytes()).hexdigest()!=digest:raise ValueError('Model package changed')
        rows=[];delta=config['delta_engineering_strain']
        for model,path in model_manifest['models'].items():
            calc=SevenNetCalculator(model=str(models/path),device='cuda:0')
            for record in config['phases']:
                source=package/record['structure_file']
                if hashlib.sha256(source.read_bytes()).hexdigest()!=record['structure_file_sha256']:raise ValueError('Probe geometry changed')
                reference=read(source);c=np.zeros((6,6));c_raw=np.zeros((6,6));cases=[]
                baseline=reference.copy();baseline.calc=calc
                baseline_ok=bool(BFGS(baseline,logfile=None).run(fmax=config['ionic_fmax_eV_A'],steps=config['ionic_steps_max']))
                baseline_stress=baseline.get_stress(voigt=False)*160.21766208
                for j in range(6):
                    stresses=[];raw_stresses=[]
                    for sign in [-1,1]:
                        update(stage='relaxed_ion_elastic_probe',model=model,phase=record['phase'],component=j,sign=sign)
                        eps=np.zeros((3,3))
                        if j<3:eps[j,j]=sign*delta
                        else:
                            a,b=[(1,2),(0,2),(0,1)][j-3];eps[a,b]=eps[b,a]=sign*delta/2
                        atoms=reference.copy();atoms.set_cell(reference.cell@(np.eye(3)+eps).T,scale_atoms=True);atoms.calc=calc
                        optimizer=BFGS(atoms,logfile=None)
                        ok=bool(optimizer.run(fmax=config['ionic_fmax_eV_A'],steps=config['ionic_steps_max']))
                        sigma=atoms.get_stress(voigt=False)*160.21766208
                        material=cauchy_to_second_piola(sigma,np.eye(3)+eps) if args.stress_measure=='PK2' else sigma
                        order=([0,1,2,1,0,0],[0,1,2,2,2,1])
                        stresses.append(material[order]);raw_stresses.append(sigma[order])
                        cases.append(dict(component=j,sign=sign,force_converged=ok,
                            max_force_eV_A=float(np.linalg.norm(atoms.get_forces(),axis=1).max()),
                            final_cell_A=atoms.cell.array.tolist(),final_positions_A=atoms.positions.tolist(),
                            Cauchy_stress_GPa=sigma.tolist(),material_stress_GPa=material.tolist()))
                    c[:,j]=(stresses[1]-stresses[0])/(2*delta)
                    c_raw[:,j]=(raw_stresses[1]-raw_stresses[0])/(2*delta)
                sym=(c+c.T)/2;truth=np.array(record['C_DFT_GPa'])
                result=dict(model=model,phase=record['phase'],C_model_GPa=c.tolist(),C_DFT_GPa=truth.tolist(),cases=cases,
                    C_Cauchy_tangent_GPa=c_raw.tolist(),stress_measure=args.stress_measure,
                    baseline_model_stress_GPa=baseline_stress.tolist(),baseline_ionic_force_converged=baseline_ok,
                    relative_tensor_error=float(np.linalg.norm(sym-truth)/np.linalg.norm(truth)),
                    max_tensor_asymmetry_GPa=float(np.abs(c-c.T).max()),relation=record['relation'],
                    DFT_QA_sha256=record['DFT_QA_sha256'])
                try:
                    mp,tp=vrh(sym),vrh(truth)
                    result.update(model_properties=mp,DFT_properties=tp,relative_E_error=abs(mp['E_GPa']/tp['E_GPa']-1),
                        relative_B_over_G_error=abs(mp['B_over_G']/tp['B_over_G']-1))
                    limits=config['screen_limits']
                    result['passed_elastic_pilot_screen']=bool(all(r['force_converged'] for r in cases)
                        and result['relative_tensor_error']<=limits['relative_tensor']
                        and result['relative_E_error']<=limits['relative_E']
                        and result['relative_B_over_G_error']<=limits['relative_B_over_G']
                        and result['max_tensor_asymmetry_GPa']<=limits['max_tensor_asymmetry_GPa'])
                except ValueError as exc:result.update(passed_elastic_pilot_screen=False,error=str(exc))
                rows.append(result)
                (out/'result_partial.json').write_text(json.dumps(dict(results=rows),indent=2,allow_nan=False))
        (out/'result.json').write_text(json.dumps(dict(results=rows,configuration=config,models=model_manifest,
            production_MD_admitted=False,interpretation='Two fixed model versions on two fine-tune-held-out chemical families only'),indent=2,allow_nan=False))
        update(stage='complete',finished_utc=datetime.now(timezone.utc).isoformat())
    except Exception as exc:update(stage='failed',error=str(exc));raise

if __name__=='__main__':main()
