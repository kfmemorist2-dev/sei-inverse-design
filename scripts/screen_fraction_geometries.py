"""Queued prospective static screening for DFT query priority, never SEI ranking."""
from pathlib import Path
from datetime import datetime,timezone
import argparse
import fcntl
import hashlib
import json
import os

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--project',type=Path,required=True)
    p.add_argument('--job',required=True)
    p.add_argument('--required-parity',type=Path,required=True)
    p.add_argument('--allow-standalone',action='store_true')
    p.add_argument('--device',choices=['cuda:0'],default='cuda:0')
    p.add_argument('--probe-package',default='fraction_probe_v1')
    args=p.parse_args()
    if not os.getenv('SLURM_JOB_ID') and not args.allow_standalone:raise RuntimeError('Authorized queue required')
    root=args.project;out=root/'queue'/args.job;out.mkdir(parents=True,exist_ok=False)
    status=dict(pid=os.getpid(),job=args.job,stage='waiting_for_queue_lock',
        created_utc=datetime.now(timezone.utc).isoformat(),production_MD_admitted=False)
    def update(**fields):
        status.update(fields);tmp=out/'status.json.tmp';tmp.write_text(json.dumps(status,indent=2));tmp.replace(out/'status.json')
    update()
    lock=(root/'queue/worker.lock').open('a');fcntl.flock(lock,fcntl.LOCK_EX)
    try:
        parity=json.loads(args.required_parity.read_text())
        if parity['all_comparisons_passed'] is not True:raise ValueError('Prior portability gate not passed')
        import numpy as np
        import torch
        from ase.io import read
        from sevenn.calculator import SevenNetCalculator
        torch.set_num_threads(2)
        if not torch.cuda.is_available():raise RuntimeError('GPU required; CPU fallback forbidden by user')
        update(device=args.device,CUDA_VISIBLE_DEVICES=os.getenv('CUDA_VISIBLE_DEVICES'))
        package=root/'deployment/portable_probe_v1'
        models=json.loads((package/'manifest.json').read_text())
        for name,digest in models['files'].items():
            if hashlib.sha256((package/name).read_bytes()).hexdigest()!=digest:raise ValueError('Model package changed')
        probe=root/'deployment'/args.probe_package
        manifest=json.loads((probe/'manifest.json').read_text())
        if hashlib.sha256((probe/'geometries.extxyz').read_bytes()).hexdigest()!=manifest['file_sha256']:
            raise ValueError('Structure package changed')
        frames=read(probe/'geometries.extxyz',index=':')
        predictions={}
        for name,path in models['models'].items():
            update(stage='static_predictions',model=name,completed_structures=0)
            calc=SevenNetCalculator(model=str(package/path),device=args.device)
            predictions[name]=[]
            for i,source in enumerate(frames):
                atoms=source.copy();atoms.calc=calc
                force=atoms.get_forces()
                predictions[name].append(dict(case=source.info['case'],energy_eV=float(atoms.get_potential_energy()),
                    forces_eV_A=force.tolist(),stress_eV_A3=atoms.get_stress(voigt=False).tolist()))
                update(completed_structures=i+1)
        names=list(models['models'])
        if len(names)!=2:raise ValueError('Exactly two fixed model versions required')
        queries=[]
        for i,frame in enumerate(frames):
            a,b=[predictions[name][i] for name in names]
            difference=np.abs(np.array(a['forces_eV_A'])-b['forces_eV_A'])
            mask=frame.arrays['interface_mask']
            if not mask.any():raise ValueError('Empty internal-interface mask')
            queries.append(dict(case=frame.info['case'],atoms=len(frame),
                target_fraction=frame.info['target_fraction'],actual_fraction=frame.info['actual_fraction'],
                interface_force_disagreement_MAE_eV_A=float(difference[mask].mean()),
                interface_force_disagreement_max_eV_A=float(difference[mask].max()),
                maximum_force_disagreement_eV_A=float(difference.max()),
                source_structure_sha256=frame.info['source_sha256']))
        queries.sort(key=lambda row:row['interface_force_disagreement_MAE_eV_A'],reverse=True)
        result=dict(predictions=predictions,DFT_query_priority=queries,
            model_files=models['files'],geometry_manifest=manifest,
            parity_report_sha256=hashlib.sha256(args.required_parity.read_bytes()).hexdigest(),
            interpretation='Disagreement prioritizes new DFT checks; it is not a calibrated error estimate or a physical performance ranking',
            best_SEI_fraction=None,DFT_labels_created=0,production_MD_admitted=False)
        (out/'result.json').write_text(json.dumps(result,indent=2,allow_nan=False))
        update(stage='complete',finished_utc=datetime.now(timezone.utc).isoformat(),structures=len(frames))
    except Exception as exc:
        update(stage='failed',error=str(exc));raise

if __name__=='__main__':main()
