#!/usr/bin/env python3
"""Slurm-queued prospective three-model interface screening; no ranking as physical performance."""
from pathlib import Path
from datetime import datetime, timezone
import argparse, fcntl, hashlib, json, os, itertools

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--project',required=True)
    ap.add_argument('--job',required=True)
    ap.add_argument('--required-parity',required=True)
    ap.add_argument('--model-packages',nargs='+',required=True)
    ap.add_argument('--probe-package',required=True)
    ap.add_argument('--device',default='cuda:0')
    args=ap.parse_args()
    if not os.getenv('SLURM_JOB_ID'): raise RuntimeError('Authorized queue required')
    root=Path(args.project); out=root/'queue'/args.job; out.mkdir(parents=True, exist_ok=True)
    status={'stage':'waiting_for_queue_lock','created_utc':datetime.now(timezone.utc).isoformat(),'production_MD_admitted':False}
    def update(**kw):
        status.update(kw); tmp=out/'status.json.tmp'; tmp.write_text(json.dumps(status,indent=2)); tmp.replace(out/'status.json')
    update()
    lock=(root/'queue/worker.lock').open('a'); fcntl.flock(lock, fcntl.LOCK_EX)
    try:
        parity=json.loads(Path(args.required_parity).read_text())
        if parity.get('all_comparisons_passed') is not True: raise ValueError('Prior portability gate not passed')
        import numpy as np
        import torch
        from ase.io import read
        from sevenn.calculator import SevenNetCalculator
        torch.set_num_threads(2)
        if not torch.cuda.is_available(): raise RuntimeError('GPU required; CPU fallback forbidden by user')
        update(stage='loading_models', model_packages=args.model_packages, device=args.device)
        specs=[]
        for pkg_name in args.model_packages:
            package=root/'deployment'/pkg_name
            manifest=json.loads((package/'manifest.json').read_text())
            for rel, expected in manifest['files'].items():
                digest=hashlib.sha256((package/rel).read_bytes()).hexdigest()
                if digest != expected: raise ValueError('Model package changed: '+pkg_name+'/'+rel)
            for name, rel in manifest['models'].items():
                specs.append({'package':pkg_name,'name':name,'path':str(package/rel),'manifest':manifest,'sha256':hashlib.sha256((package/rel).read_bytes()).hexdigest()})
        probe=root/'deployment'/args.probe_package
        pm=json.loads((probe/'manifest.json').read_text())
        if pm.get('file_sha256') != hashlib.sha256((probe/'geometries.extxyz').read_bytes()).hexdigest():
            raise ValueError('Probe geometry manifest mismatch')
        frames=read(probe/'geometries.extxyz', index=':')
        predictions={}
        for spec in specs:
            update(stage='model_predictions', model=spec['name'], package=spec['package'], completed_frames=0, total_frames=len(frames))
            calc=SevenNetCalculator(model=str(spec['path']), device=args.device)
            predictions[spec['name']]=[]
            for i, src in enumerate(frames):
                atoms=src.copy(); atoms.calc=calc
                forces=atoms.get_forces()
                predictions[spec['name']].append({
                    'frame': i,
                    'case': src.info.get('case'),
                    'energy_eV': float(atoms.get_potential_energy()),
                    'forces_eV_A': forces.tolist(),
                    'stress_eV_A3': atoms.get_stress(voigt=False).tolist(),
                })
                update(completed_frames=i+1)
        names=[s['name'] for s in specs]
        pairs=list(itertools.combinations(names, 2))
        rows=[]
        for i, frame in enumerate(frames):
            mask=frame.arrays['interface_mask']
            if not mask.any(): raise ValueError('Empty interface mask')
            pair_metrics=[]
            for a,b in pairs:
                diff=np.abs(np.asarray(predictions[a][i]['forces_eV_A']) - np.asarray(predictions[b][i]['forces_eV_A']))
                pair_metrics.append({
                    'models':[a,b],
                    'interface_force_disagreement_MAE_eV_A':float(diff[mask].mean()),
                    'interface_force_disagreement_max_eV_A':float(diff[mask].max()),
                    'maximum_force_disagreement_eV_A':float(diff.max())
                })
            rows.append({
                'frame':i,
                'case':frame.info.get('case'),
                'atoms':len(frame),
                'target_fraction':float(frame.info.get('target_fraction')),
                'actual_fraction':float(frame.info.get('actual_fraction')),
                'interface_force_disagreement_mean_across_pairs_eV_A':float(np.mean([p['interface_force_disagreement_MAE_eV_A'] for p in pair_metrics])),
                'pair_metrics':pair_metrics,
                'source_structure_sha256':frame.info.get('source_sha256')
            })
        rows.sort(key=lambda r:r['interface_force_disagreement_mean_across_pairs_eV_A'], reverse=True)
        result={
            'predictions':predictions,
            'models':specs,
            'probe_manifest':pm,
            'parity_report_sha256':hashlib.sha256(Path(args.required_parity).read_bytes()).hexdigest(),
            'model_disagreement_ranking':rows,
            'interpretation':'Higher inter-model disagreement only prioritizes future DFT checks; it is not a calibrated error estimate, property ranking, or production admission',
            'best_SEI_fraction':None,
            'DFT_labels_created':0,
            'production_MD_admitted':False,
            'created_utc':datetime.now(timezone.utc).isoformat()
        }
        (out/'result.json').write_text(json.dumps(result, indent=2)+'\n')
        update(stage='complete', finished_utc=datetime.now(timezone.utc).isoformat(), models=len(specs), frames=len(frames))
    except Exception as exc:
        update(stage='failed', error=str(exc)); raise

if __name__=='__main__': main()
