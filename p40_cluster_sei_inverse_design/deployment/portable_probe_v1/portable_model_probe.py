"""Hash-locked cross-machine energy/force/virial parity; no DFT/MD labels."""
from pathlib import Path
import argparse
import hashlib
import importlib.metadata
import json
import os

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--root',type=Path,required=True)
    p.add_argument('--device',default='cpu')
    p.add_argument('--output',type=Path,required=True)
    p.add_argument('--allow-standalone',action='store_true')
    args=p.parse_args()
    if not os.getenv('SLURM_JOB_ID') and not args.allow_standalone:
        raise RuntimeError('Use Slurm, or an explicitly authorized dedicated-host queue')
    import numpy as np
    import torch
    from ase.io import read
    from sevenn.calculator import SevenNetCalculator
    torch.set_num_threads(int(os.environ.get('SLURM_CPUS_PER_TASK',os.environ.get('OMP_NUM_THREADS','1'))))
    manifest=json.loads((args.root/'manifest.json').read_text())
    for name,digest in manifest['files'].items():
        if hashlib.sha256((args.root/name).read_bytes()).hexdigest()!=digest:
            raise ValueError('Package SHA mismatch: '+name)
    frames=read(args.root/'probes.extxyz',index=':',format='extxyz')
    results=[]
    for name,path in manifest['models'].items():
        calc=SevenNetCalculator(model=str(args.root/path),device=args.device)
        for i,reference in enumerate(frames):
            atoms=reference.copy();atoms.calc=calc
            results.append(dict(model=name,probe_id=reference.info['probe_id'],atoms=len(atoms),
                energy_eV=float(atoms.get_potential_energy()),forces_eV_A=atoms.get_forces().tolist(),
                stress_eV_A3=atoms.get_stress(voigt=False).tolist()))
    reference_path=args.root/'reference_cpu.json'
    comparisons=[]
    if reference_path.exists():
        reference={(r['model'],r['probe_id']):r for r in json.loads(reference_path.read_text())['results']}
        for row in results:
            truth=reference[(row['model'],row['probe_id'])]
            e=abs(row['energy_eV']-truth['energy_eV'])/row['atoms']
            f=float(abs(np.asarray(row['forces_eV_A'])-truth['forces_eV_A']).max())
            s=float(abs(np.asarray(row['stress_eV_A3'])-truth['stress_eV_A3']).max()*160.21766208)
            comparisons.append(dict(model=row['model'],probe_id=row['probe_id'],
                energy_difference_eV_atom=e,max_force_difference_eV_A=f,max_stress_difference_GPa=s,
                parity_passed=bool(e<=.0001 and f<=.001 and s<=.01)))
    report=dict(device=args.device,hostname=os.uname().nodename if hasattr(os,'uname') else os.getenv('COMPUTERNAME'),
        packages={m:importlib.metadata.version(m) for m in ['torch','e3nn','sevenn','ase','numpy']},
        torch_cuda=torch.version.cuda,results=results,comparisons=comparisons,
        all_comparisons_passed=all(r['parity_passed'] for r in comparisons) if comparisons else None,
        interpretation='Same-model same-geometry portability only; not new DFT accuracy or MD-domain admission',
        production_MD_admitted=False)
    args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.write_text(json.dumps(report,indent=2,allow_nan=False))
    print(json.dumps(dict(device=args.device,probes=len(frames),models=len(manifest['models']),
        all_comparisons_passed=report['all_comparisons_passed']),indent=2))

if __name__=='__main__':main()
