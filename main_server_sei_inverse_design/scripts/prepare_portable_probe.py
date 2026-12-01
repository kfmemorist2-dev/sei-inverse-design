from pathlib import Path
import hashlib
import json
import os
import shutil
import subprocess
import sys

ROOT=Path('<MAIN_SERVER_ROOT>/sei_inverse_design')

def main():
    if not os.getenv('SLURM_JOB_ID'):raise RuntimeError('Slurm allocation required')
    import sevenn
    from ase.io import read,write
    d=ROOT/'deployment/portable_probe_v1';(d/'models').mkdir(parents=True,exist_ok=True)
    frames=[]
    for phase in ['LiF','Li2S','AgF','Ag2S']:
        bulk=ROOT/'campaigns/bulk_pilot_v1'/phase
        source=bulk/'relax/CONTCAR' if (bulk/'relax/completed.json').exists() else bulk/'POSCAR'
        atoms=read(source,format='vasp');atoms.info=dict(probe_id=phase+'_geometry_only')
        frames.append(atoms)
    atoms=read(ROOT/'campaigns/interface_pilot_v1/LiF_Li2S_101_101/POSCAR',format='vasp')
    atoms.set_constraint();atoms.info=dict(probe_id='LiF_Li2S_interface_geometry_only');frames.append(atoms)
    write(d/'probes.extxyz',frames,format='extxyz')
    model_paths=dict(foundation=Path(sevenn.__file__).parent/'pretrained_potentials/SevenNet_0__11Jul2024/checkpoint_sevennet_0.pth',
        bulk_finetune=Path(json.loads((ROOT/'reports/SevenNet_bulk_finetune_candidate.json').read_text())['candidate']))
    model_names={}
    for name,path in model_paths.items():
        target=d/'models'/(name+'.pth');shutil.copy2(path,target);model_names[name]='models/'+target.name
    shutil.copy2(ROOT/'scripts/portable_model_probe.py',d/'portable_model_probe.py')
    files={str(p.relative_to(d)):hashlib.sha256(p.read_bytes()).hexdigest() for p in
           [d/'probes.extxyz',d/'portable_model_probe.py']+[d/x for x in model_names.values()]}
    (d/'manifest.json').write_text(json.dumps(dict(models=model_names,files=files,
        scientific_scope='cross-machine model parity; input geometries are not new DFT labels'),indent=2))
    subprocess.run([sys.executable,str(d/'portable_model_probe.py'),'--root',str(d),
        '--device','cpu','--output',str(d/'reference_cpu.json')],check=True)
    manifest=json.loads((d/'manifest.json').read_text())
    manifest['files']['reference_cpu.json']=hashlib.sha256((d/'reference_cpu.json').read_bytes()).hexdigest()
    (d/'manifest.json').write_text(json.dumps(manifest,indent=2))

if __name__=='__main__':main()
