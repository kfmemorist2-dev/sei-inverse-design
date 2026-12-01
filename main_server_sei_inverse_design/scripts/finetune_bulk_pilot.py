"""Small isolated fine-tune candidate; no MD admission or test-set claims."""
from pathlib import Path
import hashlib
import json
import os
import subprocess

ROOT=Path('<MAIN_SERVER_ROOT>/sei_inverse_design')

def main():
    if not os.getenv('SLURM_JOB_ID'):raise RuntimeError('Slurm allocation required')
    import sevenn,yaml
    package=Path(sevenn.__file__).parent
    base=package/'pretrained_potentials/SevenNet_0__11Jul2024/checkpoint_sevennet_0.pth'
    config=yaml.safe_load((package/'presets/fine_tune.yaml').read_text())
    config['model']['train_shift_scale']=False
    config['model']['train_denominator']=False
    config['train'].update(epoch=50,random_seed=43,per_epoch=25,stress_loss_weight=.1,
        force_loss_weight=1.0,device='cpu')
    config['train']['optim_param']['lr']=.0002
    config['train']['continue']['checkpoint']=str(base)
    trainfiles=[ROOT/'datasets/neutral_bulk_v1'/f'{p}.extxyz' for p in ['LiF','Li2S']]
    if not all(p.exists() for p in trainfiles):raise FileNotFoundError('Missing curated LiF/Li2S data')
    config['data']=dict(batch_size=4,data_divide_ratio=0.0,num_workers=0,
        preprocess_num_cores=int(os.environ['SLURM_CPUS_PER_TASK']),
        data_format_args={'index':':'},load_trainset_path=[str(p) for p in trainfiles])
    d=ROOT/'models/bulk_finetune_pilot'/('job_'+os.environ['SLURM_JOB_ID']);d.mkdir(parents=True,exist_ok=True)
    (d/'input.yaml').write_text(yaml.safe_dump(config,sort_keys=False))
    meta=dict(base_checkpoint=str(base),base_sha256=hashlib.sha256(base.read_bytes()).hexdigest(),
        training_inputs={str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in trainfiles},
        split='LiF_and_Li2S_training_only_no_validation_split',
        heldout_chemistries=['all_Ag_phases','Li2O','Li3N','Li2CO3','Li3PO4'],
        status='pilot_training_not_a_validated_potential',MD_admitted=False)
    (d/'provenance.json').write_text(json.dumps(meta,indent=2))
    with (d/'training.stdout').open('w') as stream:
        subprocess.run(['sevenn','train','input.yaml'],cwd=d,stdout=stream,stderr=subprocess.STDOUT,check=True)
    checkpoints=sorted(d.glob('checkpoint*.pth'),key=lambda p:p.stat().st_mtime)
    if not checkpoints:raise FileNotFoundError('Training produced no checkpoint')
    chosen=checkpoints[-1]
    meta.update(status='candidate_trained_requires_independent_validation',candidate=str(chosen),
        candidate_sha256=hashlib.sha256(chosen.read_bytes()).hexdigest())
    (d/'provenance.json').write_text(json.dumps(meta,indent=2))
    (ROOT/'reports/SevenNet_bulk_finetune_candidate.json').write_text(json.dumps(meta,indent=2))
    print(json.dumps(meta,indent=2))

if __name__=='__main__':main()
