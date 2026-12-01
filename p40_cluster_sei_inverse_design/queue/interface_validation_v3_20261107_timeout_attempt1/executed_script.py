"""Dedicated GPU tasks with fixed model/data hashes and no CPU fallback."""
from pathlib import Path
from datetime import datetime,timezone
import argparse
import fcntl
import hashlib
import json
import os
import socket
import subprocess
import sys


def digest(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    p=argparse.ArgumentParser();p.add_argument('--project',type=Path,required=True)
    p.add_argument('--job',required=True);p.add_argument('--gpu',type=int,required=True)
    p.add_argument('--host-kind',choices=['v100','p40'],required=True)
    p.add_argument('--task',choices=['interface-validation','force-validation','fourphase-training'],required=True)
    p.add_argument('--model-package',default='portable_probe_v1')
    p.add_argument('--additional-model-package',action='append',default=[])
    p.add_argument('--data-package',default='interface_full_validation_v2')
    args=p.parse_args();root=args.project;out=root/'queue'/args.job;out.mkdir(parents=True,exist_ok=False)
    (out/'executed_script.py').write_bytes(Path(__file__).read_bytes())
    state=dict(pid=os.getpid(),host=socket.gethostname(),stage='waiting_for_GPU_lock',
        created_utc=datetime.now(timezone.utc).isoformat(),task=args.task,physical_gpu=args.gpu,
        CPU_scientific_fallback=False,production_MD_admitted=False)
    def save(path,obj):
        temporary=path.with_suffix(path.suffix+'.tmp');temporary.write_text(json.dumps(obj,indent=2,allow_nan=False));temporary.replace(path)
    def update(**fields):state.update(fields);save(out/'status.json',state)
    update();lock=(root/'queue'/f'GPU{args.gpu}.lock').open('a');fcntl.flock(lock,fcntl.LOCK_EX)
    try:
        if args.host_kind=='v100':
            update(stage='GPU_health_gate')
            subprocess.run(['/usr/bin/python3','<V100_SERVER_ROOT>/dft_truthset/v100_health_gate_v1.py','--mode','wait-launch',
                '--gpu',str(args.gpu),'--stable-samples','3','--interval-sec','60','--jsonl',str(out/'health.jsonl')],check=True)
        smi='/usr/lib/wsl/lib/nvidia-smi' if args.host_kind=='v100' else 'nvidia-smi'
        observation=subprocess.check_output([smi,'--id='+str(args.gpu),
            '--query-gpu=index,uuid,name,memory.used,temperature.gpu','--format=csv,noheader,nounits'],text=True)
        (out/'GPU_before.csv').write_text(observation);fields=[s.strip() for s in observation.split(',')]
        if int(fields[3])>256 or int(fields[4])>78:raise RuntimeError('GPU not free or launch temperature too high')
        os.environ.update(CUDA_VISIBLE_DEVICES=fields[1],CUDA_DEVICE_ORDER='PCI_BUS_ID',OMP_NUM_THREADS='2',MKL_NUM_THREADS='2',OPENBLAS_NUM_THREADS='2')
        import torch
        torch.set_num_threads(2)
        if not torch.cuda.is_available():raise RuntimeError('CUDA is required')
        models=root/'deployment'/args.model_package;mm=json.loads((models/'manifest.json').read_text())
        for name,value in mm['files'].items():
            if digest(models/name)!=value:raise ValueError('Frozen model package changed: '+name)
        if args.task in ['interface-validation','force-validation']:
            import numpy as np
            from ase.io import read
            from sevenn.calculator import SevenNetCalculator
            data=root/'deployment'/args.data_package;manifest=json.loads((data/'manifest.json').read_text())
            if digest(data/manifest['data_file'])!=manifest['data_sha256']:raise ValueError('Interface labels changed')
            frames=read(data/manifest['data_file'],index=':');rows=[]
            model_manifests=[mm];specs={name:models/model for name,model in mm['models'].items()}
            for package_name in args.additional_model_package:
                directory=root/'deployment'/package_name;additional=json.loads((directory/'manifest.json').read_text())
                for name,value in additional['files'].items():
                    if digest(directory/name)!=value:raise ValueError('Additional model package changed')
                for name,model in additional['models'].items():
                    if name in specs:raise ValueError('Duplicate model alias')
                    specs[name]=directory/model
                model_manifests.append(additional)
            for name,model in specs.items():
                calc=SevenNetCalculator(model=str(model),device='cuda:0')
                for i,source in enumerate(frames):
                    update(stage='GPU_interface_force_validation',model=name,frame=i,total_frames=len(frames))
                    force=source.get_forces(apply_constraint=False);stress=source.get_stress(voigt=False)
                    mobile=source.arrays['mobile_mask'];atoms=source.copy();atoms.calc=calc
                    fm=atoms.get_forces(apply_constraint=False);sm=atoms.get_stress(voigt=False)
                    difference=fm-force
                    row=dict(model=name,frame=i,DFT_energy_eV=float(source.get_potential_energy()),
                        predicted_energy_eV=float(atoms.get_potential_energy()),atoms=len(atoms),
                        structure_family=source.info.get('structure_family'),case=source.info.get('case'),
                        model_sha256=digest(model),energy_error_eV_atom=float((atoms.get_potential_energy()-source.get_potential_energy())/len(atoms)),
                        force_component_MAE_eV_A=float(abs(difference).mean()),
                        mobile_force_component_MAE_eV_A=float(abs(difference[mobile]).mean()),
                        fixed_force_component_MAE_eV_A=float(abs(difference[~mobile]).mean()) if np.any(~mobile) else None,
                        maximum_force_component_error_eV_A=float(abs(difference).max()),
                        stress_component_MAE_GPa=float(abs(sm-stress).mean()*160.21766208),
                        DFT_mobile_fmax_eV_A=float(np.linalg.norm(force[mobile],axis=1).max()),
                        forces_model_eV_A=fm.tolist(),stress_model_ASE_eV_A3=sm.tolist())
                    rows.append(row)
                save(out/'result_partial.json',dict(rows=rows))
            save(out/'result.json',dict(rows=rows,data_manifest=manifest,model_manifest=mm,all_model_manifests=model_manifests,
                structure_family_count=len({r['structure_family'] for r in rows}),training_admitted=False,production_MD_admitted=False,
                interpretation='Held-out structural-family force/stress comparison; frame count is not independent test count or MD admission'))
        else:
            import yaml
            import sevenn
            package=Path(sevenn.__file__).parent
            data=root/'deployment/fourphase_bulk_v2';manifest=json.loads((data/'manifest.json').read_text())
            for name,value in manifest['files'].items():
                if digest(data/name)!=value:raise ValueError('Training labels changed: '+name)
            config=yaml.safe_load((package/'presets/fine_tune.yaml').read_text())
            config['model'].update(train_shift_scale=False,train_denominator=False)
            config['train'].update(epoch=100,random_seed=43,per_epoch=25,stress_loss_weight=.1,force_loss_weight=1.0,device='cuda')
            config['train']['optim_param']['lr']=.0002
            config['train']['continue']['checkpoint']=str(models/mm['models']['foundation'])
            config['data']=dict(batch_size=4,data_divide_ratio=0.0,preprocess_num_cores=2,
                data_format_args={'index':':'},load_trainset_path=[str(data/(phase+'.extxyz')) for phase in manifest['train_phases']])
            (out/'input.yaml').write_text(yaml.safe_dump(config,sort_keys=False))
            save(out/'provenance.json',dict(training_manifest=manifest,foundation_sha256=mm['files'][mm['models']['foundation']],
                scientific_scope='four neutral bulk chemical families, all Ag and all interfaces held out',
                validation_split='none; no independent test claim from training loss',production_MD_admitted=False))
            update(stage='GPU_fourphase_training',epochs=100,training_frames=sum(r['frames'] for r in manifest['phases']))
            with (out/'training.stdout').open('w') as log:
                subprocess.run([str(Path(sys.executable).with_name('sevenn')),'train','input.yaml'],cwd=out,stdout=log,stderr=subprocess.STDOUT,check=True)
            checkpoints=sorted(out.glob('checkpoint*.pth'),key=lambda path:path.stat().st_mtime)
            if not checkpoints:raise RuntimeError('No trained candidate checkpoint')
            candidate=checkpoints[-1]
            save(out/'result.json',dict(candidate=str(candidate),candidate_sha256=digest(candidate),
                input_yaml_sha256=digest(out/'input.yaml'),training_manifest=manifest,
                requires_zero_pressure_elastic_and_heldout_validation=True,production_MD_admitted=False))
        update(stage='complete',finished_utc=datetime.now(timezone.utc).isoformat())
    except Exception as exc:update(stage='failed',error=str(exc));raise


if __name__=='__main__':main()
