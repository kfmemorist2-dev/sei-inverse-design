"""GPU-only, model-specific zero-pressure elasticity; not DFT or author code."""
from pathlib import Path
from datetime import datetime, timezone
import argparse
import fcntl
import hashlib
import json
import os
import socket
import subprocess
import sys


def main():
    p=argparse.ArgumentParser()
    p.add_argument('--project',type=Path,required=True)
    p.add_argument('--job',required=True)
    p.add_argument('--host-kind',choices=['v100','p40'],required=True)
    p.add_argument('--gpu',type=int,required=True)
    p.add_argument('--model',required=True)
    p.add_argument('--model-package',default='portable_probe_v1')
    p.add_argument('--geometry-package',default='zero_pressure_elastic_v1')
    p.add_argument('--shard-index',type=int,default=0)
    p.add_argument('--shard-count',type=int,default=1)
    args=p.parse_args();root=args.project
    out=root/'queue'/args.job;out.mkdir(parents=True,exist_ok=False)
    (out/'executed_script.py').write_bytes(Path(__file__).read_bytes())
    state=dict(pid=os.getpid(),hostname=socket.gethostname(),stage='waiting_for_GPU_lock',
        created_utc=datetime.now(timezone.utc).isoformat(),device='cuda:0',physical_gpu=args.gpu,
        DFT_labels_created=0,production_MD_admitted=False,CPU_scientific_fallback=False)
    def save(path,obj):
        temp=path.with_suffix(path.suffix+'.tmp');temp.write_text(json.dumps(obj,indent=2,allow_nan=False));temp.replace(path)
    def update(**fields):state.update(fields);save(out/'status.json',state)
    update()
    lock=(root/'queue'/f'GPU{args.gpu}.lock').open('a');fcntl.flock(lock,fcntl.LOCK_EX)
    try:
        if args.host_kind=='v100':
            update(stage='GPU_health_gate')
            subprocess.run(['/usr/bin/python3','<V100_SERVER_ROOT>/dft_truthset/v100_health_gate_v1.py',
                '--mode','wait-launch','--gpu',str(args.gpu),'--stable-samples','3','--interval-sec','60',
                '--jsonl',str(out/'health.jsonl')],check=True)
        smi='/usr/lib/wsl/lib/nvidia-smi' if args.host_kind=='v100' else 'nvidia-smi'
        observation=subprocess.check_output([smi,'--id='+str(args.gpu),
            '--query-gpu=index,uuid,name,memory.used,temperature.gpu,utilization.gpu','--format=csv,noheader,nounits'],text=True)
        (out/'GPU_before.csv').write_text(observation)
        fields=[x.strip() for x in observation.strip().split(',')]
        if int(fields[3])>256 or int(fields[4])>78:raise RuntimeError('GPU busy or launch temperature too high')
        # nvidia-smi indices and CUDA ordinal enumeration need not match. Bind
        # the exact device inspected above, especially on mixed launchers.
        gpu_uuid=fields[1]
        if not gpu_uuid.startswith('GPU-'):raise ValueError('GPU UUID missing from device observation')
        update(physical_gpu_uuid=gpu_uuid,GPU_binding='observed_NVIDIA_UUID')
        os.environ.update(CUDA_VISIBLE_DEVICES=gpu_uuid,CUDA_DEVICE_ORDER='PCI_BUS_ID',
            OMP_NUM_THREADS='2',MKL_NUM_THREADS='2',OPENBLAS_NUM_THREADS='2')
        import numpy as np
        import torch
        from ase.io import read,write
        from ase.filters import FrechetCellFilter
        from ase.optimize import FIRE, BFGS
        from sevenn.calculator import SevenNetCalculator
        torch.set_num_threads(2)
        if not torch.cuda.is_available():raise RuntimeError('CUDA required; CPU fallback forbidden')
        package=root/'deployment'/args.geometry_package
        config=json.loads((package/'manifest.json').read_text())
        for name,digest in config['files'].items():
            if hashlib.sha256((package/name).read_bytes()).hexdigest()!=digest:raise ValueError('Input package changed: '+name)
        sys.path.insert(0,str(package));from sei import vrh,cauchy_to_second_piola
        if config.get('directional_elasticity'):from sei import directional_young
        models=root/'deployment'/args.model_package
        mm=json.loads((models/'manifest.json').read_text());model_path=mm['models'][args.model]
        if hashlib.sha256((models/model_path).read_bytes()).hexdigest()!=mm['files'][model_path]:raise ValueError('Model checkpoint changed')
        calc=SevenNetCalculator(model=str(models/model_path),device='cuda:0')
        rows=[];order=([0,1,2,1,0,0],[0,1,2,2,2,1])
        if not 0<=args.shard_index<args.shard_count:raise ValueError('Invalid shard range')
        records=[r for i,r in enumerate(config['phases']) if i%args.shard_count==args.shard_index]
        for record in records:
            update(stage='model_zero_pressure_relaxation',phase=record['phase'],model=args.model)
            dest=out/record['phase'];dest.mkdir()
            atoms=read(package/record['file']);atoms.calc=calc
            initial_volume=float(atoms.get_volume())
            optimizer_name=config.get('baseline_optimizer','FIRE')
            if optimizer_name not in ['FIRE','BFGS']:raise ValueError('Unknown baseline optimizer')
            optimizer_class=FIRE if optimizer_name=='FIRE' else BFGS
            filter_factor=float(config.get('baseline_filter_tolerance_factor',1))
            if not 0<filter_factor<=1:raise ValueError('Invalid cell-filter solver tolerance factor')
            baseline_ok=bool(optimizer_class(FrechetCellFilter(atoms),logfile=str(dest/'cell_relax.log'),
                trajectory=str(dest/'cell_relax.traj')).run(fmax=config['fmax_eV_A']*filter_factor,steps=config['cell_steps']))
            sigma=atoms.get_stress(voigt=False)*160.21766208
            force=float(np.linalg.norm(atoms.get_forces(),axis=1).max())
            pressure_ok=bool(np.abs(sigma).max()<=config['baseline_stress_limit_GPa'])
            physical_force_ok=bool(force<=config['fmax_eV_A'])
            row=dict(phase=record['phase'],model=args.model,model_sha256=mm['files'][model_path],
                model_package=args.model_package,
                training_relation=('foundation_pretraining_overlap_unknown' if args.model=='foundation' else
                    'fine_tune_training_family' if record['phase'] in mm.get('train_phases',['LiF','Li2S']) else
                    'held_out_from_this_fine_tune_foundation_overlap_unknown'),
                initial_volume_A3=initial_volume,relaxed_volume_A3=float(atoms.get_volume()),
                baseline_optimizer_converged=baseline_ok,baseline_max_force_eV_A=force,
                baseline_physical_force_converged=physical_force_ok,
                baseline_optimizer=optimizer_name,
                baseline_filter_solver_fmax=config['fmax_eV_A']*filter_factor,
                baseline_relaxed_cell_A=atoms.cell.array.tolist(),
                baseline_Cauchy_stress_GPa=sigma.tolist(),baseline_pressure_converged=pressure_ok,
                structure_source=record,DFT_label=False,author_original_workflow=False,production_MD_admitted=False)
            write(dest/'model_relaxed.extxyz',atoms)
            if not baseline_ok or not pressure_ok or not physical_force_ok:
                row.update(accepted_model_elasticity=False,reason='zero_pressure_or_force_not_converged')
                rows.append(row);save(out/'result_partial.json',dict(results=rows));continue
            reference=atoms.copy();samples=[];tensors={}
            for magnitude in config['engineering_strains']:
                c=np.zeros((6,6))
                for component in range(6):
                    stresses=[]
                    for sign in [-1,1]:
                        update(stage='relaxed_ion_strain_stress',phase=record['phase'],model=args.model,
                            magnitude=magnitude,component=component,sign=sign)
                        strain=np.zeros((3,3))
                        if component<3:strain[component,component]=sign*magnitude
                        else:
                            a,b=[(1,2),(0,2),(0,1)][component-3]
                            strain[a,b]=strain[b,a]=sign*magnitude/2
                        values,vectors=np.linalg.eigh(np.eye(3)+2*strain)
                        deformation=(vectors*np.sqrt(values))@vectors.T
                        perturbed=reference.copy();perturbed.set_cell(reference.cell@deformation.T,scale_atoms=True);perturbed.calc=calc
                        case=dest/f'strain_{magnitude}_{component}_{sign}'
                        ok=bool(BFGS(perturbed,logfile=str(case)+'.log').run(fmax=config['fmax_eV_A'],steps=config['ionic_steps']))
                        stress=perturbed.get_stress(voigt=False)*160.21766208
                        material=cauchy_to_second_piola(stress,deformation)
                        stresses.append(material[order])
                        write(str(case)+'.extxyz',perturbed)
                        samples.append(dict(magnitude=magnitude,component=component,sign=sign,
                            force_converged=ok,max_force_eV_A=float(np.linalg.norm(perturbed.get_forces(),axis=1).max()),
                            Green_Lagrange_strain=strain.tolist(),deformation_gradient=deformation.tolist(),
                            Cauchy_stress_GPa=stress.tolist(),second_Piola_stress_GPa=material.tolist()))
                    c[:,component]=(stresses[1]-stresses[0])/(2*magnitude)
                tensors[str(magnitude)]=c
            # Least-squares slope with intercept is equivalent to these weighted
            # central differences for symmetric strains. Do not average slopes equally.
            total=sum(v*v for v in config['engineering_strains'])
            combined=sum(tensors[str(v)]*v*v/total for v in config['engineering_strains'])
            half=tensors[str(min(config['engineering_strains']))]
            row.update(strain_samples=samples,C_raw_GPa=combined.tolist(),
                C_half_range_raw_GPa=half.tolist(),max_asymmetry_GPa=float(np.abs(combined-combined.T).max()))
            try:
                full_properties=vrh((combined+combined.T)/2);half_properties=vrh((half+half.T)/2)
                sensitivity=max(abs(full_properties[key]/half_properties[key]-1) for key in ['B_GPa','G_GPa'])
                row.update(properties=full_properties,half_range_properties=half_properties,B_G_range_sensitivity=sensitivity,
                    accepted_model_elasticity=bool(all(s['force_converged'] for s in samples)
                        and sensitivity<=config['range_sensitivity_limit']
                        and row['max_asymmetry_GPa']<=config['asymmetry_limit_GPa']))
                if config.get('directional_elasticity'):
                    a,b=reference.cell.array[:2];normal=np.cross(a,b);normal/=np.linalg.norm(normal)
                    row['directional_Young_GPa']=dict(normal=directional_young((combined+combined.T)/2,normal),
                        in_plane_a=directional_young((combined+combined.T)/2,a),
                        in_plane_b=directional_young((combined+combined.T)/2,b))
                    row['normal_direction_Cartesian']=normal.tolist()
                    row['interpretation']='Model-predicted effective laminate tensor; VRH is an orientation average, not its through-thickness modulus'
            except ValueError as exc:row.update(accepted_model_elasticity=False,reason=str(exc))
            rows.append(row);save(out/'result_partial.json',dict(results=rows))
            save(dest/'result.json',row)
        save(out/'result.json',dict(results=rows,configuration=config,model=mm,
            shard_index=args.shard_index,shard_count=args.shard_count,
            interpretation='Model-specific zero-pressure static properties; not DFT, author replication or MD admission'))
        update(stage='complete',finished_utc=datetime.now(timezone.utc).isoformat())
    except Exception as exc:update(stage='failed',error=str(exc));raise


if __name__=='__main__':main()
