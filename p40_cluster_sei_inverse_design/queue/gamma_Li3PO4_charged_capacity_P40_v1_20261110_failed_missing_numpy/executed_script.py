"""GPU-only endpoint calculations using a numerically approved private backend."""
from pathlib import Path
from datetime import datetime,timezone
import argparse
import fcntl
import hashlib
import json
import os
import re
import shutil
import socket
import subprocess
import sys
import time
import zipfile
import xml.etree.ElementTree as ET


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    p=argparse.ArgumentParser();p.add_argument('--project',type=Path,required=True)
    p.add_argument('--job',required=True);p.add_argument('--package',required=True)
    p.add_argument('--gpu',type=int,required=True);p.add_argument('--host-kind',choices=['v100','p40'],required=True)
    args=p.parse_args();root=args.project;out=root/'queue'/args.job;out.mkdir(exist_ok=False)
    (out/'executed_script.py').write_bytes(Path(__file__).read_bytes())
    state=dict(pid=os.getpid(),hostname=socket.gethostname(),stage='waiting_for_GPU_lock',
        created_utc=datetime.now(timezone.utc).isoformat(),physical_gpu=args.gpu,
        CPU_scientific_fallback=False,production_transport_admitted=False)
    def save(path,obj):
        tmp=path.with_suffix(path.suffix+'.tmp');tmp.write_text(json.dumps(obj,indent=2,allow_nan=False));tmp.replace(path)
    def update(**fields):state.update(fields);save(out/'status.json',state)
    update();lock=(root/'queue'/f'GPU{args.gpu}.lock').open('a');fcntl.flock(lock,fcntl.LOCK_EX)
    try:
        if args.host_kind=='v100':
            update(stage='GPU_health_gate')
            subprocess.run(['/usr/bin/python3','<V100_SERVER_ROOT>/dft_truthset/v100_health_gate_v1.py','--mode','wait-launch',
                '--gpu',str(args.gpu),'--stable-samples','3','--interval-sec','60','--jsonl',str(out/'health.jsonl')],check=True)
        import numpy as np
        sys.path.insert(0,str(root/'scripts'))
        from queue_dedicated_DFT_parity import charge_and_result
        from normalize_VASP_text_inputs import normalize_vasp_text_inputs
        smi='/usr/lib/wsl/lib/nvidia-smi' if args.host_kind=='v100' else 'nvidia-smi'
        observed=subprocess.check_output([smi,'--id='+str(args.gpu),
            '--query-gpu=index,uuid,name,memory.used,temperature.gpu','--format=csv,noheader,nounits'],text=True)
        (out/'GPU_before.csv').write_text(observed);fields=[s.strip() for s in observed.split(',')]
        if int(fields[3])>256 or int(fields[4])>78:raise ValueError('GPU busy or too hot')
        approved=json.loads((root/'runtime/periodic_DFT_approved.json').read_text());binary=Path(approved['binary'])
        if not approved.get('accepted') or sha(binary)!=approved['binary_sha256']:raise ValueError('Unapproved/changed DFT backend')
        (out/'backend_approval.json').write_text(json.dumps(approved,indent=2))
        runtime=Path(approved['runtime']);private=json.loads((runtime/'manifest.json').read_text())
        package=root/'deployment'/args.package;config=json.loads((package/'manifest.json').read_text())
        if approved['binary_sha256']!=config['required_GPU_binary_sha256']:raise ValueError('Frozen GPU binary differs')
        purpose=config.get('calculation_kind','endpoint_relaxation')
        gate=config.get('required_softmode_precision')
        if gate:
            helper=root/'deployment/alpha_softmode_followup_v1'
            if sha(helper/'manifest.json')!=gate['helper_manifest_sha256']:raise ValueError('Frozen curvature helper differs')
            for name,digest in json.loads((helper/'manifest.json').read_text())['files'].items():
                if sha(helper/name)!=digest:raise ValueError('Frozen curvature analysis code differs')
            sys.path.insert(0,str(helper))
            from audit_softmode_precision_job import audit_job
            audited=audit_job(root,gate['source_job'])
            if audited['package_manifest_sha256']!=gate['source_package_manifest_sha256'] or not audited['precision_curvature_accepted']:
                raise ValueError('Conditional neutral relaxation requires all actual precision curvature gates')
            save(out/'conditional_precision_gate.json',audited)
        native=purpose in ['native_elastic_backend_certification','native_elastic_halfstep_QA']
        if native:
            from native_elastic_contract import read_native_tensor,assess_tensor,require_native_certificate
            if config.get('workflow')!=dict(IBRION=6,ISIF=3,NFREE=2,XC='PBE'):raise ValueError('Unsupported native workflow')
            if purpose=='native_elastic_halfstep_QA':
                require_native_certificate(root/config['native_certificate_file'],approved['binary_sha256'])
        if config.get('source_array_must_be_held_and_pending_before_launch'):
            claim_path=package/'source_pending_hold_verified.json';claim=json.loads(claim_path.read_text())
            if claim.get('package_manifest_sha256')!=sha(package/'manifest.json') or not claim.get('all_source_tasks_pending_and_held'):
                raise ValueError('Missing or mismatched source queue hold/input certificate')
            shutil.copy2(claim_path,out/'source_queue_migration_claim.json')
        for filename,digest in config['files'].items():
            if sha(package/filename)!=digest:raise ValueError('Changed frozen input '+filename)
        if config.get('PAW_source_kind')=='private_supplement_components':
            paw_root=root/'runtime/private_PAW_supplement_v1'
            paw_manifest=json.loads((paw_root/'manifest.json').read_text());blocks=[]
            for component in config['private_PAW_components']:
                path=paw_root/component['file'];digest=sha(path)
                if digest!=component['sha256'] or digest!=paw_manifest['files'][component['file']]:
                    raise ValueError('Private PAW component differs')
                blocks.append(path.read_bytes())
            private_assembly=root/'runtime/private_PAW_assemblies'/args.job
            private_assembly.mkdir(parents=True,exist_ok=False)
            paw=private_assembly/'POTCAR';paw.write_bytes(b''.join(blocks))
        elif config.get('PAW_source_kind')=='private_supplement':
            paw_root=root/'runtime/private_PAW_supplement_v1'
            paw_manifest=json.loads((paw_root/'manifest.json').read_text());paw_map=paw_manifest['files']
        else:paw_root=runtime;paw_map=private['libraries_and_inputs']
        if config.get('PAW_source_kind')!='private_supplement_components':
            paw=paw_root/config['private_PAW_source']
            if sha(paw)!=paw_map[config['private_PAW_source']]:raise ValueError('Private PAW changed')
        if config.get('expected_PAW_sha256') and sha(paw)!=config['expected_PAW_sha256']:
            raise ValueError('PAW bytes differ from the original path calculation')
        if native:
            supplement=json.loads((root/'runtime/private_PAW_supplement_v1/manifest.json').read_text())
            for dataset in config['expected_PAW_metadata']:
                if supplement['species'][dataset['species']]['sha256']!=dataset['sha256']:
                    raise ValueError('Native CPU/GPU PAW metadata differ')
        meta=config['metadata'];symbols=(package/config['records'][0]['folder']/'POSCAR').read_text().splitlines()[5].split()
        actual=[float(v) for v in re.findall(r'ZVAL\s*=\s*([\d.]+)',paw.read_text(errors='replace'))]
        if actual!=[meta['expected_paw_valence'][s] for s in symbols]:raise ValueError('PAW valence/order differs')
        env=os.environ.copy();env.update(approved['runtime_environment'])
        env.update(CUDA_VISIBLE_DEVICES=fields[1],CUDA_DEVICE_ORDER='PCI_BUS_ID',OPENBLAS_NUM_THREADS='1',
            NVCOMPILER_ACC_TIME='1' if config.get('enable_ACC_profiling') else '0',PATH=str(runtime/'mpi/bin')+':'+env['PATH'])
        profiler=config.get('ACC_profiling_support')
        if profiler:
            support=(root/profiler['relative_file']).resolve()
            if (root/'runtime').resolve() not in support.parents or sha(support)!=profiler['sha256']:
                raise ValueError('Separate profiler support fingerprint/path differs')
            if not config.get('enable_ACC_profiling'):raise ValueError('Profiler support requires explicit profiling')
            env['LD_LIBRARY_PATH']=str(support.parent)+':'+env.get('LD_LIBRARY_PATH','')
        launcher=approved['MPI_launcher'][:]
        if '--bind-to' not in launcher:launcher+=['--bind-to','none']
        if args.host_kind=='v100':
            mask={0:{0,1,2,3},1:{4,5,6,7},2:{8,9,10,11}}[args.gpu]
            if not mask.issubset(os.sched_getaffinity(0)):raise ValueError('V100 CPU support allocation changed')
            os.sched_setaffinity(0,mask)
        proof=subprocess.check_output([str(runtime/'bin/openacc_probe')],env=env,text=True,stderr=subprocess.STDOUT)
        (out/'GPU_kernel_proof.txt').write_text(proof)
        if 'GPU_KERNEL_EXECUTED' not in proof:raise ValueError('Actual GPU kernel proof missing')
        work=root/'campaigns/dedicated_charged_endpoints_v1'/args.job;work.mkdir(parents=True,exist_ok=False)
        save(out/'provenance.json',dict(package=config,PAW_sha256=sha(paw),GPU_UUID=fields[1],
            actual_MPI_launcher=launcher,CPU_support_affinity=sorted(os.sched_getaffinity(0)),
            environment={k:env[k] for k in ['CUDA_VISIBLE_DEVICES','OMP_NUM_THREADS','MKL_NUM_THREADS','NVCOMPILER_ACC_TIME','LD_LIBRARY_PATH']},
            separate_ACC_profiling_support=profiler,
            profiling_change_from_parity=('ACC timing profiling enabled for execution evidence' if config.get('enable_ACC_profiling')
                else 'ACC timing profiling disabled; scientific parameters unchanged')))
        rows=[]
        for record in config['records']:
            label=record['endpoint'];folder=work/label;folder.mkdir()
            for name in ['INCAR','POSCAR','KPOINTS']:shutil.copy2(package/record['folder']/name,folder/name)
            normalize_vasp_text_inputs(folder)
            kind=config.get('calculation_kind','endpoint_relaxation')
            text=(folder/'INCAR').read_text()
            if native:
                for key,value in [('IBRION',6),('ISIF',3),('NFREE',2)]:
                    item=re.search(r'^'+key+r'\s*=\s*(\d+)',text,re.M)
                    if not item or int(item.group(1))!=value:raise ValueError('Actual native input workflow differs')
            expected_nelect=record.get('NELECT',meta.get('NELECT'))
            if expected_nelect is None:raise ValueError('Explicit electron count required per record')
            lines=(folder/'POSCAR').read_text().splitlines();counts=[int(v) for v in lines[6].split()]
            if lines[5].split()!=symbols or len(counts)!=len(actual):raise ValueError('PAW species order changed between records')
            if sum(n*z for n,z in zip(counts,actual))-meta['charge_e']!=expected_nelect:raise ValueError('Input electron contract differs')
            shutil.copy2(paw,folder/'POTCAR');update(stage='actual_GPU_'+kind,endpoint=label,GPU_UUID=fields[1])
            samples=[]
            with (folder/'vasp.stdout').open('w') as stream:
                process=subprocess.Popen(launcher+[str(binary)],cwd=folder,env=env,stdout=stream,stderr=subprocess.STDOUT)
                while process.poll() is None:
                    obs=subprocess.run([smi,'--id='+fields[1],'--query-gpu=uuid,memory.used,utilization.gpu,temperature.gpu',
                        '--format=csv,noheader,nounits'],capture_output=True,text=True)
                    samples.append(dict(utc=datetime.now(timezone.utc).isoformat(),sample=obs.stdout));time.sleep(2 if native else 10)
            save(out/(label+'_GPU_use.json'),samples)
            with zipfile.ZipFile(out/(label+'_raw.zip'),'w',zipfile.ZIP_DEFLATED) as archive:
                for filename in ['INCAR','KPOINTS','POSCAR','CONTCAR','OUTCAR','OSZICAR','vasprun.xml','vasp.stdout','input_text_encoding.json']:
                    path=folder/filename
                    if path.exists():archive.write(path,filename)
            if process.returncode:raise RuntimeError('DFT exited '+str(process.returncode))
            result=charge_and_result(folder)
            if result['charge_e']!=meta['charge_e'] or result['NELECT']!=expected_nelect:raise ValueError('Actual electron contract differs')
            parsed=ET.parse(folder/'vasprun.xml').getroot();last=parsed.findall('calculation')[-1]
            free=float(last.find("energy/i[@name='e_fr_energy']").text)
            gap=abs(result['energy_eV']-free)/len(result['forces_eV_A'])
            row=dict(endpoint=label,source_record=record,calculation_kind=kind,energy_eV=result['energy_eV'],NELECT=result['NELECT'],charge_e=result['charge_e'],
                max_force_eV_A=float(np.linalg.norm(result['forces_eV_A'],axis=1).max()),
                XML_sha256=sha(folder/'vasprun.xml'),CONTCAR_sha256=sha(folder/'CONTCAR'),
                vacancy_identity_verified=False,NEB_ready=False,production_transport_admitted=False)
            row.update(forces_eV_A=result['forces_eV_A'].tolist(),
                stress_VASP_compressive_GPa=(result['stress_VASP_kbar']*.1).tolist(),
                free_energy_eV=free,E0_minus_F_abs_eV_atom=gap,
                derivative_energy_semantics_accepted=gap<=.0001,training_admitted=False)
            row['force_converged']=(row['max_force_eV_A']<=config['force_acceptance_eV_A'] if kind=='endpoint_relaxation' else None)
            if native:
                tensor=read_native_tensor(folder/'OUTCAR')
                comparison=assess_tensor(record['reference_Cij_GPa'],tensor,config['native_tensor_relative_limit'],
                    config['native_tensor_maximum_absolute_limit_GPa'],
                    denominator=config.get('native_tensor_difference_denominator','reference' if purpose=='native_elastic_backend_certification' else 'result'))
                gpu_observed=False
                for observation in samples:
                    fields_sample=[s.strip() for s in observation['sample'].split(',')]
                    try:gpu_observed|=float(fields_sample[1])>256 and float(fields_sample[2])>0
                    except (ValueError,IndexError):pass
                gpu_observed&='OpenACC runtime initialized' in (folder/'vasp.stdout').read_text(errors='replace')
                comparison['accepted']=bool(comparison['accepted'] and gpu_observed)
                row.update(Cij_GPa=tensor.tolist(),native_tensor_comparison=comparison,
                    native_quantum_output_dir=str(folder),actual_GPU_execution_observed=bool(gpu_observed),
                    native_OUTCAR_sha256=sha(folder/'OUTCAR'),
                    full_phonon_stability_verified=False,properties=None)
                if comparison['accepted']:
                    sys.path.insert(0,str(package));from sei import vrh
                    row['properties']=vrh((tensor+tensor.T)/2)
            save(folder/'completed.json',row);rows.append(row);save(out/'partial_result.json',dict(results=rows))
        result_report=dict(results=rows,metadata=meta,requires_final_vacancy_identity_audit=kind=='endpoint_relaxation')
        if native:result_report['native_elastic_workflow_accepted']=all(r['native_tensor_comparison']['accepted'] for r in rows)
        save(out/'result.json',result_report)
        if native:
            if not result_report['native_elastic_workflow_accepted']:raise ValueError('Native GPU tensor/GPU-execution comparison failed')
            if purpose=='native_elastic_backend_certification':
                certificate=dict(accepted=True,hostname=socket.gethostname(),binary_sha256=approved['binary_sha256'],
                    workflow=config['workflow'],source_job=args.job,calibration_report_file=str(out/'result.json'),
                    calibration_report_sha256=sha(out/'result.json'),scope=config['scope'])
                save(root/config['native_certificate_file'],certificate)
            update(stage='native_elastic_qualification_complete' if purpose=='native_elastic_backend_certification' else
                'native_elastic_halfstep_QA_complete',finished_utc=datetime.now(timezone.utc).isoformat())
        else:
            update(stage='complete_requires_frozen_path_convergence_analysis' if kind=='static_path_convergence' else
                'complete_requires_identity_and_size_comparison',finished_utc=datetime.now(timezone.utc).isoformat())
    except Exception as exc:update(stage='failed',error=str(exc));raise


if __name__=='__main__':main()
