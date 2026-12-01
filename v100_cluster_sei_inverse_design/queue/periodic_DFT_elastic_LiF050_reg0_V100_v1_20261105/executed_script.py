"""Actual-GPU multiphase DFT pilot. Every scientific admission has raw evidence."""
from pathlib import Path
from datetime import datetime, timezone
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


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def main():
    p=argparse.ArgumentParser()
    p.add_argument('--project',type=Path,required=True); p.add_argument('--job',required=True)
    p.add_argument('--gpu',type=int,required=True); p.add_argument('--package',required=True)
    args=p.parse_args(); root=args.project
    out=root/'queue'/args.job; out.mkdir(exist_ok=False)
    (out/'executed_script.py').write_bytes(Path(__file__).read_bytes())
    state=dict(pid=os.getpid(),hostname=socket.gethostname(),stage='waiting_for_GPU_lock',
        created_utc=datetime.now(timezone.utc).isoformat(),physical_gpu=args.gpu,
        CPU_scientific_fallback=False,production_MD_admitted=False)
    def save(path,obj):
        tmp=path.with_suffix(path.suffix+'.tmp')
        tmp.write_text(json.dumps(obj,indent=2,allow_nan=False)); tmp.replace(path)
    def update(**fields):
        state.update(fields); save(out/'status.json',state)
    update(); lock=(root/'queue'/f'GPU{args.gpu}.lock').open('a'); fcntl.flock(lock,fcntl.LOCK_EX)
    try:
        update(stage='GPU_health_gate')
        subprocess.run(['/usr/bin/python3','<V100_SERVER_ROOT>/dft_truthset/v100_health_gate_v1.py',
            '--mode','wait-launch','--gpu',str(args.gpu),'--stable-samples','3','--interval-sec','60',
            '--jsonl',str(out/'health.jsonl')],check=True)
        import numpy as np
        sys.path.insert(0,str(root/'scripts'))
        from queue_dedicated_DFT_parity import charge_and_result
        from normalize_VASP_text_inputs import normalize_vasp_text_inputs
        from native_elastic_contract import require_native_certificate,read_native_tensor,assess_tensor,native_workflow_from_incar_text
        from periodic_DFT_contract import compare_static,assess_relaxed
        package=root/'deployment'/args.package
        config=json.loads((package/'manifest.json').read_text()); thresholds=config['thresholds']
        for name,digest in config['files'].items():
            if sha(package/name)!=digest: raise ValueError('Frozen input differs: '+name)
        sys.path.insert(0,str(package)); from sei import vrh
        approved=json.loads((root/'runtime/periodic_DFT_approved.json').read_text())
        binary=Path(approved['binary']); runtime=Path(approved['runtime'])
        if approved.get('accepted') is not True or sha(binary)!=approved['binary_sha256']:
            raise ValueError('Actual GPU backend not approved')
        certificate=require_native_certificate(root/config['native_certificate_file'],approved['binary_sha256'])
        save(out/'native_certificate.json',certificate); save(out/'backend_approval.json',approved)
        paw_root=root/'runtime/private_PAW_supplement_v1'
        paw_manifest=json.loads((paw_root/'manifest.json').read_text()); paw=paw_root/config['private_PAW_source']
        if sha(paw)!=paw_manifest['files'][config['private_PAW_source']]: raise ValueError('Private PAW differs')
        values=[float(v) for v in re.findall(r'ZVAL\s*=\s*([\d.]+)',paw.read_text(errors='replace'))]
        if values!=config['expected_paw_valence']: raise ValueError('PAW valence/order differs')
        initial=(package/'POSCAR').read_text().splitlines()
        counts=[int(n) for n in initial[6].split()]
        if sum(counts)!=config['atoms'] or initial[5].split()!=['Li','S','F']:
            raise ValueError('Wrong periodic geometry/species')
        if sum(a*b for a,b in zip(counts,values))!=config['NELECT'] or config['charge_e']!=0:
            raise ValueError('Neutral electron count differs')
        smi='/usr/lib/wsl/lib/nvidia-smi'
        observation=subprocess.check_output([smi,'--id='+str(args.gpu),
            '--query-gpu=index,uuid,name,memory.used,temperature.gpu','--format=csv,noheader,nounits'],text=True)
        fields=[v.strip() for v in observation.split(',')]
        if int(fields[3])>256 or int(fields[4])>78: raise ValueError('GPU not available')
        (out/'GPU_before.csv').write_text(observation)
        mask={0:{0,1,2,3},1:{4,5,6,7},2:{8,9,10,11}}[args.gpu]
        if not mask.issubset(os.sched_getaffinity(0)): raise ValueError('CPU support allocation differs')
        os.sched_setaffinity(0,mask)
        env=os.environ.copy(); env.update(approved['runtime_environment'])
        env.update(CUDA_VISIBLE_DEVICES=fields[1],CUDA_DEVICE_ORDER='PCI_BUS_ID',
            OPENBLAS_NUM_THREADS='1',NVCOMPILER_ACC_TIME='0',PATH=str(runtime/'mpi/bin')+':'+env['PATH'])
        launcher=approved['MPI_launcher'][:]
        if '--bind-to' not in launcher: launcher+=['--bind-to','none']
        proof=subprocess.check_output([str(runtime/'bin/openacc_probe')],env=env,text=True,stderr=subprocess.STDOUT)
        (out/'GPU_kernel_proof.txt').write_text(proof)
        if 'GPU_KERNEL_EXECUTED' not in proof: raise ValueError('Actual GPU kernel proof missing')
        work=root/'campaigns/periodic_DFT_elastic_v1'/args.job; work.mkdir(parents=True,exist_ok=False)
        update(work=str(work),GPU_UUID=fields[1])
        save(out/'provenance.json',dict(package=config,package_manifest_sha256=sha(package/'manifest.json'),
            PAW_sha256=sha(paw),GPU_UUID=fields[1],CPU_support_affinity=sorted(mask),
            actual_MPI_launcher=launcher,CPU_scientific_fallback=False))
        template=(package/'INCAR').read_text(); rows=[]

        def calculate(name,poscar,setting,changes):
            folder=work/name; folder.mkdir()
            updates=dict(ENCUT=setting['ENCUT_eV'],**changes)
            text='\n'.join(line for line in template.splitlines()
                if line.split('=',1)[0].strip().upper() not in updates)+'\n'
            text+=''.join(str(key)+' = '+str(value)+'\n' for key,value in updates.items())
            (folder/'INCAR').write_text(text)
            (folder/'KPOINTS').write_text('Explicit Gamma convergence mesh\n0\nGamma\n'+' '.join(map(str,setting['kmesh']))+'\n0 0 0\n')
            shutil.copy2(poscar,folder/'POSCAR'); normalize_vasp_text_inputs(folder); shutil.copy2(paw,folder/'POTCAR')
            if int(changes['IBRION'])==6:
                workflow=native_workflow_from_incar_text((folder/'INCAR').read_text())
                require_native_certificate(root/config['native_certificate_file'],approved['binary_sha256'],
                    ibrion=workflow['IBRION'],isif=workflow['ISIF'],nfree=workflow['NFREE'])
            update(stage='actual_GPU_'+name)
            samples=[]
            with (folder/'vasp.stdout').open('w') as stream:
                process=subprocess.Popen(launcher+[str(binary)],cwd=folder,env=env,stdout=stream,stderr=subprocess.STDOUT)
                while process.poll() is None:
                    sample=subprocess.check_output([smi,'--id='+fields[1],
                        '--query-gpu=uuid,memory.used,utilization.gpu,temperature.gpu','--format=csv,noheader,nounits'],text=True)
                    samples.append(dict(utc=datetime.now(timezone.utc).isoformat(),sample=sample)); time.sleep(5)
            save(out/(name+'_GPU_use.json'),samples)
            with zipfile.ZipFile(out/(name+'_raw.zip'),'x',zipfile.ZIP_DEFLATED) as z:
                for filename in ['INCAR','KPOINTS','POSCAR','CONTCAR','OUTCAR','OSZICAR','vasprun.xml','vasp.stdout','input_text_encoding.json']:
                    if (folder/filename).exists(): z.write(folder/filename,filename)
            if process.returncode: raise RuntimeError('DFT exit '+str(process.returncode)+' in '+name)
            gpu_seen=False
            for item in samples:
                values=[v.strip() for v in item['sample'].split(',')]
                if len(values)==4: gpu_seen |= float(values[1])>256 and float(values[2])>0
            if not gpu_seen or 'OpenACC runtime initialized' not in (folder/'vasp.stdout').read_text(errors='replace'):
                raise ValueError('Actual GPU execution not observed')
            raw=charge_and_result(folder)
            if raw['NELECT']!=config['NELECT'] or raw['charge_e']!=0: raise ValueError('Actual DFT charge differs')
            xml=ET.parse(folder/'vasprun.xml').getroot(); steps=xml.findall('calculation')
            gaps=[abs(float(step.find("energy/i[@name='e_0_energy']").text)-float(step.find("energy/i[@name='e_fr_energy']").text))/config['atoms'] for step in steps]
            row=dict(name=name,energy_eV=raw['energy_eV'],forces_eV_A=raw['forces_eV_A'].tolist(),
                stress_VASP_compressive_GPa=(raw['stress_VASP_kbar']*.1).tolist(),NELECT=raw['NELECT'],charge_e=raw['charge_e'],
                setting=setting,actual_GPU_execution_observed=True,ionic_steps=len(steps),
                XML_sha256=sha(folder/'vasprun.xml'),OUTCAR_sha256=sha(folder/'OUTCAR'),
                POSCAR_sha256=sha(folder/'POSCAR'),CONTCAR_sha256=sha(folder/'CONTCAR'),
                maximum_E0_minus_F_abs_eV_atom=max(gaps),training_admitted=False)
            if max(gaps)>.0001: raise ValueError('Energy/force derivative semantics require smearing review')
            save(folder/'completed.json',row); rows.append(row); save(out/'partial_result.json',dict(results=rows))
            return row,folder

        static=[]
        for setting in config['static_settings']:
            row,_=calculate(setting['name'],package/'POSCAR',setting,dict(IBRION=-1,NSW=0))
            static.append(row)
        convergence=[dict(candidate=row['name'],**compare_static(static[0],row,thresholds)) for row in static[1:]]
        save(out/'convergence.json',dict(checks=convergence,accepted=all(r['accepted'] for r in convergence)))
        if not all(r['accepted'] for r in convergence): raise ValueError('Cutoff/k convergence requires refinement; no elastic admission')
        setting=config['static_settings'][0]; poscar=package/'POSCAR'
        for iteration in [1,2]:
            row,folder=calculate('relax'+str(iteration),poscar,setting,config['variable_cell_relaxation'])
            gate=assess_relaxed(row,thresholds); save(out/('relax'+str(iteration)+'_gate.json'),gate)
            if not gate['accepted']: raise ValueError('DFT full-cell relaxation requires continuation; no native elastic launch')
            poscar=folder/'CONTCAR'
        # Recheck derivatives at the final cell; convergence at an initial
        # geometry alone cannot certify its relaxed stress derivatives.
        reference,_=calculate('relaxed_reference',poscar,setting,dict(IBRION=-1,NSW=0))
        final_checks=[]
        for candidate in config['static_settings'][1:]:
            row,_=calculate('relaxed_'+candidate['name'],poscar,candidate,dict(IBRION=-1,NSW=0))
            final_checks.append(dict(candidate=candidate['name'],**compare_static(reference,row,thresholds)))
        save(out/'relaxed_convergence.json',dict(checks=final_checks,accepted=all(r['accepted'] for r in final_checks)))
        if not all(r['accepted'] for r in final_checks): raise ValueError('Relaxed-cell convergence failed; no native elastic launch')
        tensors=[]
        for index,potim in enumerate(config['native_displacement_A']):
            row,folder=calculate('elastic'+str(index),poscar,setting,
                dict(IBRION=6,ISIF=3,NFREE=2,POTIM=potim,NSW=1))
            tensors.append(read_native_tensor(folder/'OUTCAR'))
        comparison=assess_tensor(tensors[0],tensors[1],thresholds['tensor_relative_displacement_difference'],
            asymmetry_limit_GPa=thresholds['tensor_asymmetry_GPa'],denominator='result')
        result=dict(case=config['case'],results=rows,accepted=comparison['accepted'],
            Cij_GPa=tensors[1].tolist(),Voigt_order=['xx','yy','zz','yz','xz','xy'],
            tensor_comparison=comparison,properties=vrh((tensors[1]+tensors[1].T)/2) if comparison['accepted'] else None,
            independent_DFT_relaxed_minimum=True,independent_elastic_tensor=True,
            full_phonon_stability_verified=False,training_admitted=False,production_MD_admitted=False,
            fracture_toughness=None,ionic_conductivity=None,scope=config['limitation'])
        save(out/'result.json',result)
        if not comparison['accepted']: raise ValueError('Native tensor halfstep/positivity/symmetry QA failed')
        update(stage='independent_DFT_elastic_QA_complete',finished_utc=datetime.now(timezone.utc).isoformat())
    except Exception as exc:
        update(stage='failed_requires_review',error=str(exc)); raise


if __name__=='__main__':
    main()
