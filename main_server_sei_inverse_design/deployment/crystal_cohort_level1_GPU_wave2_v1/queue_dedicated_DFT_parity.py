"""Actual GPU periodic-DFT parity on privately installed V100/P40 runtimes."""
from pathlib import Path
from datetime import datetime,timezone
import argparse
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

def charge_and_result(folder):
    import numpy as np
    root=ET.parse(folder/'vasprun.xml').getroot();steps=root.findall('calculation')
    nelm=int(root.find("parameters//i[@name='NELM']").text)
    if not steps or any(len(step.findall('scstep'))>=nelm for step in steps):raise ValueError('SCF convergence failed')
    nelect=float(root.find("parameters//i[@name='NELECT']").text)
    array=root.find("atominfo/array[@name='atomtypes']");fields=[x.text.strip() for x in array.findall('field')]
    number,valence=fields.index('atomspertype'),fields.index('valence')
    neutral=sum(float(row.findall('c')[number].text)*float(row.findall('c')[valence].text) for row in array.findall('set/rc'))
    last=steps[-1];vector=lambda key:np.array([[float(v) for v in row.text.split()] for row in last.findall("varray[@name='"+key+"']/v")])
    return dict(energy_eV=float(last.find("energy/i[@name='e_0_energy']").text),
        forces_eV_A=vector('forces'),stress_VASP_kbar=vector('stress'),charge_e=neutral-nelect,NELECT=nelect)


def main():
    import fcntl
    p=argparse.ArgumentParser();p.add_argument('--project',type=Path,required=True)
    p.add_argument('--job',required=True);p.add_argument('--gpu',type=int,required=True)
    p.add_argument('--host-kind',choices=['v100','p40'],required=True)
    p.add_argument('--binary-candidate',choices=['aux_v2']);args=p.parse_args()
    root=args.project;out=root/'queue'/args.job;out.mkdir(exist_ok=False)
    state=dict(pid=os.getpid(),hostname=socket.gethostname(),stage='waiting_for_GPU_lock',
        physical_gpu=args.gpu,created_utc=datetime.now(timezone.utc).isoformat(),CPU_fallback_allowed=False)
    def save(path,obj):
        temporary=path.with_suffix(path.suffix+'.tmp');temporary.write_text(json.dumps(obj,indent=2));temporary.replace(path)
    def update(**fields):state.update(fields);save(out/'status.json',state)
    update();lock=(root/'queue'/f'GPU{args.gpu}.lock').open('a');fcntl.flock(lock,fcntl.LOCK_EX)
    try:
        if args.host_kind=='v100':
            update(stage='GPU_health_gate')
            subprocess.run(['/usr/bin/python3','<V100_SERVER_ROOT>/dft_truthset/v100_health_gate_v1.py','--mode','wait-launch',
                '--gpu',str(args.gpu),'--stable-samples','3','--interval-sec','60','--jsonl',str(out/'health.jsonl')],check=True)
        import numpy as np
        smi='/usr/lib/wsl/lib/nvidia-smi' if args.host_kind=='v100' else 'nvidia-smi'
        observation=subprocess.check_output([smi,'--id='+str(args.gpu),'--query-gpu=index,uuid,name,memory.used,temperature.gpu',
            '--format=csv,noheader,nounits'],text=True)
        (out/'GPU_before.csv').write_text(observation);fields=[s.strip() for s in observation.split(',')]
        if int(fields[3])>256 or int(fields[4])>78:raise RuntimeError('GPU busy or temperature above launch threshold')
        runtime=root/'runtime/periodic_DFT_portable_v1';manifest=json.loads((runtime/'manifest.json').read_text())
        binary=runtime/'bin/vasp_std';expected=manifest['binary_sha256']
        if args.binary_candidate:
            patch=json.loads((runtime/'binary_candidates'/(args.binary_candidate+'.json')).read_text())
            binary=runtime/patch['binary'];expected=patch['binary_sha256']
        if sha(binary)!=expected:raise ValueError('Private runtime binary changed')
        mpi=runtime/'mpi'
        env=os.environ.copy();env.update(CUDA_VISIBLE_DEVICES=fields[1],CUDA_DEVICE_ORDER='PCI_BUS_ID',OPAL_PREFIX=str(mpi),
            LD_LIBRARY_PATH=str(runtime/'lib')+':'+str(mpi/'lib')+':/usr/lib/wsl/lib',
            PATH=str(mpi/'bin')+':'+env['PATH'],OMP_NUM_THREADS='2',MKL_NUM_THREADS='1',
            MKL_THREADING_LAYER='SEQUENTIAL',NVCOMPILER_ACC_TIME='1')
        proof=subprocess.check_output([str(runtime/'bin/openacc_probe')],env=env,text=True,stderr=subprocess.STDOUT)
        (out/'OpenACC_kernel_proof.txt').write_text(proof)
        if 'GPU_KERNEL_EXECUTED' not in proof:raise ValueError('Actual GPU kernel proof missing')
        launcher=[str(mpi/'bin/mpirun'),'-np','1','--mca','plm','rsh','--mca','pml','ob1','--mca','btl','self,vader',
            '--mca','osc','pt2pt','--mca','coll','^hcoll','--bind-to','none']
        work=root/'campaigns/dedicated_GPU_backend_parity_v1'/args.job;work.mkdir(parents=True,exist_ok=False)
        references=json.loads((runtime/'parity_references.json').read_text());rows=[]
        for reference in references:
            name=reference['case'];folder=work/name;folder.mkdir()
            for filename in ['INCAR','KPOINTS','POSCAR','POTCAR']:shutil.copy2(runtime/'parity_inputs'/name/filename,folder/filename)
            update(stage='actual_GPU_DFT_parity',case=name)
            samples=[]
            with (folder/'vasp.stdout').open('w') as stream:
                process=subprocess.Popen(launcher+[str(binary)],cwd=folder,env=env,stdout=stream,stderr=subprocess.STDOUT)
                while process.poll() is None:
                    value=subprocess.run([smi,'--id='+str(args.gpu),'--query-gpu=index,memory.used,utilization.gpu',
                        '--format=csv,noheader,nounits'],capture_output=True,text=True)
                    samples.append(value.stdout);time.sleep(2)
            save(out/(name+'_GPU_use.json'),samples)
            with zipfile.ZipFile(out/(name+'_raw.zip'),'w',zipfile.ZIP_DEFLATED) as archive:
                for filename in ['INCAR','KPOINTS','POSCAR','CONTCAR','OUTCAR','OSZICAR','vasprun.xml','vasp.stdout']:
                    path=folder/filename
                    if path.exists():archive.write(path,filename)
            if process.returncode:raise RuntimeError('GPU DFT exited '+str(process.returncode)+' in '+name)
            result=charge_and_result(folder);n=len(result['forces_eV_A'])
            de=abs(result['energy_eV']-reference['energy_eV'])/n
            df=float(np.max(np.abs(result['forces_eV_A']-reference['forces_eV_A'])))
            ds=float(np.max(np.abs(result['stress_VASP_kbar']-reference['stress_VASP_kbar']))*.1)
            expected_charge=-1 if name=='charged_vacancy_endpoint' else 0
            rows.append(dict(case=name,energy_difference_eV_atom=de,max_force_difference_eV_A=df,
                max_stress_difference_GPa=ds,charge_e=result['charge_e'],NELECT=result['NELECT'],
                accepted=bool(de<=.0001 and df<=.001 and ds<=.01 and result['charge_e']==expected_charge),
                source_CPU_XML_sha256=reference['source_XML_sha256'],GPU_XML_sha256=sha(folder/'vasprun.xml')))
            save(out/'partial_result.json',dict(rows=rows))
        accepted=all(r['accepted'] for r in rows)
        report=dict(rows=rows,accepted=accepted,host=socket.gethostname(),host_kind=args.host_kind,
            GPU=fields,binary=str(binary),binary_sha256=expected,runtime=str(runtime),
            binary_candidate=args.binary_candidate,
            MPI_launcher=launcher,runtime_environment={k:env[k] for k in ['LD_LIBRARY_PATH','OPAL_PREFIX','OMP_NUM_THREADS','MKL_NUM_THREADS','MKL_THREADING_LAYER']},
            scope='Periodic scalar PBE static energy/force/stress incl charged vacancy; HSE/native finite-difference workflow not certified',
            licensed_software_payload_exported_in_scientific_raw=False)
        save(out/'result.json',report)
        if not accepted:raise ValueError('Dedicated GPU numerical parity failed')
        save(root/'runtime/periodic_DFT_approved.json',report)
        update(stage='complete',actual_GPU_parity_accepted=True,finished_utc=datetime.now(timezone.utc).isoformat())
    except Exception as exc:update(stage='failed',error=str(exc));raise


if __name__=='__main__':main()
