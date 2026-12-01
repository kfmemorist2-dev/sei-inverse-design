"""Same-code, same-geometry GPU/CPU parity before admitting GPU DFT labels."""
from pathlib import Path
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import time
import xml.etree.ElementTree as ET
import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parent))
from run_bulk_pilot import parse_static,save
ROOT=Path('<MAIN_SERVER_ROOT>/sei_inverse_design')

def main():
    if not os.getenv('SLURM_JOB_ID') or not os.getenv('CUDA_VISIBLE_DEVICES'):raise RuntimeError('An actual Slurm GPU allocation is required')
    from ase.io import read,write
    build=json.loads((ROOT/'reports/VASP_GPU_build_v1.json').read_text())
    # The OpenACC template links NVIDIA quad-double support. Preserve build
    # metadata and explicitly record the complete runtime used by this test.
    nv=Path(build['compiler_root'])
    build['MPI_root']=str(nv/'comm_libs/12.4/openmpi4/openmpi-4.1.5')
    build['MPI_launcher_arguments']=['-np','1','--mca','plm','rsh','--mca','pml','ob1','--mca','btl','self,vader','--mca','osc','pt2pt','--mca','coll','^hcoll']
    build['runtime_library_path_at_build']=build['runtime_library_path']
    build['runtime_library_path']=str(nv/'compilers/extras/qd/lib')+':'+str(Path(build['CUDA'])/'extras/CUPTI/lib64')+':'+build['runtime_library_path']
    binary=Path(build['binary'])
    if hashlib.sha256(binary.read_bytes()).hexdigest()!=build['binary_sha256']:raise ValueError('GPU binary changed')
    destination=ROOT/'campaigns/GPU_backend_parity_v1'/('job_'+os.environ['SLURM_JOB_ID']);destination.mkdir(parents=True,exist_ok=False)
    env=os.environ.copy();env.update(LD_LIBRARY_PATH=build['runtime_library_path'],OMP_NUM_THREADS='2',
        MKL_NUM_THREADS='1',MKL_THREADING_LAYER='SEQUENTIAL',NVCOMPILER_ACC_TIME='1',
        OPAL_PREFIX=build['MPI_root'],PATH=build['MPI_root']+'/bin:'+os.environ['PATH'])
    runtime=Path(build['binary']).parents[2]
    probe=runtime/'openacc_probe'
    proof=subprocess.check_output([str(probe)],env=env,text=True,stderr=subprocess.STDOUT)
    (destination/'OpenACC_kernel_proof.txt').write_text(proof)
    if 'GPU_KERNEL_EXECUTED' not in proof:raise RuntimeError('OpenACC probe did not execute on the GPU')
    cases=[('paper_ENCUT650_bulk',ROOT/'campaigns/bulk_pilot_v1/Li2S/cut650',ROOT/'campaigns/bulk_pilot_v1/Li2S/POTCAR'),
           ('neutral_displaced_elastic',ROOT/'campaigns/bulk_pilot_v1/Li2S/elastic_halfstep',ROOT/'campaigns/bulk_pilot_v1/Li2S/POTCAR'),
           ('charged_vacancy_endpoint',ROOT/'campaigns/diffusion_pilot_v1/Li2S_VLi_minus1/initial',ROOT/'campaigns/bulk_pilot_v1/Li2S/POTCAR')]
    rows=[]
    for name,source,paw in cases:
        target=destination/name;target.mkdir()
        payload=(source/'vasprun.xml').read_bytes();xml=ET.fromstring(payload);last=xml.findall('calculation')[-1]
        atoms=read(source/'vasprun.xml',format='vasp-xml');write(target/'POSCAR',atoms,format='vasp',direct=True)
        text=(source/'INCAR').read_text()
        for key,value in dict(IBRION=-1,NSW=0,ISIF=2,LWAVE='.FALSE.',LCHARG='.FALSE.',NCORE=1).items():
            pattern=r'^'+key+r'\s*=.*$'
            text=re.sub(pattern,key+' = '+str(value),text,flags=re.M) if re.search(pattern,text,re.M) else text+'\n'+key+' = '+str(value)+'\n'
        for key in ['NELECT','NBANDS']:
            value=xml.find("parameters//i[@name='"+key+"']").text.strip()
            pattern=r'^'+key+r'\s*=.*$'
            text=re.sub(pattern,key+' = '+value,text,flags=re.M) if re.search(pattern,text,re.M) else text+'\n'+key+' = '+value+'\n'
        (target/'INCAR').write_text(text);shutil.copy2(source/'KPOINTS',target/'KPOINTS');shutil.copy2(paw,target/'POTCAR')
        samples=[]
        with (target/'vasp.stdout').open('w') as output:
            command=[build['MPI_root']+'/bin/mpirun',*build['MPI_launcher_arguments'],str(binary)]
            proc=subprocess.Popen(command,cwd=target,env=env,stdout=output,stderr=subprocess.STDOUT)
            while proc.poll() is None:
                observation=subprocess.run(['nvidia-smi','--query-gpu=index,memory.used,utilization.gpu','--format=csv,noheader'],capture_output=True,text=True)
                samples.append(observation.stdout);time.sleep(2)
            if proc.returncode:raise RuntimeError('GPU VASP failed: '+name)
        save(target/'GPU_use_samples.json',samples)
        result=parse_static(target)
        gpu_xml=ET.parse(target/'vasprun.xml').getroot().findall('calculation')[-1]
        forces=lambda element:np.array([[float(x) for x in row.text.split()] for row in element.findall("varray[@name='forces']/v")])
        truth_energy=float(last.find("energy/i[@name='e_0_energy']").text)
        truth_stress=np.array([[float(x)*.1 for x in row.text.split()] for row in last.findall("varray[@name='stress']/v")])
        de=abs(result['energy_eV']-truth_energy)/len(atoms);df=float(np.abs(forces(gpu_xml)-forces(last)).max())
        ds=float(np.abs(np.array(result['stress_GPa'])-truth_stress).max())
        rows.append(dict(case=name,energy_difference_eV_atom=de,max_force_difference_eV_A=df,max_stress_difference_GPa=ds,
            passed=bool(de<=.0001 and df<=.001 and ds<=.01),source_XML_sha256=hashlib.sha256(payload).hexdigest()))
        save(destination/'partial_result.json',dict(rows=rows))
    accepted=all(row['passed'] for row in rows)
    report=dict(rows=rows,accepted=accepted,binary=str(binary),binary_sha256=build['binary_sha256'],
        build=build,source_version='VASP 6.4.2',actual_GPU_required=True,
        scope='PBE periodic energy/force/stress and charged endpoint parity; HSE and full elastic GPU workflow not yet certified')
    save(destination/'result.json',report);save(ROOT/'reports/VASP_GPU_backend_parity.json',report)
    if accepted:save(ROOT/'runtime/VASP_GPU_approved.json',report)
    else:raise ValueError('GPU/CPU numerical parity did not pass')

if __name__=='__main__':main()
