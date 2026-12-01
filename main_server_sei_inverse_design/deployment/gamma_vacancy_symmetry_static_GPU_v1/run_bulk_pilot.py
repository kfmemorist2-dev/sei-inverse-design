"""Compute-node-only VASP runner. Scientific results require explicit gates."""
from pathlib import Path
import hashlib
from functools import lru_cache
import json
import math
import os
import re
import shutil
import subprocess
import sys
import tarfile
import xml.etree.ElementTree as ET

ROOT=Path('<MAIN_SERVER_ROOT>/sei_inverse_design')

def save(p,j): p.write_text(json.dumps(j,indent=2,allow_nan=False),encoding='utf-8')

def parse_static(d):
    tree=ET.parse(d/'vasprun.xml')
    params=tree.getroot().find('parameters')
    nelm=int(params.find(".//i[@name='NELM']").text)
    steps=tree.getroot().findall('calculation')
    if not steps: raise ValueError('No ionic calculations')
    last=steps[-1]
    if any(len(step.findall('scstep'))>=nelm for step in steps):
        raise ValueError('Electronic convergence failed in at least one ionic/displacement step')
    e=float(last.find("energy/i[@name='e_0_energy']").text)
    forces=[[float(x) for x in row.text.split()] for row in last.findall("varray[@name='forces']/v")]
    stress=[[float(x)*.1 for x in row.text.split()] for row in last.findall("varray[@name='stress']/v")]
    fmax=max(sum(x*x for x in v)**.5 for v in forces)
    return dict(energy_eV=e,stress_GPa=stress,max_force_eV_A=fmax,
                ionic_steps=len(steps),electronic_converged=True)

def delta(a,b,n):
    return dict(energy_eV_atom=abs(a['energy_eV']-b['energy_eV'])/n,
        stress_GPa=max(abs(x-y) for r,s in zip(a['stress_GPa'],b['stress_GPa']) for x,y in zip(r,s)))

def converged(d): return d['energy_eV_atom']<=.001 and d['stress_GPa']<=.05

def allocation_rank_count(description):
    """Use the current allocation, not submission-time environment variables."""
    fields={key:int(re.search(r'(?:^|\s)'+re.escape(key)+r'=(\d+)',description).group(1))
            for key in ['NumCPUs','NumTasks','CPUs/Task']}
    ranks=min(fields['NumTasks'],fields['NumCPUs']//max(1,fields['CPUs/Task']))
    if ranks<1:raise ValueError('Invalid CPU allocation for MPI')
    return ranks

@lru_cache(maxsize=1)
def mpi_rank_count():
    job=os.environ.get('SLURM_JOB_ID')
    if not job:raise RuntimeError('Slurm allocation required for MPI')
    report=subprocess.run(['scontrol','show','job',job,'-o'],capture_output=True,text=True,check=True).stdout
    ranks=allocation_rank_count(report)
    # scontrol changes pending resource requests without rewriting all saved
    # submission environment values; keep Intel MPI's Slurm bootstrap aligned.
    os.environ['SLURM_NTASKS']=str(ranks)
    os.environ['SLURM_NPROCS']=str(ranks)
    return str(ranks)

def single_node_mpi_environment():
    if int(os.environ.get('SLURM_JOB_NUM_NODES','1'))!=1:
        raise RuntimeError('Local fork bootstrap requires a single-node Slurm allocation')
    env=os.environ.copy()
    # The batch allocation and CPU cgroup remain Slurm-controlled. Local fork
    # avoids node08's independently verified expired Slurm step credentials.
    env['I_MPI_HYDRA_BOOTSTRAP']='fork'
    return env

def run(d,root_poscar,potcar):
    if (d/'completed.json').exists():
        out=parse_static(d)
        save(d/'completed.json',out)
        return out
    shutil.copy2(root_poscar,d/'POSCAR'); shutil.copy2(potcar,d/'POTCAR')
    from normalize_VASP_text_inputs import normalize_vasp_text_inputs
    normalize_vasp_text_inputs(d)
    gpu_approval=os.environ.get('SEI_VASP_GPU_APPROVAL')
    if gpu_approval:
        if not os.getenv('SLURM_JOB_ID') or not os.getenv('CUDA_VISIBLE_DEVICES'):
            raise RuntimeError('GPU backend requested without an actual Slurm GPU allocation')
        approval=json.loads(Path(gpu_approval).read_text());binary=Path(approval['binary'])
        if approval.get('accepted') is not True or hashlib.sha256(binary.read_bytes()).hexdigest()!=approval['binary_sha256']:
            raise ValueError('GPU backend numerical approval or executable digest invalid')
        text=(d/'INCAR').read_text()
        ionic=re.search(r'^IBRION\s*=\s*(-?\d+)',text,re.M)
        if ionic and int(ionic.group(1)) in [5,6]:
            from native_elastic_contract import require_native_certificate,native_workflow_from_incar_text
            workflow=native_workflow_from_incar_text(text)
            require_native_certificate(os.getenv('SEI_GPU_ELASTIC_WORKFLOW_APPROVED'),approval['binary_sha256'],
                ibrion=workflow['IBRION'],isif=workflow['ISIF'],nfree=workflow['NFREE'])
        mpi=approval['build']['MPI_root'];env=os.environ.copy()
        env.update(OPAL_PREFIX=mpi,PATH=mpi+'/bin:'+env['PATH'],LD_LIBRARY_PATH=approval['build']['runtime_library_path'],
            OMP_NUM_THREADS='2',MKL_NUM_THREADS='1',MKL_THREADING_LAYER='SEQUENTIAL',NVCOMPILER_ACC_TIME='1')
        save(d/'GPU_backend.json',dict(binary_sha256=approval['binary_sha256'],
            Slurm_job_id=os.environ['SLURM_JOB_ID'],CUDA_VISIBLE_DEVICES=os.environ['CUDA_VISIBLE_DEVICES'],
            numerical_approval_file=gpu_approval,CPU_fallback_allowed=False))
        launcher = list(approval['build']['MPI_launcher_arguments'])
        rank_flag = launcher.index('-np')
        if launcher[rank_flag+1] != '1':
            raise ValueError('Unexpected approved single-rank launcher')
        launcher[rank_flag+1] = '2'
        transport = launcher.index('btl')
        if launcher[transport+1] != 'self,vader' or len(launcher) < 2 or launcher[transport-1] != '--mca':
            raise ValueError('Unexpected approved MPI transport')
        launcher[transport+1] = 'self,tcp'
        launcher.extend(['--mca','btl_tcp_if_include','lo'])
        save(d/'MPI_transport.json',dict(launcher=launcher,transport='tcp_loopback',VASP_CPU_fallback=False))
        wrapper = Path(__file__).with_name('bind_vasp_rank_gpu.py')
        with (d/'vasp.stdout').open('w') as stream:
            subprocess.run([mpi+'/bin/mpirun',*launcher,'--bind-to','none',sys.executable,str(wrapper),str(binary)],
                cwd=d,env=env,stdout=stream,stderr=subprocess.STDOUT,check=True)
        result=parse_static(d);save(d/'completed.json',result);return result
    ranks=mpi_rank_count()
    launch_env=single_node_mpi_environment()
    save(d/'mpi_allocation.json',dict(job_id=os.environ['SLURM_JOB_ID'],ranks=int(ranks),
         Slurm_allocated=True,bootstrap=launch_env['I_MPI_HYDRA_BOOTSTRAP']))
    with (d/'vasp.stdout').open('w') as stream:
        subprocess.run(['mpirun','-np',ranks,
            '/public/software/somepackages/VASP/vasp.6.4.2/bin/vasp_std'],
            cwd=d,stdout=stream,stderr=subprocess.STDOUT,check=True,env=launch_env)
    out=parse_static(d)
    save(d/'completed.json',out)
    return out

def main():
    if not os.getenv('SLURM_JOB_ID'): raise RuntimeError('Slurm allocation required')
    campaign=Path(os.environ.get('SEI_BULK_CAMPAIGN',str(ROOT/'campaigns/bulk_pilot_v1')))
    manifest=json.loads((campaign/'manifest.json').read_text())
    entry=manifest[int(os.environ['SLURM_ARRAY_TASK_ID'])]
    phase=entry['phase']; d=campaign/phase
    status=dict(phase=phase,job_id=os.environ['SLURM_JOB_ID'],hostname=os.uname().nodename,
                stage='initializing',production_accepted=False)
    try:
        # Read only the selected PAW members on the allocated node. Never export
        # their licensed contents into the public/local result bundle.
        paw=d/'POTCAR'
        versions=[]
        with tarfile.open('/public/software/somepackages/VASP/potpaw_PBE.54.tar_0_0.gz','r:gz') as archive:
            with paw.open('wb') as target:
                for species in entry['paw_order']:
                    member=archive.extractfile(species+'/POTCAR')
                    if member is None: raise ValueError('Missing PAW '+species)
                    data=member.read(); target.write(data)
                    text=data.decode('utf-8',errors='replace')
                    enmax=float(re.search(r'ENMAX\s*=\s*([\d.]+)',text).group(1))
                    if 650<1.3*enmax: raise ValueError('650 eV below 1.3 ENMAX')
                    versions.append(dict(species=species,sha256=hashlib.sha256(data).hexdigest(),
                        titel=re.search(r'TITEL\s*=\s*(.+)',text).group(1).strip(),ENMAX_eV=enmax))
        save(d/'paw_metadata.json',versions)
        status['stage']='convergence'; save(d/'status.json',status)
        results={name:run(d/name,d/'POSCAR',paw) for name in ['cut650','cut750','kfine750']}
        dc=delta(results['cut650'],results['cut750'],entry['input_atoms'])
        dk=delta(results['cut750'],results['kfine750'],entry['input_atoms'])
        chosen='kfine750'
        if not converged(dc) or not converged(dk):
            results['cut850']=run(d/'cut850',d/'POSCAR',paw)
            results['kfine850']=run(d/'kfine850',d/'POSCAR',paw)
            dc=delta(results['kfine750'],results['cut850'],entry['input_atoms'])
            dk=delta(results['cut850'],results['kfine850'],entry['input_atoms'])
            chosen='kfine850'
        # Tighten k sampling independently when a silver-containing phase needs
        # more points than the insulating Li-salt baseline.
        mesh_source=d/'kfine850/KPOINTS'
        if not converged(dk):
            previous='kfine850'
            mesh=[int(x) for x in mesh_source.read_text().splitlines()[3].split()]
            for level in [1,2,3]:
                mesh=[math.ceil(x*1.3) for x in mesh]
                name=f'krefine{level}_850'
                extra=d/name; extra.mkdir(exist_ok=True)
                shutil.copy2(d/'cut850/INCAR',extra/'INCAR')
                extra.joinpath('KPOINTS').write_text('Adaptive Gamma mesh\n0\nGamma\n'+' '.join(map(str,mesh))+'\n0 0 0\n')
                results[name]=run(extra,d/'POSCAR',paw)
                dk=delta(results[previous],results[name],entry['input_atoms'])
                chosen=name; mesh_source=extra/'KPOINTS'
                if converged(dk): break
                previous=name
            if converged(dk):
                name='samefine750'
                extra=d/name; extra.mkdir(exist_ok=True)
                shutil.copy2(d/'cut750/INCAR',extra/'INCAR')
                shutil.copy2(mesh_source,extra/'KPOINTS')
                results[name]=run(extra,d/'POSCAR',paw)
                dc=delta(results[name],results[chosen],entry['input_atoms'])
        # Keep progressing on hard PAWs without relaxing the acceptance gate.
        # Compare higher cutoffs on the same fine mesh; retain all raw results.
        if not converged(dc) and converged(dk):
            previous=chosen
            for higher in [950,1050,1150,1250]:
                name='fine'+str(higher)
                extra=d/name; extra.mkdir(exist_ok=True)
                extra.joinpath('INCAR').write_text(d.joinpath('cut850/INCAR').read_text().replace('ENCUT = 850','ENCUT = '+str(higher)))
                shutil.copy2(mesh_source,extra/'KPOINTS')
                results[name]=run(extra,d/'POSCAR',paw)
                dc=delta(results[previous],results[name],entry['input_atoms'])
                chosen=name
                if converged(dc): break
                previous=name
        save(d/'convergence.json',dict(stages=results,cutoff_difference=dc,
             kpoint_difference=dk,accepted=converged(dc) and converged(dk),chosen=chosen))
        if not converged(dc) or not converged(dk):
            status.update(stage='needs_more_convergence',convergence_passed=False)
            save(d/'status.json',status); return
        cut=int(re.search(r'(\d+)$',chosen).group(1))
        rd=d/'relax'; rd.mkdir(exist_ok=True)
        rd.joinpath('INCAR').write_text(d.joinpath('INCAR.relax').read_text().replace('ENCUT = 750','ENCUT = '+str(cut)))
        shutil.copy2(d/chosen/'KPOINTS',rd/'KPOINTS')
        status['stage']='relax'; save(d/'status.json',status)
        relaxation=run(rd,d/'POSCAR',paw)
        if relaxation['max_force_eV_A']>.012:
            status.update(stage='relaxation_force_failed',relaxation=relaxation)
            save(d/'status.json',status); return
        pressure=max(abs(x) for row in relaxation['stress_GPa'] for x in row)
        if pressure>.1:
            status.update(stage='relaxation_stress_failed',relaxation=relaxation)
            save(d/'status.json',status); return
        if os.getenv('SEI_STOP_AFTER_RELAX')=='1':
            status.update(stage='relaxation_complete_pending_GPU_elastic_certification',
                convergence_passed=True,relaxation=relaxation,production_accepted=False)
            save(d/'status.json',status);return
        ed=d/'elastic'; ed.mkdir(exist_ok=True)
        ed.joinpath('INCAR').write_text(d.joinpath('INCAR.elastic').read_text().replace('ENCUT = 750','ENCUT = '+str(cut)))
        shutil.copy2(d/chosen/'KPOINTS',ed/'KPOINTS')
        status['stage']='elastic'; save(d/'status.json',status)
        run(ed,rd/'CONTCAR',paw)
        status.update(stage='elastic_complete_requires_tensor_QA',convergence_passed=True,
                      relaxation=relaxation,production_accepted=False)
        save(d/'status.json',status)
    except Exception as exc:
        status.update(stage='failed',error=str(exc)); save(d/'status.json',status)
        raise

if __name__=='__main__': main()
