"""Audited charged pairs on certified dedicated GPUs, including V100 health gates."""
from pathlib import Path
from datetime import datetime,timezone
import argparse
import fcntl
import hashlib
import json
import os
import shlex
import shutil
import socket
import subprocess
import sys
import tempfile
import zipfile


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    p=argparse.ArgumentParser();p.add_argument('--project',type=Path,required=True)
    p.add_argument('--job',required=True);p.add_argument('--gpu',type=int,required=True)
    p.add_argument('--package',default='Li3N_charged_NEB_P40_v1')
    p.add_argument('--host-kind',choices=['p40','v100'],default='p40')
    p.add_argument('--resume-job');p.add_argument('--resume-sha256')
    p.add_argument('--climb-fmax',type=float,default=.04)
    p.add_argument('--ediff',type=float,default=1e-7)
    p.add_argument('--seed-trajectory');p.add_argument('--seed-sha256');args=p.parse_args()
    if args.seed_trajectory and args.resume_job:raise ValueError('Choose one explicit path source')
    root=args.project;out=root/'queue'/args.job;out.mkdir(exist_ok=False)
    (out/'executed_script.py').write_bytes(Path(__file__).read_bytes())
    state=dict(pid=os.getpid(),host=socket.gethostname(),stage='waiting_for_GPU_lock',
        physical_gpu=args.gpu,created_utc=datetime.now(timezone.utc).isoformat(),
        CPU_scientific_fallback=False,production_transport_admitted=False)
    def save(path,obj):
        tmp=path.with_suffix(path.suffix+'.tmp');tmp.write_text(json.dumps(obj,indent=2));tmp.replace(path)
    def update(**values):state.update(values);save(out/'status.json',state)
    update();lock=(root/'queue'/f'GPU{args.gpu}.lock').open('a');fcntl.flock(lock,fcntl.LOCK_EX)
    try:
        os.environ['OPENBLAS_NUM_THREADS']='1'
        if args.host_kind=='v100':
            update(stage='GPU_health_gate')
            subprocess.run(['/usr/bin/python3','<V100_SERVER_ROOT>/dft_truthset/v100_health_gate_v1.py','--mode','wait-launch',
                '--gpu',str(args.gpu),'--stable-samples','3','--interval-sec','60','--jsonl',str(out/'health.jsonl')],check=True)
            mask={0:{0,1,2,3},1:{4,5,6,7},2:{8,9,10,11}}[args.gpu]
            if not mask.issubset(os.sched_getaffinity(0)):raise ValueError('V100 CPU support allocation changed')
            os.sched_setaffinity(0,mask)
        import numpy as np
        import ase
        from ase.io import read,write
        from ase.geometry import find_mic
        from ase.calculators.vasp import Vasp
        from ase.mep import NEB
        from ase.optimize import FIRE
        sys.path.insert(0,str(root/'scripts'))
        smi='/usr/lib/wsl/lib/nvidia-smi' if args.host_kind=='v100' else 'nvidia-smi'
        observed=subprocess.check_output([smi,'--id='+str(args.gpu),
            '--query-gpu=index,uuid,name,memory.used,temperature.gpu','--format=csv,noheader,nounits'],text=True)
        fields=[v.strip() for v in observed.split(',')];(out/'GPU_before.csv').write_text(observed)
        if int(fields[3])>256 or int(fields[4])>78:raise ValueError('GPU busy or temperature too high')
        approved=json.loads((root/'runtime/periodic_DFT_approved.json').read_text());binary=Path(approved['binary'])
        if not approved.get('accepted') or sha(binary)!=approved['binary_sha256']:raise ValueError('GPU backend approval differs')
        package=root/'deployment'/args.package;manifest=json.loads((package/'manifest.json').read_text())
        claim=None
        if manifest.get('source_pending_hold_required'):
            claim=json.loads((package/'source_pending_hold_verified.json').read_text())
            if not claim.get('source_pending_held') or claim['manifest_sha256']!=sha(package/'manifest.json'):raise ValueError('Source queue claim differs')
        for name,digest in manifest['files'].items():
            if sha(package/name)!=digest:raise ValueError('Audited NEB input changed')
        sys.path.insert(0,str(package))
        from queue_dedicated_DFT_parity import charge_and_result
        meta=manifest['metadata'];audit=json.loads((package/'audit.json').read_text());endpoints=[]
        if manifest.get('required_GPU_binary_sha256')!=approved['binary_sha256']:raise ValueError('Frozen NEB binary contract differs')
        if args.ediff!=manifest['EDIFF_eV'] or args.climb_fmax!=manifest['climb_force_limit_eV_A']:raise ValueError('Frozen NEB convergence contract differs')
        for label in ['initial','final']:
            folder=package/label;record=audit['endpoints'][label]
            if not record['endpoint_accepted']:raise ValueError('Endpoint not accepted')
            result=charge_and_result(folder)
            if result['charge_e']!=meta['charge_e'] or result['NELECT']!=meta['NELECT'] or np.linalg.norm(result['forces_eV_A'],axis=1).max()>.025:
                raise ValueError('Endpoint electron/force contract differs')
            atoms=read(folder/'vasprun.xml',format='vasp-xml');contcar=read(folder/'CONTCAR',format='vasp')
            _,dist=find_mic(atoms.positions-contcar.positions,atoms.cell,pbc=True)
            if max(dist)>1e-5 or abs(atoms.get_potential_energy()-result['energy_eV'])>1e-6:raise ValueError('Native and ASE endpoint differ')
            endpoints.append(atoms)
        paw_root=root/'runtime/private_PAW_supplement_v1';paw_manifest=json.loads((paw_root/'manifest.json').read_text())
        species=list(dict.fromkeys(endpoints[0].get_chemical_symbols()))
        blocks=[]
        for symbol in species:
            name='potpaw_PBE/'+('Li_sv' if symbol=='Li' else symbol)+'/POTCAR'
            if sha(paw_root/name)!=paw_manifest['files'][name]:raise ValueError('Private PAW differs')
            blocks.append((paw_root/name).read_bytes())
        pawhash=hashlib.sha256(b''.join(blocks)).hexdigest();runtime=Path(approved['runtime'])
        if manifest.get('PAW_sha256') and manifest['PAW_sha256']!=pawhash:raise ValueError('Endpoint/NEB PAW differs')
        os.environ.update(approved['runtime_environment']);os.environ.update(CUDA_VISIBLE_DEVICES=fields[1],CUDA_DEVICE_ORDER='PCI_BUS_ID',
            PATH=str(runtime/'mpi/bin')+':'+os.environ['PATH'],OPENBLAS_NUM_THREADS='1',NVCOMPILER_ACC_TIME='0',VASP_PP_PATH=str(paw_root))
        proof=subprocess.check_output([str(runtime/'bin/openacc_probe')],text=True,stderr=subprocess.STDOUT)
        (out/'GPU_kernel_proof.txt').write_text(proof)
        if 'GPU_KERNEL_EXECUTED' not in proof:raise ValueError('Actual GPU kernel proof missing')
        launcher=approved['MPI_launcher'][:]
        if '--bind-to' not in launcher:launcher+=['--bind-to','none']
        command=shlex.join(launcher+[str(binary)])+' > vasp.stdout 2>&1'
        fstype=subprocess.check_output(['stat','-f','-c','%T','/tmp'],text=True).strip()
        if fstype.lower() in ['nfs','nfs4','cifs','smb2'] or shutil.disk_usage('/tmp').free<12*1024**3:raise ValueError('Insufficient/nonlocal scratch')
        scratch=Path(tempfile.mkdtemp(prefix='sei_Li3N_NEB_',dir='/tmp'))
        work=root/'campaigns/dedicated_charged_NEB_v1'/args.job;work.mkdir(parents=True,exist_ok=False)
        save(out/'provenance.json',dict(manifest=manifest,source_queue_claim=claim,backend_approval=approved,
            GPU_UUID=fields[1],PAW_sha256=pawhash,scratch=str(scratch),ase_version=ase.__version__,
            actual_MPI_launcher=launcher,scratch_filesystem=fstype,scientific_scope=manifest['scientific_scope']))

        class AuditedVasp(Vasp):
            def __init__(self,index,**kwargs):
                super().__init__(**kwargs);self.audit=work/f'image{index:02d}';self.audit.mkdir();self.calls=0
            def write_input(self,atoms,properties=None,system_changes=None):
                super().write_input(atoms,properties,system_changes)
                if sha(Path(self.directory)/'POTCAR')!=pawhash:raise ValueError('ASE PAW assembly changed')
            def calculate(self,*values,**keywords):
                self.calls+=1;report=dict(call=self.calls,success=False)
                try:
                    super().calculate(*values,**keywords);raw=charge_and_result(Path(self.directory))
                    if raw['charge_e']!=meta['charge_e'] or raw['NELECT']!=meta['NELECT']:raise ValueError('NEB image charge changed')
                    report.update(success=True,energy_eV=raw['energy_eV'],charge_e=raw['charge_e'],
                        max_force_eV_A=float(np.linalg.norm(raw['forces_eV_A'],axis=1).max()))
                except Exception as exc:report.update(success=False,error=str(exc));raise
                finally:
                    case=self.audit/f'call_{self.calls:05d}';save(case.with_suffix('.json'),report)
                    with zipfile.ZipFile(case.with_suffix('.zip'),'x',zipfile.ZIP_DEFLATED) as z:
                        for name in ['INCAR','KPOINTS','POSCAR','CONTCAR','OUTCAR','OSZICAR','vasprun.xml','vasp.stdout']:
                            path=Path(self.directory)/name
                            if path.exists():z.write(path,name)

        initial,final=endpoints
        if args.resume_job:
            parent=root/'campaigns/dedicated_charged_NEB_v1'/args.resume_job
            if root.resolve() not in parent.resolve().parents:raise ValueError('Unsafe resume source')
            source_status=json.loads((root/'queue'/args.resume_job/'status.json').read_text())
            if source_status['stage']!='CI_NEB_complete' or not args.resume_sha256 or sha(parent/'climb.traj')!=args.resume_sha256:
                raise ValueError('Resume requires a closed, fingerprinted completed path')
            images=read(parent/'climb.traj',index='-7:')
            if len(images)!=7:raise ValueError('Wrong resumed image count')
            for index,reference in [(0,initial),(6,final)]:
                _,distance=find_mic(images[index].positions-reference.positions,reference.cell,pbc=True)
                if max(distance)>1e-6:raise ValueError('Resumed endpoints changed')
            images[0]=initial;images[-1]=final
            save(out/'continuation.json',dict(source_job=args.resume_job,trajectory_sha256=args.resume_sha256,
                original_path_not_restarted=True,climb_fmax_eV_A=args.climb_fmax,EDIFF_eV=args.ediff))
        elif args.seed_trajectory:
            if Path(args.seed_trajectory).name!=args.seed_trajectory or not args.seed_sha256 or manifest['files'].get(args.seed_trajectory)!=args.seed_sha256 or sha(package/args.seed_trajectory)!=args.seed_sha256:raise ValueError('Frozen actual path seed differs')
            images=read(package/args.seed_trajectory,index='-7:')
            if len(images)!=7:raise ValueError('Seven actual source path images required')
            for atoms in images:
                if atoms.get_chemical_symbols()!=initial.get_chemical_symbols() or not np.allclose(atoms.cell.array,initial.cell.array,atol=1e-7,rtol=0) or atoms.constraints:raise ValueError('Actual seeded path physical model differs')
            for index,reference in [(0,initial),(6,final)]:
                _,distance=find_mic(images[index].positions-reference.positions,reference.cell,pbc=True)
                if max(distance)>.2:raise ValueError('Tight endpoint differs excessively from its actual seeded endpoint')
            images[0]=initial;images[-1]=final
            save(out/'seeded_path.json',dict(source_trajectory_sha256=args.seed_sha256,tight_endpoints_replaced=True,old_image_energies_or_forces_reused=False,EDIFF_eV=args.ediff,climb_fmax_eV_A=args.climb_fmax))
        else:images=[initial]+[initial.copy() for _ in range(5)]+[final]
        neb=NEB(images,climb=bool(args.resume_job or args.seed_trajectory),method='improvedtangent',parallel=False)
        if not args.resume_job and not args.seed_trajectory:neb.interpolate(mic=True)
        for index,atoms in enumerate(images[1:-1],1):
            calc=AuditedVasp(index,directory=str(scratch/f'image{index:02d}'),command=command,
                xc='PBE',setups={'Li':'_sv'},encut=meta['ENCUT_eV'],prec='Accurate',kpts=meta['kmesh'],gamma=True,
                ediff=args.ediff,ismear=0,sigma=.05,lreal=False,lasph=True,addgrid=True,isym=0,ispin=1,
                nelect=meta['NELECT'],nelm=240,algo='Normal',istart=1,lwave=True,lcharg=False,ibrion=-1,nsw=0)
            Path(calc.directory).mkdir(parents=True);calc.write_input(atoms);atoms.calc=calc
        write(work/'initial_images.traj',images);update(stage='NEB_precondition',GPU_UUID=fields[1],work=str(work))
        pre=True if (args.resume_job or args.seed_trajectory) else FIRE(neb,trajectory=str(work/'precondition.traj'),logfile=str(work/'precondition.log')).run(fmax=.12,steps=80)
        update(stage='CI_NEB',precondition_converged=bool(pre));neb.climb=True
        ok=FIRE(neb,trajectory=str(work/'climb.traj'),logfile=str(work/'climb.log')).run(fmax=args.climb_fmax,steps=160)
        energies=[float(a.get_potential_energy()) for a in images]
        save(out/'result.json',dict(case=manifest['case'],energies_eV=energies,force_converged=bool(ok),
            forward_barrier_eV=max(energies)-energies[0] if ok else None,reverse_barrier_eV=max(energies)-energies[-1] if ok else None,
            metadata=meta,source_continuation_job=args.resume_job,seed_trajectory_sha256=args.seed_sha256,climb_fmax_eV_A=args.climb_fmax,EDIFF_eV=args.ediff,
            production_transport_admitted=False,limitation='Size, charge-state, other paths and carrier statistics unresolved'))
        update(stage='CI_NEB_complete' if ok else 'CI_NEB_needs_continuation',finished_utc=datetime.now(timezone.utc).isoformat())
    except Exception as exc:update(stage='failed',error=str(exc));raise


if __name__=='__main__':main()
