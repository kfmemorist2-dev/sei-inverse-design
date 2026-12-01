"""Resume audited vacancy endpoints; evaluate CI-NEB only inside Slurm."""
from pathlib import Path
import hashlib
import json
import os
import shutil
import subprocess
import sys
import tarfile
import tempfile
import zipfile
import argparse
import shlex

ROOT=Path('<MAIN_SERVER_ROOT>/sei_inverse_design')
sys.path.insert(0,str(Path(__file__).resolve().parent))
from run_bulk_pilot import parse_static,save,mpi_rank_count,single_node_mpi_environment


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def prepare_raw_paw(archive_path,pproot,reference):
    """Preserve archive bytes, including dataset separators, exactly."""
    blocks=[]
    with tarfile.open(archive_path,'r:gz') as archive:
        for species in ['Li_sv','S']:
            member=archive.extractfile(species+'/POTCAR')
            if member is None:raise ValueError('Missing PAW '+species)
            block=member.read();blocks.append(block)
            target=Path(pproot)/species/'POTCAR'
            target.parent.mkdir(parents=True,exist_ok=True)
            target.write_bytes(block)
    if b''.join(blocks)!=Path(reference).read_bytes():
        raise ValueError('Raw PAW blocks differ from validated bulk reference')
    return sha(reference)


def verify_endpoint(name,folder,audit):
    from validate_interface_snapshot import electron_charge_from_xml
    from ase.io import read
    row=audit['endpoints'][name]
    if not row['endpoint_converged'] or not row['vacancy_identity_retained']:
        raise ValueError('Endpoint identity/convergence audit failed')
    if sha(folder/'CONTCAR')!=row['structure_sha256']:
        raise ValueError('Endpoint changed since geometry audit')
    if electron_charge_from_xml((folder/'vasprun.xml').read_bytes())!=-1:
        raise ValueError('Endpoint charge is not -1')
    checked=parse_static(folder)
    if checked['max_force_eV_A']>.025:raise ValueError('Endpoint force not converged')
    atoms=read(folder/'vasprun.xml',format='vasp-xml')
    geometry=read(folder/'CONTCAR',format='vasp')
    import numpy as np
    if not np.allclose(atoms.positions,geometry.positions,atol=1e-6):
        raise ValueError('Endpoint XML/CONTCAR coordinates differ')
    if abs(atoms.get_potential_energy()-checked['energy_eV'])>1e-6:
        raise ValueError('Endpoint ASE/native energy mismatch')
    return atoms


def main():
    if not os.getenv('SLURM_JOB_ID'):raise RuntimeError('Slurm allocation required')
    parser=argparse.ArgumentParser()
    parser.add_argument('--GPU-backend-approved',type=Path)
    parser.add_argument('--checkpoint-dir',type=Path)
    args=parser.parse_args()
    if bool(args.GPU_backend_approved)!=bool(args.checkpoint_dir):
        raise ValueError('GPU resume requires both numerical backend approval and checkpoint')
    import ase
    from ase.calculators.vasp import Vasp
    from ase.mep import NEB
    from ase.optimize import FIRE
    d=ROOT/'campaigns/diffusion_pilot_v1/Li2S_VLi_minus1'
    meta=json.loads((d/'metadata.json').read_text())
    job=os.environ['SLURM_JOB_ID']
    attempt=d/('neb_attempt_'+job+'_r'+os.getenv('SLURM_RESTART_COUNT','0'))
    attempt.mkdir(exist_ok=False)
    status=dict(stage='resume_preflight',job_id=job,attempt=str(attempt),
        method='ASE_CI_NEB',ase_version=ase.__version__,production_accepted=False)
    def update(**fields):
        status.update(fields);save(attempt/'status.json',status);save(d/'status.json',status)
    update()
    try:
        if meta['NELECT']!=94 or meta['charge_e']!=-1:
            raise ValueError('Unexpected vacancy electron contract')
        audit=json.loads((d/'endpoint_audit.json').read_text())
        if not audit['expected_vacancy_sites_distinct']:
            raise ValueError('Endpoints are not distinct vacancy sites')
        initial=verify_endpoint('initial',d/'initial',audit)
        final=verify_endpoint('final',d/'final',audit)
        shutil.copy2(d/'endpoint_audit.json',attempt/'endpoint_audit.json')
        paw=ROOT/'campaigns/bulk_pilot_v1/Li2S/POTCAR'
        pproot=ROOT/'runtime/paw54_raw_v2/potpaw_PBE'
        pawhash=prepare_raw_paw('/public/software/somepackages/VASP/potpaw_PBE.54.tar_0_0.gz',pproot,paw)
        os.environ['VASP_PP_PATH']=str(pproot.parent)
        gpu_report=None
        if args.GPU_backend_approved:
            if not os.getenv('CUDA_VISIBLE_DEVICES'):raise ValueError('GPU allocation is missing')
            gpu_report=json.loads(args.GPU_backend_approved.read_text())
            if gpu_report.get('accepted') is not True or sha(gpu_report['binary'])!=gpu_report['binary_sha256']:
                raise ValueError('GPU backend parity or binary digest invalid')
            os.environ.update(LD_LIBRARY_PATH=gpu_report['build']['runtime_library_path'],
                OMP_NUM_THREADS='2',MKL_NUM_THREADS='1',MKL_THREADING_LAYER='SEQUENTIAL',NVCOMPILER_ACC_TIME='1',
                OPAL_PREFIX=gpu_report['build']['MPI_root'],PATH=gpu_report['build']['MPI_root']+'/bin:'+os.environ['PATH'])
            ranks='1'
        else:
            ranks=mpi_rank_count()
            os.environ['I_MPI_HYDRA_BOOTSTRAP']=single_node_mpi_environment()['I_MPI_HYDRA_BOOTSTRAP']
        fstype=subprocess.run(['stat','-f','-c','%T','/tmp'],capture_output=True,text=True,check=True).stdout.strip()
        if fstype.lower() in ['nfs','nfs4','cifs','smb2'] or shutil.disk_usage('/tmp').free<12*1024**3:
            raise RuntimeError('Need non-NFS node-local /tmp with at least 12 GiB free')
        scratch=Path(tempfile.mkdtemp(prefix='sei_neb_'+job+'_',dir='/tmp'))
        save(attempt/'provenance.json',dict(job_id=job,ranks=int(ranks),
            scratch=str(scratch),scratch_filesystem=fstype,paw_sha256=pawhash,
            node=os.uname().nodename,bootstrap=os.environ.get('I_MPI_HYDRA_BOOTSTRAP'),
            GPU_backend=gpu_report,checkpoint_dir=str(args.checkpoint_dir) if args.checkpoint_dir else None,
            endpoint_reused=True,large_wavefunction_cache='node_local_only',
            dft=dict(encut_eV=750,kpoints=[4,4,4],prec='Accurate',NELECT=94,ediff=1e-7)))
        command=(shlex.join([gpu_report['build']['MPI_root']+'/bin/mpirun',*gpu_report['build']['MPI_launcher_arguments'],gpu_report['binary']])+' > vasp.stdout 2>&1' if gpu_report else
            'mpirun -np '+ranks+' /public/software/somepackages/VASP/vasp.6.4.2/bin/vasp_std > vasp.stdout 2>&1')

        class AuditedVasp(Vasp):
            def __init__(self,index,**kwargs):
                super().__init__(**kwargs)
                self.audit=attempt/f'image{index:02d}';self.audit.mkdir()
                self.call_number=0
            def write_input(self,atoms,properties=None,system_changes=None):
                super().write_input(atoms,properties,system_changes)
                if sha(Path(self.directory)/'POTCAR')!=pawhash:
                    raise ValueError('ASE assembled PAW differs bytewise from reference')
            def calculate(self,*args,**kwargs):
                self.call_number+=1
                outcome=dict(call=self.call_number,paw_sha256=pawhash,success=False)
                try:
                    super().calculate(*args,**kwargs)
                    outcome.update(parse_static(Path(self.directory)),success=True)
                except Exception as exc:
                    outcome['error']=str(exc);raise
                finally:
                    call=self.audit/f'call_{self.call_number:05d}'
                    save(call.with_suffix('.json'),outcome)
                    with zipfile.ZipFile(call.with_suffix('.zip'),'x',zipfile.ZIP_DEFLATED) as archive:
                        for name in ['INCAR','KPOINTS','POSCAR','CONTCAR','OUTCAR','OSZICAR','vasprun.xml','vasp.stdout']:
                            source=Path(self.directory)/name
                            if source.exists():archive.write(source,name)

        restored=None
        if args.checkpoint_dir:
            from ase.io import read
            import numpy as np
            restored=json.loads((args.checkpoint_dir/'checkpoint.json').read_text())
            path=args.checkpoint_dir/'restart_images.traj'
            if sha(path)!=restored['sha256'] or restored['NELECT']!=meta['NELECT']:
                raise ValueError('Checkpoint digest or charge contract changed')
            images=read(path,index=':')
            if len(images)!=meta['intermediate_images']+2:raise ValueError('Wrong checkpoint image count')
            for image in images:
                if image.get_chemical_symbols()!=initial.get_chemical_symbols() or not np.allclose(image.cell,initial.cell):
                    raise ValueError('Checkpoint atom order or cell differs')
            for saved,checked in [(images[0],initial),(images[-1],final)]:
                if not np.allclose(saved.positions,checked.positions,atol=1e-6):raise ValueError('Checkpoint endpoints changed')
            images[0]=initial;images[-1]=final
            for image in images[1:-1]:image.calc=None
        else:images=[initial]+[initial.copy() for _ in range(meta['intermediate_images'])]+[final]
        neb=NEB(images,climb=False,method='improvedtangent',parallel=False)
        if not restored:neb.interpolate(mic=True)
        for i,atoms in enumerate(images[1:-1],1):
            calc=AuditedVasp(i,directory=str(scratch/f'image{i:02d}'),command=command,
                xc='PBE',setups={'Li':'_sv'},encut=750,prec='Accurate',kpts=[4,4,4],gamma=True,
                ediff=1e-7,ismear=0,sigma=.05,lreal=False,lasph=True,addgrid=True,
                isym=0,ispin=1,nelect=meta['NELECT'],nelm=160,algo='Normal',
                istart=1,lwave=True,lcharg=False,ibrion=-1,nsw=0)
            Path(calc.directory).mkdir(parents=True)
            calc.write_input(atoms)
            atoms.calc=calc
        update(stage='NEB_precondition',PAW_byte_check_passed=True,optimized_path_restored=bool(restored))
        pre=bool(restored and restored['precondition_converged'])
        if not pre:
            opt=FIRE(neb,trajectory=str(attempt/'precondition.traj'),logfile=str(attempt/'precondition.log'))
            pre=opt.run(fmax=.12,steps=80)
        update(stage='CI_NEB',precondition_converged=bool(pre))
        neb.climb=True
        opt=FIRE(neb,trajectory=str(attempt/'climb.traj'),logfile=str(attempt/'climb.log'))
        ok=opt.run(fmax=.04,steps=160)
        energies=[float(a.get_potential_energy()) for a in images]
        result=dict(energies_eV=energies,forward_barrier_eV=max(energies)-energies[0],
            reverse_barrier_eV=max(energies)-energies[-1],force_converged=bool(ok),
            metadata=meta,attempt=str(attempt),production_accepted=False,
            status='pilot_path_requires_size_and_charge_validation' if ok else 'unconverged_path_do_not_use_barrier')
        save(attempt/'neb_result.json',result);save(d/'neb_result.json',result)
        update(stage='CI_NEB_complete' if ok else 'CI_NEB_needs_more_optimization',force_converged=bool(ok))
    except Exception as exc:
        save(attempt/'error.json',dict(error=str(exc)))
        update(stage='failed',error=str(exc));raise


if __name__=='__main__':main()
