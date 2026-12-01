"""Fresh GPU CI-NEB from independently audited completed endpoint minima."""
from pathlib import Path
import argparse
import hashlib
import json
import os
import shlex
import shutil
import subprocess
import sys
import tarfile
import tempfile
import zipfile

ROOT=Path('<MAIN_SERVER_ROOT>/sei_inverse_design')
sys.path.insert(0,str(Path(__file__).resolve().parent))
from neb_raw_identity_contract import require_normal_gpu_termination
from run_bulk_pilot import parse_static,save
from validate_interface_snapshot import electron_charge_from_xml


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    p=argparse.ArgumentParser();p.add_argument('--case',choices=['Li3PO4_class0_VLi_minus1'],required=True)
    args=p.parse_args()
    if not os.getenv('SLURM_JOB_ID') or not os.getenv('CUDA_VISIBLE_DEVICES'):raise ValueError('Actual Slurm GPU allocation required')
    import numpy as np
    import ase
    from ase.io import read,write
    from ase.geometry import find_mic
    from ase.calculators.vasp import Vasp
    from ase.mep import NEB
    from ase.optimize import FIRE
    source=(ROOT/'deployment/phosphate_class0_NEB_GPU_v1' if args.case=='Li3PO4_class0_VLi_minus1' else ROOT/'results/charged_endpoint_pair_audit_v1'/args.case)
    package=Path(__file__).resolve().parent
    execution=json.loads((package/'manifest.json').read_bytes())
    for name,digest in execution['files'].items():
        if sha(package/name)!=digest:raise ValueError('Execution package differs')
    if sha(source/'manifest.json')!=execution['endpoint_manifest_sha256']:raise ValueError('Endpoint manifest differs')
    if (source/'manifest.json').exists():
        for name,digest in json.loads((source/'manifest.json').read_text())['files'].items():
            if sha(source/name)!=digest:raise ValueError('Frozen NEB input package differs')
    audit=json.loads((source/'audit.json').read_text());meta=audit['metadata']
    if not audit['ready_for_pilot_NEB']:raise ValueError('Endpoint pair is not admitted')
    approval=json.loads((ROOT/'runtime/VASP_GPU_approved.json').read_text())
    if not approval.get('accepted') or approval['binary_sha256']!=execution['binary_sha256'] or sha(Path(approval['binary']))!=approval['binary_sha256']:raise ValueError('GPU backend changed/unapproved')
    out=ROOT/'campaigns/charged_NEB_phosphate_cold_start_v3'/args.case/('job_'+os.environ['SLURM_JOB_ID']);out.mkdir(parents=True,exist_ok=False)
    (out/'executed_driver.py').write_bytes(Path(__file__).read_bytes())
    state=dict(stage='preflight',case=args.case,job_id=os.environ['SLURM_JOB_ID'],production_transport_admitted=False)
    def update(**fields):state.update(fields);save(out/'status.json',state)
    update()
    scratch=None
    try:
        # Endpoint127atom/606e actualMaxRSS58.6GiB; reserve110GiB with at least80GiB actually available on a128GiB node.
        memory=dict(line.split(':',1) for line in Path('/proc/meminfo').read_text().splitlines())
        available=int(memory['MemAvailable'].split()[0])*1024
        scratch_minimum=4*1024**3
        scratch_free=shutil.disk_usage('/tmp').free
        scratch_fs=subprocess.check_output(['stat','-f','-c','%T','/tmp'],text=True).strip()
        save(out/'capacity_preflight.json',dict(scratch_free_bytes=scratch_free,scratch_filesystem=scratch_fs,available_host_memory_bytes=available,required_available_bytes=80*1024**3,exclusive_node_required=True,minimum_scratch_bytes=scratch_minimum,reference_endpoint_MaxRSS_KiB=61422536))
        if available<80*1024**3:raise ValueError('Host memory preflight fails before any quantum force call')
        endpoints=[]
        for label in ['initial','final']:
            row=audit['endpoints'][label];folder=source/label
            for filename,key in [('vasprun.xml','XML_sha256'),('CONTCAR','CONTCAR_sha256')]:
                if sha(folder/filename)!=row[key]:raise ValueError('Endpoint changed since audit')
            checked=parse_static(folder)
            if checked['max_force_eV_A']>.025 or electron_charge_from_xml((folder/'vasprun.xml').read_bytes())!=meta['charge_e']:
                raise ValueError('Endpoint force/charge failed')
            atoms=read(folder/'vasprun.xml',format='vasp-xml');geometry=read(folder/'CONTCAR',format='vasp')
            _,dist=find_mic(atoms.positions-geometry.positions,atoms.cell,pbc=True)
            if max(dist)>1e-5 or abs(atoms.get_potential_energy()-checked['energy_eV'])>1e-6:raise ValueError('Endpoint native/ASE mismatch')
            endpoints.append(atoms)
        paw=ROOT/'campaigns/bulk_pilot_v1'/meta['phase']/'POTCAR'
        species={'LiF':['Li_sv','F'],'Li3N':['Li_sv','N'],'Li3PO4':['Li_sv','P','O']}[meta['phase']]
        pproot=out/'private_paw/potpaw_PBE';blocks=[]
        with tarfile.open('/public/software/somepackages/VASP/potpaw_PBE.54.tar_0_0.gz','r:gz') as archive:
            for element in species:
                block=archive.extractfile(element+'/POTCAR').read();blocks.append(block)
                target=pproot/element/'POTCAR';target.parent.mkdir(parents=True);target.write_bytes(block)
        if b''.join(blocks)!=paw.read_bytes():raise ValueError('Raw PAW differs from endpoint parent')
        pawhash=sha(paw);os.environ['VASP_PP_PATH']=str(pproot.parent)
        os.environ.update(LD_LIBRARY_PATH=approval['build']['runtime_library_path'],OMP_NUM_THREADS='2',MKL_NUM_THREADS='1',
            MKL_THREADING_LAYER='SEQUENTIAL',NVCOMPILER_ACC_TIME='0',OPAL_PREFIX=approval['build']['MPI_root'],
            PATH=approval['build']['MPI_root']+'/bin:'+os.environ['PATH'])
        if scratch_fs.lower() not in {'xfs','ext2/ext3','btrfs'} or scratch_free<scratch_minimum:raise ValueError('Insufficient local disk scratch for cold-start NEB')
        scratch=Path(tempfile.mkdtemp(prefix='sei_NEB_'+os.environ['SLURM_JOB_ID']+'_',dir='/tmp'))
        command=shlex.join([approval['build']['MPI_root']+'/bin/mpirun',*approval['build']['MPI_launcher_arguments'],approval['binary']])+' > vasp.stdout 2>&1'
        save(out/'provenance.json',dict(endpoint_audit=audit,GPU_backend=approval,PAW_sha256=pawhash,
            scratch=str(scratch),node=os.uname().nodename,ase_version=ase.__version__,intermediate_images=5,
            ENCUT_eV=meta['ENCUT_eV'],kmesh=meta['kmesh'],NELECT=meta['NELECT'],EDIFF_eV=1e-7,
            all_unfixed_ions_relaxed=True,He2017_frozen_other_Li_energy_landscape=False,
            initial_interpolation='IDPP' if args.case=='Li3PO4_class0_VLi_minus1' else 'linear',
            input_manifest_sha256=sha(source/'manifest.json') if (source/'manifest.json').exists() else None,
            ACC_profiling_disabled=True,scientific_endpoint_parameters_reused=True,
            execution_manifest_sha256=sha(package/'manifest.json'),cold_start_every_SCF=True,wavecar_written=False))

        class AuditedVasp(Vasp):
            def __init__(self,index,**kwargs):
                super().__init__(**kwargs);self.audit=out/f'image{index:02d}';self.audit.mkdir();self.calls=0
            def write_input(self,atoms,properties=None,system_changes=None):
                super().write_input(atoms,properties,system_changes)
                if sha(Path(self.directory)/'POTCAR')!=pawhash:raise ValueError('ASE PAW assembly changed')
            def calculate(self,*args,**kwargs):
                self.calls+=1;result=dict(call=self.calls,success=False)
                try:
                    super().calculate(*args,**kwargs)
                    folder=Path(self.directory)
                    require_normal_gpu_termination((folder/'OUTCAR').read_bytes(),(folder/'vasp.stdout').read_bytes())
                    result.update(parse_static(folder),success=True)
                    if electron_charge_from_xml((Path(self.directory)/'vasprun.xml').read_bytes())!=meta['charge_e']:raise ValueError('Image charge changed')
                except Exception as exc:result.update(success=False,error=str(exc));raise
                finally:
                    call=self.audit/f'call_{self.calls:05d}';save(call.with_suffix('.json'),result)
                    with zipfile.ZipFile(call.with_suffix('.zip'),'x',zipfile.ZIP_DEFLATED) as archive:
                        for name in ['INCAR','KPOINTS','POSCAR','CONTCAR','OUTCAR','OSZICAR','vasprun.xml','vasp.stdout']:
                            file=Path(self.directory)/name
                            if file.exists():archive.write(file,name)

        initial,final=endpoints;images=[initial]+[initial.copy() for _ in range(5)]+[final]
        neb=NEB(images,climb=False,method='improvedtangent',parallel=False)
        neb.interpolate(mic=True,method='idpp' if args.case=='Li3PO4_class0_VLi_minus1' else 'linear')
        for index,atoms in enumerate(images[1:-1],1):
            calc=AuditedVasp(index,directory=str(scratch/f'image{index:02d}'),command=command,
                xc='PBE',setups={'Li':'_sv'},encut=meta['ENCUT_eV'],prec='Accurate',kpts=meta['kmesh'],gamma=True,
                ediff=1e-7,ismear=0,sigma=.05,lreal=False,lasph=True,addgrid=True,isym=0,ispin=1,
                nelect=meta['NELECT'],nelm=180,algo='Normal',istart=0,icharg=2,lwave=False,lcharg=False,ibrion=-1,nsw=0)
            Path(calc.directory).mkdir(parents=True);calc.write_input(atoms);atoms.calc=calc
        write(out/'initial_images.traj',images)
        update(stage='NEB_precondition')
        pre=FIRE(neb,trajectory=str(out/'precondition.traj'),logfile=str(out/'precondition.log')).run(fmax=.12,steps=80)
        update(stage='CI_NEB',precondition_converged=bool(pre));neb.climb=True
        ok=FIRE(neb,trajectory=str(out/'climb.traj'),logfile=str(out/'climb.log')).run(fmax=.04,steps=160)
        energies=[float(a.get_potential_energy()) for a in images]
        result=dict(case=args.case,energies_eV=energies,force_converged=bool(ok),
            forward_barrier_eV=max(energies)-energies[0] if ok else None,
            reverse_barrier_eV=max(energies)-energies[-1] if ok else None,
            metadata=meta,production_transport_admitted=False,
            limitation='Single bulk-vacancy pathway; size/charge/network and carrier statistics unresolved')
        save(out/'result.json',result);update(stage='CI_NEB_complete' if ok else 'CI_NEB_needs_continuation')
    except Exception as exc:update(stage='failed',error=str(exc));raise
    finally:
        if scratch is not None:
            shutil.rmtree(scratch)


if __name__=='__main__':main()
