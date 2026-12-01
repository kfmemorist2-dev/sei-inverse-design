"""Slurm postprocessing only: freeze restartable geometries after cancellation."""
from pathlib import Path
import gzip
import hashlib
import json
import os
import shutil
import sys
import zipfile

sys.path.insert(0,str(Path(__file__).resolve().parent))
from validate_interface_snapshot import completed_calculations,electron_charge_from_xml
ROOT=Path('<MAIN_SERVER_ROOT>/sei_inverse_design')

def archive_raw(source,target):
    with zipfile.ZipFile(target,'x',zipfile.ZIP_DEFLATED) as stream:
        for p in sorted(source.iterdir()):
            if p.is_file() and p.name not in ['POTCAR','WAVECAR','CHGCAR','CHG']:
                stream.write(p,p.name)

def main():
    if not os.getenv('SLURM_JOB_ID'):raise RuntimeError('Slurm checkpoint allocation required')
    from ase import Atoms
    from ase.io import read,write
    from ase.io.trajectory import Trajectory
    out=ROOT/'migration_checkpoints'/('job_'+os.environ['SLURM_JOB_ID']+'_r'+os.getenv('SLURM_RESTART_COUNT','0'));out.mkdir(parents=True,exist_ok=False)
    records=[]
    campaign=ROOT/'campaigns/transport_endpoints_v2'
    for case in ['LiF_VLi_minus1','Li3N_VLi_minus1']:
        for endpoint in ['initial','final']:
            folder=campaign/case/endpoint;source=folder/'relax'
            dest=out/(case+'_'+endpoint);dest.mkdir()
            archive_raw(source,dest/'cancelled_partial_raw.zip')
            original=read(folder/'POSCAR',format='vasp')
            payload=(source/'vasprun.xml').read_bytes()
            frames,closed=completed_calculations(payload)
            charge=electron_charge_from_xml(payload)
            if charge!=-1:raise ValueError('Unexpected checkpoint charge')
            if frames:
                last=frames[-1]
                structure=Atoms(symbols=original.get_chemical_symbols(),cell=last['basis'],
                    scaled_positions=last['positions'],pbc=True)
            else:structure=original
            write(dest/'restart_POSCAR',structure,format='vasp',direct=True)
            record=dict(case=case,endpoint=endpoint,charge_e=charge,converged_ionic_frames=len(frames),
                old_XML_document_closed=closed,source_XML_sha256=hashlib.sha256(payload).hexdigest(),
                restart_POSCAR=str((dest/'restart_POSCAR').relative_to(ROOT)),
                restart_POSCAR_sha256=hashlib.sha256((dest/'restart_POSCAR').read_bytes()).hexdigest(),
                vacancy_identity_audit_required=True,unconverged_electronic_iteration_is_not_a_label=True)
            (dest/'checkpoint.json').write_text(json.dumps(record,indent=2));records.append(record)
    registry=ROOT/'campaigns/registry_force_DFT_v1'
    for case in ['LiF_050pct_registry1','LiF_050pct_registry0']:
        dest=out/case;dest.mkdir()
        archive_raw(registry/case/'static',dest/'cancelled_partial_raw.zip')
        shutil.copy2(registry/case/'POSCAR',dest/'restart_POSCAR')
        records.append(dict(case=case,kind='static_registry',restart_POSCAR=str((dest/'restart_POSCAR').relative_to(ROOT)),
            incomplete_SCF_restart_required=True,DFT_label_admitted=False))
    neb=ROOT/'campaigns/diffusion_pilot_v1/Li2S_VLi_minus1'
    attempt=neb/'neb_attempt_194746_r0'
    dest=out/'Li2S_NEB';dest.mkdir()
    old=json.loads((neb/'status.json').read_text())
    chosen=None
    for name in ['climb.traj','precondition.traj']:
        source=attempt/name
        if not source.exists():continue
        shutil.copy2(source,dest/('source_'+name))
        try:
            with Trajectory(str(dest/('source_'+name)), 'r') as trajectory:
                count=(len(trajectory)//7)*7
                if count<7:continue
                images=[trajectory[i] for i in range(count-7,count)]
            if any(len(a)!=23 for a in images):raise ValueError('Wrong NEB image composition')
            write(dest/'restart_images.traj',images,format='traj')
            chosen=dict(source=name,complete_frames_used=count,images=7,
                path=str((dest/'restart_images.traj').relative_to(ROOT)),
                sha256=hashlib.sha256((dest/'restart_images.traj').read_bytes()).hexdigest(),
                charge_e=-1,NELECT=94,precondition_converged=old.get('precondition_converged',False),
                resume_stage='CI_NEB' if old.get('precondition_converged') else 'NEB_precondition',
                migration_barrier_admitted=False)
            break
        except (OSError,ValueError,IndexError) as exc:
            (dest/(name+'.read_error.txt')).write_text(str(exc))
    if chosen is None:raise RuntimeError('No complete NEB image group recovered; preserve source and inspect')
    (dest/'checkpoint.json').write_text(json.dumps(chosen,indent=2));records.append(dict(kind='NEB',**chosen))
    report=dict(job_id=os.environ['SLURM_JOB_ID'],checkpoints=records,
        production_labels_created=0,GPU_backend_parity_required_before_resume=True)
    (out/'manifest.json').write_text(json.dumps(report,indent=2))
    (ROOT/'reports/GPU_migration_checkpoints.json').write_text(json.dumps(report,indent=2))
    print(json.dumps(report,indent=2))

if __name__=='__main__':main()
