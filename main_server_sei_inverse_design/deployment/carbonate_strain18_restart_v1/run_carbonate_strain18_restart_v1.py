"""One fixed-cell, relaxed-ion DFT strain per actual Slurm GPU allocation."""
from pathlib import Path
import argparse
import hashlib
import json
import os
import shutil
import socket
import sys
import tarfile
import numpy as np
from ase.io import read

ROOT=Path('<MAIN_SERVER_ROOT>/sei_inverse_design')


def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def main():
    if not os.getenv('SLURM_JOB_ID') or not os.getenv('CUDA_VISIBLE_DEVICES') or not os.getenv('SEI_VASP_GPU_APPROVAL'):raise RuntimeError('Actual approved Slurm GPU required')
    parser=argparse.ArgumentParser();parser.add_argument('--index',type=int,required=True);parser.add_argument('--case',choices=['gamma_phosphate_finite_strain_GPU_v1','carbonate_finite_strain_GPU_v1'],required=True);args=parser.parse_args()
    package=ROOT/'deployment'/args.case
    config=json.loads((package/'manifest.json').read_text());point=config['points'][args.index]
    if point['index']!=args.index:raise ValueError('Wrong immutable point index')
    for name,digest in config['files'].items():
        if sha(package/name)!=digest:raise ValueError('Frozen input/helper differs: '+name)
    approval=json.loads(Path(os.environ['SEI_VASP_GPU_APPROVAL']).read_text())
    if not approval['accepted'] or approval['binary_sha256']!=config['required_binary_sha256'] or sha(approval['binary'])!=config['required_binary_sha256']:raise ValueError('Actual GPU binary differs')
    parent=read(package/'parent_POSCAR',format='vasp');initial=read(package/point['POSCAR_file'],format='vasp')
    f=np.asarray(point['deformation_gradient'])
    if not np.allclose(initial.cell.array,parent.cell.array@f.T,atol=1e-8,rtol=0) or initial.get_chemical_symbols()!=parent.get_chemical_symbols():raise ValueError('Frozen affine deformation differs')
    if not np.allclose(initial.get_scaled_positions(wrap=False),parent.get_scaled_positions(wrap=False),atol=1e-8,rtol=0):raise ValueError('Initial fractional geometry differs')
    restart_package=ROOT/'deployment/carbonate_strain18_restart_v1'
    restart_contract=json.loads((restart_package/'manifest.json').read_text())
    if sha(package/'manifest.json')!=restart_contract['original_scientific_package_sha256']:raise ValueError('Original strain contract changed')
    if args.index!=18 or args.case!='carbonate_finite_strain_GPU_v1':raise ValueError('Only frozen point18 continuation allowed')
    for name,digest in restart_contract['files'].items():
        if sha(restart_package/name)!=digest:raise ValueError('Frozen restart package changed')
    source=ROOT/'campaigns/carbonate_finite_strain_GPU_v1/point_18/job_195030'
    source_state=json.loads((source/'status.json').read_text())
    if source_state['stage']!='failed_requires_review' or (source/'point_result.json').exists():raise ValueError('Source no longer terminal failed')
    if sha(source/'relax/CONTCAR')!=restart_contract['source_CONTCAR_sha256']:raise ValueError('Remote failed source changed')
    restart=read(restart_package/'restart_POSCAR',format='vasp')
    if restart.get_chemical_symbols()!=initial.get_chemical_symbols() or not np.allclose(restart.cell.array,initial.cell.array,atol=1e-7,rtol=0):raise ValueError('Restart changed the imposed strain')
    available_kib=int(next(line.split()[1] for line in Path('/proc/meminfo').read_text().splitlines() if line.startswith('MemAvailable:')))
    if available_kib<80*1024**2:raise RuntimeError('Actual available host RAM below80GiB; refuse launch')
    work=ROOT/'campaigns'/config['case']/f'point_{args.index:02d}'/('job_'+os.environ['SLURM_JOB_ID'])
    work.mkdir(parents=True,exist_ok=False)
    state=dict(stage='preflight',point=args.index,hostname=socket.gethostname(),Slurm_job=os.environ['SLURM_JOB_ID'],CPU_fallback_allowed=False)
    def save(path,value):
        temporary=path.with_suffix(path.suffix+'.tmp');temporary.write_text(json.dumps(value,indent=2,allow_nan=False));temporary.replace(path)
    save(work/'status.json',state);(work/'executed_driver.py').write_bytes(Path(__file__).read_bytes())
    try:
        paw=ROOT/config['private_PAW_source']
        with tarfile.open('/public/software/somepackages/VASP/potpaw_PBE.54.tar_0_0.gz','r:gz') as archive:
            pieces=[archive.extractfile(row['species']+'/POTCAR').read() for row in config['expected_PAW_metadata']]
        if [hashlib.sha256(v).hexdigest() for v in pieces]!=[r['sha256'] for r in config['expected_PAW_metadata']] or b''.join(pieces)!=paw.read_bytes():raise ValueError('Actual private PAW bytes differ')
        save(work/'provenance.json',dict(package_manifest_sha256=sha(package/'manifest.json'),point=point,
            binary_sha256=config['required_binary_sha256'],PAW_sha256=sha(paw),hostname=socket.gethostname(),restart_contract_sha256=sha(restart_package/'manifest.json'),source_failed_job=195030,source_restart_CONTCAR_sha256=restart_contract['source_CONTCAR_sha256']))
        sys.path.insert(0,str(package));sys.path.insert(1,str(ROOT/'scripts'))
        from run_bulk_pilot import run
        from queue_dedicated_DFT_parity import charge_and_result
        folder=work/'relax';folder.mkdir();shutil.copy2(package/'INCAR',folder/'INCAR');shutil.copy2(package/'KPOINTS',folder/'KPOINTS')
        state['stage']='actual_GPU_fixed_cell_ionic_relaxation';save(work/'status.json',state)
        run(folder,restart_package/'restart_POSCAR',paw)
        quantum=charge_and_result(folder);atoms=read(folder/'vasprun.xml',format='vasp-xml')
        if quantum['charge_e']!=0 or quantum['NELECT']!=config['NELECT'] or len(atoms)!=config['atoms']:raise ValueError('Actual charge/composition differs')
        if not np.allclose(atoms.cell.array,initial.cell.array,atol=1e-7,rtol=0):raise ValueError('Prescribed strain cell changed')
        if b'OpenACC runtime initialized' not in (folder/'vasp.stdout').read_bytes():raise ValueError('Actual GPU runtime evidence missing')
        force=float(np.linalg.norm(quantum['forces_eV_A'],axis=1).max());stress=-quantum['stress_VASP_kbar']*.1
        if not np.isfinite(stress).all() or not np.isfinite(force):raise ValueError('Nonfinite derivatives')
        accepted=force<=config['force_limit_eV_A']
        save(work/'point_result.json',dict(index=args.index,deformation_gradient=point['deformation_gradient'],energy_eV=quantum['energy_eV'],
            Cauchy_tensile_GPa=stress.tolist(),max_force_eV_A=force,point_force_accepted=accepted,
            charge_e=quantum['charge_e'],NELECT=quantum['NELECT'],XML_sha256=sha(folder/'vasprun.xml'),
            CONTCAR_sha256=sha(folder/'CONTCAR'),package_manifest_sha256=sha(package/'manifest.json'),
            strained_cell_zero_stress_gate_applied=False,all_SCF_steps_passed=True,production_MD_admitted=False))
        state['stage']='strain_point_complete' if accepted else 'strain_point_force_failed';save(work/'status.json',state)
        if not accepted:raise ValueError('Actual strained-point force exceeds fixed limit')
    except Exception as exc:
        state.update(stage='failed_requires_review',error=str(exc));save(work/'status.json',state);raise


if __name__=='__main__':main()
