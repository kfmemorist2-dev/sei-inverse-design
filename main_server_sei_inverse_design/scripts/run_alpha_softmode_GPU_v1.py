"""One immutable fixed-cell soft-mode static per actual GPU allocation."""
from pathlib import Path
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
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def main():
    if not all(os.getenv(k) for k in ['SLURM_JOB_ID','CUDA_VISIBLE_DEVICES','SEI_VASP_GPU_APPROVAL']):raise RuntimeError('Actual approved GPU allocation required')
    package=ROOT/'deployment/alpha_Li3N_softmode_GPU_v1';config=json.loads((package/'manifest.json').read_text())
    i=int(os.environ['SLURM_ARRAY_TASK_ID']);point=config['points'][i]
    for name,digest in config['files'].items():
        if sha(package/name)!=digest:raise ValueError('Frozen package differs '+name)
    approval=json.loads(Path(os.environ['SEI_VASP_GPU_APPROVAL']).read_text())
    if not approval['accepted'] or approval['binary_sha256']!=config['required_binary_sha256'] or sha(Path(approval['binary']))!=config['required_binary_sha256']:raise ValueError('Backend differs')
    paw=ROOT/config['private_PAW_source']
    with tarfile.open('/public/software/somepackages/VASP/potpaw_PBE.54.tar_0_0.gz','r:gz') as z:
        pieces=[z.extractfile(r['species']+'/POTCAR').read() for r in config['expected_PAW_metadata']]
    if [hashlib.sha256(p).hexdigest() for p in pieces]!=[r['sha256'] for r in config['expected_PAW_metadata']] or b''.join(pieces)!=paw.read_bytes():raise ValueError('Actual PAW differs')
    parent=read(package/'parent_POSCAR',format='vasp');initial=read(package/point['POSCAR_file'],format='vasp')
    expected=parent.positions+point['max_atom_displacement_signed_A']*np.asarray(config['direction_max_atom_normalized'])
    if not np.allclose(initial.positions,expected,atol=1e-8,rtol=0) or not np.allclose(initial.cell.array,parent.cell.array,atol=1e-8,rtol=0):raise ValueError('Displacement differs')
    work=ROOT/'campaigns'/config['case']/f'point_{i:02d}'/('job_'+os.environ['SLURM_JOB_ID']);work.mkdir(parents=True,exist_ok=False)
    state=dict(stage='preflight',point=i,hostname=socket.gethostname(),Slurm_job=os.environ['SLURM_JOB_ID'],CPU_fallback_allowed=False)
    def save(p,j):p.write_text(json.dumps(j,indent=2,allow_nan=False))
    save(work/'status.json',state);(work/'executed_driver.py').write_bytes(Path(__file__).read_bytes())
    try:
        save(work/'provenance.json',dict(package_manifest_sha256=sha(package/'manifest.json'),PAW_sha256=sha(paw),binary_sha256=approval['binary_sha256']))
        sys.path.insert(0,str(package));sys.path.insert(1,str(ROOT/'scripts'))
        from run_bulk_pilot import run
        from queue_dedicated_DFT_parity import charge_and_result
        leaf=work/'static';leaf.mkdir()
        for name in ['INCAR','KPOINTS']:shutil.copy2(package/name,leaf/name)
        state['stage']='actual_GPU_softmode_static';save(work/'status.json',state)
        run(leaf,package/point['POSCAR_file'],paw);result=charge_and_result(leaf)
        if result['charge_e']!=0 or result['NELECT']!=14 or len(result['forces_eV_A'])!=4:raise ValueError('Quantum state differs')
        if b'OpenACC runtime initialized' not in (leaf/'vasp.stdout').read_bytes():raise ValueError('Missing actual GPU runtime')
        if not np.isfinite(result['energy_eV']) or not np.isfinite(result['forces_eV_A']).all():raise ValueError('Nonfinite result')
        save(work/'point_result.json',dict(index=i,amplitude_A=point['max_atom_displacement_signed_A'],energy_eV=result['energy_eV'],
            forces_eV_A=result['forces_eV_A'].tolist(),XML_sha256=sha(leaf/'vasprun.xml'),
            projected_force_eV_A=float(np.sum(result['forces_eV_A']*np.asarray(config['direction_max_atom_normalized']))),
            package_manifest_sha256=sha(package/'manifest.json'),relaxed_phase_admitted=False))
        state['stage']='softmode_static_complete';save(work/'status.json',state)
    except Exception as exc:
        state.update(stage='failed_requires_review',error=str(exc));save(work/'status.json',state);raise

if __name__=='__main__':main()
