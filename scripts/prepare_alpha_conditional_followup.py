"""Freeze analysis and one conditional symmetry-breaking neutral ionic GPU relaxation."""
from pathlib import Path
import hashlib
import json
import shutil
import subprocess
from pymatgen.io.vasp import Incar
ROOT=Path(__file__).resolve().parents[1]
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def main():
    helper=ROOT/'deployment/alpha_softmode_followup_v1';helper.mkdir(exist_ok=False)
    for name in ['softmode_curvature_contract.py','audit_softmode_precision_job.py']:shutil.copy2(ROOT/'scripts'/name,helper/name)
    for p in helper.iterdir():p.write_bytes(p.read_bytes().replace(b'\r\n',b'\n'))
    (helper/'manifest.json').write_text(json.dumps(dict(files={p.name:sha(p) for p in helper.iterdir()},scope='Frozen metadata analysis only; no quantum calculation or stable-phase certificate'),indent=2))
    source=ROOT/'deployment/alpha_Li3N_softmode_precision_v1';source_config=json.loads((source/'manifest.json').read_text())
    package=ROOT/'deployment/alpha_Li3N_buckling_ionic_relax_v1';package.mkdir(exist_ok=False);leaf=package/'ionic_relaxation';leaf.mkdir()
    for name in ['POSCAR','KPOINTS']:shutil.copy2(source/'joint_plus'/name,leaf/name)
    incar=Incar.from_file(source/'joint_plus/INCAR');incar.update(IBRION=2,ISIF=2,NSW=240,EDIFFG=-.0001,POTIM=.15);incar.write_file(leaf/'INCAR')
    for p in leaf.iterdir():p.write_bytes(p.read_bytes().replace(b'\r\n',b'\n'))
    config=dict(metadata=dict(case=package.name,phase='alpha_Li3N_buckling_candidate',atoms=4,charge_e=0,NELECT=14,
        expected_paw_valence={'Li':3,'N':5},source_displacement_A=.03,source_parent_scope='original strict alpha neutral cell, joint1150/k17x17x15',
        limitation='Fixed-cell, all-ion ISYM0 symmetry-breaking relaxation only. A new phase requires subsequent cell/stress, phonon and finite-temperature checks; no old transport label transferred.'),
        records=[dict(endpoint='ionic_relaxation',folder='ionic_relaxation',NELECT=14,ENCUT_eV=1150,kmesh=[17,17,15])],
        calculation_kind='neutral_ionic_relaxation',force_acceptance_eV_A=.0001,
        PAW_source_kind=source_config['PAW_source_kind'],private_PAW_source=source_config['private_PAW_source'],expected_PAW_sha256=source_config['expected_PAW_sha256'],
        required_softmode_precision=dict(source_job='alpha_Li3N_softmode_precision_V100_v1_20261106',source_package_manifest_sha256=sha(source/'manifest.json'),helper_manifest_sha256=sha(helper/'manifest.json')),
        production_transport_admitted=False,files={str(p.relative_to(package)).replace('\\','/'):sha(p) for p in package.rglob('*') if p.is_file()})
    (package/'manifest.json').write_text(json.dumps(config,indent=2))
    host='compute@<GPU_NODE_V100>';remote='<V100_ROOT>/sei_inverse_design';options=['-i',str(Path.home()/'.ssh/id_ed25519_v100_cluster'),'-o','IdentitiesOnly=yes','-o','BatchMode=yes']
    for p in [helper,package]:subprocess.run(['scp',*options,'-r',str(p),host+':'+remote+'/deployment/'],check=True)
    watcher=ROOT/'scripts/watch_alpha_softmode_followup_v1.py';watcher.write_bytes(watcher.read_bytes().replace(b'\r\n',b'\n'))
    subprocess.run(['scp',*options,str(watcher),host+':'+remote+'/scripts/'],check=True)
    alias=remote+'/scripts/queue_alpha_buckling_ionic_relax_v1.py';subprocess.run(['scp',*options,str(ROOT/'scripts/queue_dedicated_charged_endpoints.py'),host+':'+alias],check=True)
    command=(f'cd {remote} || exit 2\nif test -e queue/alpha_softmode_followup_watcher_v1; then cat queue/alpha_softmode_followup_watcher_v1/status.json; exit 0; fi\n'+
        'nohup runtime/v100_portable_v1_20261105/bin/python scripts/watch_alpha_softmode_followup_v1.py > queue/alpha_softmode_followup_watcher_v1.launcher.log 2>&1 < /dev/null &\n')
    observation=subprocess.run(['ssh',*options,host,command],check=True,capture_output=True,text=True,timeout=20)
    (ROOT/'results/alpha_conditional_followup_v1_submission.json').write_text(json.dumps(dict(helper_manifest_sha256=sha(helper/'manifest.json'),relax_manifest_sha256=sha(package/'manifest.json'),
        watcher_sha256=sha(watcher),worker_sha256=sha(ROOT/'scripts/queue_dedicated_charged_endpoints.py'),quantum_launch_requires_all_twelve_raw_precision_gates=True,
        CPU_quantum_fallback=False,observation=observation.stdout),indent=2))
    print('Frozen curvature auditor/watcher and conditional neutral ionic GPU relaxation prepared and queued')

if __name__=='__main__':main()
