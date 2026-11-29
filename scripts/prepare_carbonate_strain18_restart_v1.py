"""Prepare a new continuation from the verified last complete killed-job step."""
from pathlib import Path
import hashlib,json,zipfile
import numpy as np
from ase.io import read

ROOT=Path(__file__).resolve().parents[1]
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def main():
    audit=ROOT/'results/failed_strain_recovery_point18/job_195053/report.json'
    report=json.loads(audit.read_text());archive=audit.parent/'failed_source195030.zip'
    if archive.stat().st_size!=report['bytes'] or sha(archive)!=report['sha256']:raise ValueError('Failed-source archive transfer differs')
    if not report['restart_CONTCAR_matches_last_complete_XML_step'] or report['failed_attempt_admitted']:raise ValueError('Not an admissible continuation geometry')
    package=ROOT/'deployment/carbonate_finite_strain_GPU_v1'
    if sha(package/'manifest.json')!=report['source_package_manifest_sha256']:raise ValueError('Original scientific package changed')
    out=ROOT/'deployment/carbonate_strain18_restart_v1';out.mkdir(parents=True,exist_ok=False)
    with zipfile.ZipFile(archive) as z:
        position=z.read('campaigns/carbonate_finite_strain_GPU_v1/point_18/job_195030/relax/CONTCAR')
    if hashlib.sha256(position).hexdigest()!=report['source_CONTCAR_sha256']:raise ValueError('Raw restart geometry changed')
    (out/'restart_POSCAR').write_bytes(position);(out/'source_audit.json').write_bytes(audit.read_bytes())
    config=json.loads((package/'manifest.json').read_text());original=read(package/config['points'][18]['POSCAR_file'],format='vasp');restart=read(out/'restart_POSCAR',format='vasp')
    if restart.get_chemical_symbols()!=original.get_chemical_symbols() or not np.allclose(restart.cell.array,original.cell.array,atol=1e-7,rtol=0):raise ValueError('Wrong fixed strained cell')
    # New worker version, preserving every scientific setting and original v3 bytes.
    code=(ROOT/'scripts/run_main_finite_strain_GPU_point_v3.py').read_text()
    anchor="    work=ROOT/'campaigns'/config['case']/f'point_{args.index:02d}'/('job_'+os.environ['SLURM_JOB_ID'])"
    guard="""    restart_package=ROOT/'deployment/carbonate_strain18_restart_v1'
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
"""
    if code.count(anchor)!=1:raise ValueError('Driver anchor changed')
    code=code.replace(anchor,guard+anchor)
    code=code.replace("run(folder,package/point['POSCAR_file'],paw)","run(folder,restart_package/'restart_POSCAR',paw)")
    code=code.replace("binary_sha256=config['required_binary_sha256'],PAW_sha256=sha(paw),hostname=socket.gethostname()))", "binary_sha256=config['required_binary_sha256'],PAW_sha256=sha(paw),hostname=socket.gethostname(),restart_contract_sha256=sha(restart_package/'manifest.json'),source_failed_job=195030,source_restart_CONTCAR_sha256=restart_contract['source_CONTCAR_sha256']))")
    compile(code,'recovery-worker','exec')
    (out/'run_carbonate_strain18_restart_v1.py').write_text(code,encoding='utf-8')
    contract=dict(source_job=195030,source_CONTCAR_sha256=report['source_CONTCAR_sha256'],
                  original_scientific_package_sha256=report['source_package_manifest_sha256'],
                  starting_geometry_only_no_failed_energy_label_reused=True,all_DFT_parameters_unchanged=True,
                  memory_reservation_GiB=110,actual_available_memory_gate_GiB=80,exclusive_node=True,
                  files={p.name:sha(p) for p in out.iterdir() if p.is_file()})
    (out/'manifest.json').write_text(json.dumps(contract,indent=2),encoding='utf-8')
    print(json.dumps(dict(package=out.relative_to(ROOT).as_posix(),manifest_sha256=sha(out/'manifest.json'),last_complete_steps=report['closed_ionic_steps'])))

if __name__=='__main__':main()
