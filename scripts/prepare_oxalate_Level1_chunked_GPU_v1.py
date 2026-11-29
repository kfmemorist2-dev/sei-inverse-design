"""Freeze recovery from the failed actual CONTCAR while reusing verified source scans."""
from pathlib import Path
import hashlib,json,zipfile
from pymatgen.io.vasp import Incar
from audit_failed_oxalate_scans_and_seed_v1 import audit
ROOT=Path(__file__).resolve().parents[1]
def sha(payload):return hashlib.sha256(payload).hexdigest()

def main():
    path=ROOT/'results/oxalate_failed_scans_and_restart_seed_raw_audit_v1.json';saved=json.loads(path.read_bytes());actual=audit()
    for key in actual:
        if key not in ['checked_utc','analyzer_sha256'] and actual[key]!=saved[key]:raise ValueError('Recomputed source evidence differs')
    old=ROOT/'deployment/oxalate_level1_GPU_v1';source=json.loads((old/'manifest.json').read_bytes());entry=source['materials'][0]
    out=ROOT/'deployment/oxalate_Level1_chunked_GPU_v1';out.mkdir(exist_ok=False)
    prefix='campaigns/crystal_level1_GPU_v1/Li2C2O4_MP1190287/job_195048/'
    with zipfile.ZipFile(ROOT/saved['source_archive_receipt']['local_file']) as z:
        seed=z.read(prefix+'relax1/CONTCAR');incar=z.read(prefix+'kspacing_0.16/INCAR')
    if sha(seed)!=saved['restart_seed_CONTCAR_sha256']:raise ValueError('Actual interrupted seed differs')
    (out/'restart_seed_POSCAR').write_bytes(seed);(out/'template_INCAR').write_bytes(incar)
    (out/'source_closed_scans_audit.json').write_bytes(path.read_bytes())
    for name in ['run_oxalate_Level1_chunked_GPU_v1.py','run_bulk_pilot.py','crystal_level1_contract.py','queue_dedicated_DFT_parity.py','normalize_VASP_text_inputs.py','neb_raw_identity_contract.py']:(out/name).write_bytes((ROOT/'scripts'/name).read_bytes())
    values=Incar.from_file(out/'template_INCAR')
    if values['ENCUT']!=1050 or values['EDIFF']!=1e-8 or values['EDIFFG']!=-.003 or values['NELECT']!=76:raise ValueError('Original converged source template differs')
    config=dict(source_case=entry,failed_source_job=195048,failed_source_work=prefix.rstrip('/'),source_package_manifest_sha256=saved['source_package_manifest_sha256'],source_closed_scans_audit_sha256=sha(path.read_bytes()),restart_seed_CONTCAR_sha256=sha(seed),failed_XML_sha256=saved['failed_relaxation_XML_sha256'],PAW_archive=source['PAW_archive'],required_GPU_binary_sha256=source['required_GPU_binary_sha256'],actual_XML_PAW_signature=saved['raw_scan_checks'][0]['actual_XML_PAW_signature'],selected_kmesh=saved['selected_kmesh'],ionic_steps_per_process=20,maximum_relaxation_processes=24,required_consecutive_parent_gates=2,force_limit_eV_A=.005,stress_component_limit_GPa=.05,unchanged_cutoff_eV=1050,earlier_closed_scan_count=6,earlier_closed_scans_recomputed=False,CPU_scientific_fallback=False,memory_growth_root_cause_proven=False,scope='Fresh GPU VASP process every at most20 ionic steps; original PAW/PBE/cut/k/SCF/force/stress gates retained, earlier closed scans reused, failed CONTCAR is only a seed. Confirm actual peak RSS experimentally.',files={p.name:sha(p.read_bytes()) for p in out.iterdir() if p.is_file()})
    (out/'manifest.json').write_text(json.dumps(config,indent=2),encoding='utf-8')
    result=dict(package=out.relative_to(ROOT).as_posix(),package_manifest_sha256=sha((out/'manifest.json').read_bytes()),source_closed_scans_audit_sha256=sha(path.read_bytes()),restart_seed_CONTCAR_sha256=sha(seed),earlier_scans_recomputed=False,ionic_steps_per_process=20,new_DFT_started=False)
    (ROOT/'results/oxalate_Level1_chunked_preparation.json').write_text(json.dumps(result,indent=2),encoding='utf-8');print(json.dumps(result))

if __name__=='__main__':main()
