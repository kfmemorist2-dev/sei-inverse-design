"""Freeze sulfate continuation at the normal closed, still unconverged second segment."""
from pathlib import Path
import ast,hashlib,json,zipfile
from pymatgen.io.vasp import Incar
from audit_Li2SO4_closed_stages_v1 import audit

ROOT=Path(__file__).resolve().parents[1]
def sha(data):return hashlib.sha256(data).hexdigest()

def main():
    path=ROOT/'results/Li2SO4_job195006_post_guard_closed_stages_raw_audit_v1.json';saved=json.loads(path.read_bytes())
    actual=audit((ROOT/saved['source_archive_receipt']['source_terminal_scheduler_proof']).parent/'collection_receipt.json')
    for key,value in actual.items():
        if key not in ['analyzer_sha256','checked_utc'] and value!=saved[key]:raise ValueError('Actual seven source stages differ from retained audit')
    if not saved['source_terminal_scheduler_state_independently_verified'] or saved['source_snapshot_stage']!='parent_requires_further_relaxation' or saved['actual_closed_static_scan_count']!=5 or saved['actual_closed_relaxation_count']!=2 or saved['selected_ENCUT_eV']!=950 or saved['selected_kmesh']!=[8,6,5]:raise ValueError('Require the actual terminal unaccepted sulfate source')
    source=ROOT/'deployment/crystal_cohort_level1_GPU_v1';manifest=json.loads((source/'manifest.json').read_bytes());entry=saved['source_case'];prefix='campaigns/crystal_level1_GPU_v1/Li2SO4_COD1010467/job_195006/'
    with zipfile.ZipFile(ROOT/saved['source_archive_receipt']['local_file']) as z:
        seed=z.read(prefix+'relax2/CONTCAR');template=z.read(prefix+'relax2/INCAR')
    if sha(seed)!=saved['restart_seed_CONTCAR_sha256']:raise ValueError('Actual closed restart seed differs')
    out=ROOT/'deployment/sulfate_Level1_chunked_GPU_v1';out.mkdir(exist_ok=False)
    (out/'restart_seed_POSCAR').write_bytes(seed);(out/'template_INCAR').write_bytes(template);(out/'source_closed_stages_audit.json').write_bytes(path.read_bytes())
    for name in ['run_sulfate_Level1_chunked_GPU_v1.py','run_bulk_pilot.py','crystal_level1_contract.py','queue_dedicated_DFT_parity.py','normalize_VASP_text_inputs.py','neb_raw_identity_contract.py']:
        (out/name).write_bytes((ROOT/'scripts'/name).read_bytes())
    inc=Incar.from_file(out/'template_INCAR')
    if inc['ENCUT']!=950 or inc['EDIFF']!=1e-8 or inc['EDIFFG']!=-.003 or inc['POTIM']!=.2 or inc['NELECT']!=144 or entry['atoms']!=28:raise ValueError('Actual sulfate frozen template differs')
    ast.parse((out/'run_sulfate_Level1_chunked_GPU_v1.py').read_bytes())
    config=dict(source_case=entry,source_job=195006,source_work=prefix.rstrip('/'),required_source_stage='parent_requires_further_relaxation',
                source_package_manifest_sha256=saved['source_package_manifest_sha256'],source_closed_stages_audit_sha256=sha(path.read_bytes()),
                restart_seed_CONTCAR_sha256=sha(seed),source_last_closed_XML_sha256=saved['last_closed_XML_sha256'],
                PAW_archive=manifest['PAW_archive'],required_GPU_binary_sha256=manifest['required_GPU_binary_sha256'],
                actual_XML_PAW_signature=saved['actual_XML_PAW_signature'],selected_kmesh=[8,6,5],unchanged_cutoff_eV=950,
                ionic_steps_per_process=8,maximum_relaxation_processes=32,required_consecutive_parent_gates=2,
                force_limit_eV_A=.005,stress_component_limit_GPa=.05,earlier_closed_scan_count=5,earlier_closed_scans_recomputed=False,
                CPU_scientific_fallback=False,memory_growth_root_cause_proven=False,
                chunk_size_basis='Original second process reached about32GiB around its tenth evaluated ionic calculation. Eight-step fresh processes target lower resident memory; improvement is not verified until actual observations.',
                scope='Continue normal closed but unaccepted28atom neutral144electron sulfate. Preserve original950eV/k8x6x5/PBE/PAW/SCF/force/stress protocol; reuse5 independently audited initial scans. No parent admission before final static/controls/raw audit.',
                files={p.name:sha(p.read_bytes()) for p in out.iterdir() if p.is_file()})
    (out/'manifest.json').write_text(json.dumps(config,indent=2),encoding='utf-8')
    report=dict(package=out.relative_to(ROOT).as_posix(),package_manifest_sha256=sha((out/'manifest.json').read_bytes()),source_job=195006,
                source_closed_stages_audit=path.relative_to(ROOT).as_posix(),source_closed_stages_audit_sha256=sha(path.read_bytes()),
                restart_seed_CONTCAR_sha256=sha(seed),ionic_steps_per_process=8,ENCUT_eV=950,kmesh=[8,6,5],atoms=28,NELECT=144,
                original_source_GPU_job_restarted=False,parent_admitted=False,submitted=False)
    (ROOT/'results/sulfate_Level1_chunked_GPU_preparation_v1.json').write_text(json.dumps(report,indent=2));print(json.dumps(report))

if __name__=='__main__':main()
