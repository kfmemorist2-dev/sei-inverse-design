"""Queue one ideal-beta charged relaxation after actual precision controls pass."""
from pathlib import Path
import hashlib,json,subprocess
from pymatgen.io.vasp import Incar
from pymatgen.core import Structure
from audit_vacancy_endpoints import identify_vacancy
from normalize_VASP_text_inputs import normalize_vasp_text_inputs
ROOT=Path(__file__).resolve().parents[1]


def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()


def main():
    audit_path=ROOT/'results/beta_charged_precision_raw_audits/20261107T132907Z/analysis.json'
    audited=json.loads(audit_path.read_bytes())
    if not audited['preliminary_starting_geometry_precision_accepted'] or len(audited['controls'])!=2:
        raise ValueError('Both actual charged starting-geometry precision controls required')
    source=ROOT/'deployment/beta_Li3N_charged_capacity_v1';config=json.loads((source/'manifest.json').read_bytes())
    for name,digest in config['files'].items():
        if sha(source/name)!=digest:raise ValueError('Frozen reference input differs')
    vacancy=identify_vacancy(Structure.from_file(source/'perfect_reference_POSCAR'),Structure.from_file(source/'initial_static/POSCAR'))
    out=ROOT/'deployment/beta_Li3N_charged_final_relax_v1';out.mkdir(exist_ok=False);leaf=out/'final';leaf.mkdir()
    for name in ['POSCAR','INCAR','KPOINTS']:(leaf/name).write_bytes((source/'initial_static'/name).read_bytes())
    original=ROOT/'deployment/polymorph_vacancy_endpoints_v1'
    if sha(original/'manifest.json')!=config['metadata']['original_polymorph_manifest_sha256']:
        raise ValueError('Original endpoint manifest changed')
    original_manifest=json.loads((original/'manifest.json').read_bytes())
    candidates=[row for row in original_manifest['cases'] if row['case']==config['metadata']['source_case']]
    if len(candidates)!=1:raise ValueError('Ambiguous original endpoint case')
    candidate=candidates[0];candidate_dir=original/config['metadata']['source_case']
    for name,digest in candidate['files'].items():
        if sha(candidate_dir/name)!=digest:raise ValueError('Original endpoint input changed')
    if sha(candidate_dir/'perfect_reference_POSCAR')!=sha(source/'perfect_reference_POSCAR'):
        raise ValueError('Different perfect reference')
    (leaf/'POSCAR').write_bytes((candidate_dir/'final/POSCAR').read_bytes())
    vacancy=identify_vacancy(Structure.from_file(source/'perfect_reference_POSCAR'),Structure.from_file(leaf/'POSCAR'))
    initial_audit_path=ROOT/'results/dedicated_endpoint_audits/20261108T091715Z/beta_Li3N_charged_initial_relax_P40_v1_20261107/audit.json'
    initial_audit=json.loads(initial_audit_path.read_bytes())
    if not initial_audit['endpoint_accepted'] or vacancy['vacancy_site_in_pristine']==initial_audit['actual_vacancy_audit']['vacancy_site_in_pristine']:
        raise ValueError('Initial not accepted or final vacancy not distinct')
    incar=Incar.from_file(leaf/'INCAR');incar.update(IBRION=2,ISIF=2,ISYM=0,NSW=400,EDIFF=1e-9,EDIFFG=-.0003,POTIM=.15,NELM=240,NELECT=110,LWAVE=False,LCHARG=False)
    incar.write_file(leaf/'INCAR');normalize_vasp_text_inputs(leaf)
    (out/'perfect_reference_POSCAR').write_bytes((source/'perfect_reference_POSCAR').read_bytes())
    meta=dict(config['metadata']);meta.pop('memory_hard_limit_GiB',None)
    meta.update(case=out.name,source_actual_precision_audit=audit_path.relative_to(ROOT).as_posix(),source_actual_precision_audit_sha256=sha(audit_path),
                charged_starting_geometry_precision_verified=True,charged_cut_k_convergence_verified=False,
                vacancy_site_in_perfect=vacancy['vacancy_site_in_pristine'],input_actual_vacancy_audit=vacancy,
                source_final_POSCAR_sha256=sha(candidate_dir/'final/POSCAR'),paired_initial_audit_sha256=sha(initial_audit_path),scope='Single ideal full-occupancy beta charged fixed-cell relaxation after starting-geometry numerical checks; no pair, no barrier or experimental partial occupancy interpretation',
                memory_scope='Capacity and controls observed successfully; original40GiB canary cgroup applies only to that original job')
    manifest=dict(metadata=meta,records=[dict(endpoint='final',folder='final',NELECT=110)],calculation_kind='endpoint_relaxation',
                  force_acceptance_eV_A=.0005,PAW_source_kind='private_supplement',private_PAW_source=config['private_PAW_source'],
                  expected_PAW_sha256=config['expected_PAW_sha256'],production_transport_admitted=False,training_admitted=False,
                  files={p.relative_to(out).as_posix():sha(p) for p in out.rglob('*') if p.is_file()})
    (out/'manifest.json').write_text(json.dumps(manifest,indent=2),encoding='utf-8')
    host='aiuser@<GPU_NODE_P40>';remote='<P40_ROOT>/sei_inverse_design';job='beta_Li3N_charged_final_relax_P40_v1_20261108';alias='queue_beta_Li3N_charged_final_relax_v1.py'
    observed=subprocess.check_output(['ssh','-o','BatchMode=yes',host,f'test ! -e {remote}/deployment/{out.name} && test ! -e {remote}/queue/{job} && test ! -e {remote}/scripts/{alias} && squeue -h -o "%i %u %T %j"'],text=True)
    if observed.strip():raise ValueError('Dedicated Slurm reservation requires inspection')
    worker=ROOT/'scripts/queue_dedicated_charged_endpoints.py'
    subprocess.run(['scp','-r',str(out),host+':'+remote+'/deployment/'],check=True)
    subprocess.run(['scp',str(worker),host+':'+remote+'/scripts/'+alias],check=True)
    command=f'cd {remote} || exit 2\nnohup runtime/p40_CPU_portable_v1_20261105/bin/python scripts/{alias} --project {remote} --job {job} --package {out.name} --host-kind p40 --gpu 0 > queue/{job}.launcher.log 2>&1 < /dev/null &\n'
    subprocess.run(['ssh','-o','BatchMode=yes',host,command],check=True,timeout=20)
    receipt=dict(job=job,GPU=0,package=out.relative_to(ROOT).as_posix(),package_manifest_sha256=sha(out/'manifest.json'),
                 worker_sha256=sha(worker),force_acceptance_eV_A=.0005,EDIFF_eV=1e-9,ENCUT_eV=1050,kmesh=[7,7,7],NELECT=110,
                 paired_initial_endpoint_independently_audited=True,CPU_scientific_fallback=False,full_occupancy_ideal_beta=True,production_transport_admitted=False)
    (ROOT/'results/beta_Li3N_charged_final_relax_submission.json').write_text(json.dumps(receipt,indent=2),encoding='utf-8')
    print(json.dumps(receipt))


if __name__=='__main__':main()
