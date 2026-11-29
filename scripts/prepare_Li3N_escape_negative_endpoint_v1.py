"""Relax both actual displaced configurations away from the demonstrated negative direction."""
from pathlib import Path
import hashlib,io,json,subprocess,zipfile
from ase.io import read,write
from pymatgen.io.vasp import Incar
from normalize_VASP_text_inputs import normalize_vasp_text_inputs

ROOT=Path(__file__).resolve().parents[1]
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def main():
    pointer=json.loads((ROOT/'results/nitride_static_followup_latest_stdout.json').read_text(encoding='utf-8-sig'));audit_path=ROOT/pointer['output']/'analysis.json';audit=json.loads(audit_path.read_text())
    report=next(r for r in audit['reports'] if r['case']=='Li3N_refined_endpoint_direction_probe_v1')
    if not report['all_expected_static_calls_raw_verified'] or not report['finite_sampled_negative_direction_observed']:raise ValueError('Audited negative direction required')
    checkpoint=ROOT/'results/dedicated_checkpoints/20261107T041619Z';entry=report['source_checkpoint'];archive=checkpoint/entry['local_file']
    if archive.stat().st_size!=entry['bytes'] or sha(archive)!=entry['sha256']:raise ValueError('Raw displaced-state source differs')
    source=ROOT/'deployment/Li3N_refined_endpoint_direction_probe_v1';config=json.loads((source/'manifest.json').read_text())
    if sha(source/'manifest.json')!=report['package_manifest_sha256']:raise ValueError('Frozen direction probe differs')
    out=ROOT/'deployment/Li3N_escape_negative_endpoint_v1';out.mkdir(exist_ok=False);records=[]
    with zipfile.ZipFile(archive) as outer:
        for label,actual in [('minus_escape','minus030'),('plus_escape','plus030')]:
            check=next(r for r in report['checks'] if r['endpoint']==actual)
            data=outer.read('queue/'+report['job']+'/'+actual+'_raw.zip')
            if hashlib.sha256(data).hexdigest()!=check['raw_archive_sha256']:raise ValueError('Displaced force call differs')
            leaf=out/label;leaf.mkdir()
            with zipfile.ZipFile(io.BytesIO(data)) as raw:
                xml=raw.read('vasprun.xml')
                if hashlib.sha256(xml).hexdigest()!=check['XML_sha256']:raise ValueError('Actual displaced geometry changed')
                (leaf/'source_static.xml').write_bytes(xml);atoms=read(leaf/'source_static.xml',format='vasp-xml')
                if len(atoms)!=31:raise ValueError('Actual seed composition changed')
                write(leaf/'POSCAR',atoms,format='vasp',direct=True,sort=False)
                incar=Incar.from_str(raw.read('INCAR').decode());incar.update(IBRION=2,ISIF=2,ISYM=0,NSW=400,EDIFF=1e-9,EDIFFG=-.0003,POTIM=.15,NELM=240,NELECT=110,ENCUT=950,LWAVE=False,LCHARG=False)
                incar.write_file(leaf/'INCAR');(leaf/'KPOINTS').write_bytes(raw.read('KPOINTS'));normalize_vasp_text_inputs(leaf)
            records.append(dict(endpoint=label,folder=label,NELECT=110,source_actual_static_XML_sha256=check['XML_sha256'],source_probe_endpoint=actual))
    perfect=ROOT/'deployment/Li3N_cross_endpoint_refinement_v1/perfect_reference_POSCAR';previous=json.loads((ROOT/'results/Li3N_cross_refined_pair_summary_v1.json').read_text())
    if sha(perfect)!=previous['common_perfect_reference_sha256']:raise ValueError('Vacancy reference changed')
    (out/'perfect_reference_POSCAR').write_bytes(perfect.read_bytes())
    meta=dict(config['metadata']);meta.update(case=out.name,scope='Two independent fixed-cell escape relaxations from actual +/-0.03A seeds of the demonstrated negative direction; not a NEB pair',
        source_negative_direction_raw_audit=audit_path.relative_to(ROOT).as_posix(),source_negative_direction_raw_audit_sha256=sha(audit_path),
        endpoints_are_escape_branches_not_NEB_pair=True,vacancy_identity_after_relaxation_requires_independent_classification=True,
        stable_endpoint_minima_proven=False,full_Hessian_verified=False,barrierless_transport_proven=False)
    for key in ['vacancy_site_in_perfect','final_vacancy_site_in_perfect']:meta.pop(key,None)
    manifest=dict(metadata=meta,records=records,calculation_kind='endpoint_relaxation',force_acceptance_eV_A=.0005,
        PAW_source_kind='private_supplement',private_PAW_source='combined/Li_sv_N/POTCAR',expected_PAW_sha256=config['expected_PAW_sha256'],
        production_transport_admitted=False,training_admitted=False,files={p.relative_to(out).as_posix():sha(p) for p in out.rglob('*') if p.is_file()})
    (out/'manifest.json').write_text(json.dumps(manifest,indent=2),encoding='utf-8')
    job='Li3N_escape_negative_endpoint_P40_v1_20261107';alias='queue_Li3N_escape_negative_endpoint_v1.py';host='aiuser@<GPU_NODE_P40>';remote='<P40_ROOT>/sei_inverse_design'
    before=subprocess.check_output(['ssh',host,f'test ! -e {remote}/deployment/{out.name} && test ! -e {remote}/queue/{job} && test ! -e {remote}/scripts/{alias} && squeue -h -o "%i %u %T %j"'],text=True)
    if before.strip():raise ValueError('Dedicated Slurm reservation needs inspection')
    subprocess.run(['scp','-r',str(out),host+':'+remote+'/deployment/'],check=True);worker=ROOT/'scripts/queue_dedicated_charged_endpoints.py'
    subprocess.run(['scp',str(worker),host+':'+remote+'/scripts/'+alias],check=True)
    command=f'cd {remote} || exit 2\nnohup runtime/p40_CPU_portable_v1_20261105/bin/python scripts/{alias} --project {remote} --job {job} --package {out.name} --host-kind p40 --gpu 1 > queue/{job}.launcher.log 2>&1 < /dev/null &\n'
    subprocess.run(['ssh',host,command],check=True,timeout=20)
    receipt=dict(job=job,GPU=1,package=out.relative_to(ROOT).as_posix(),package_manifest_sha256=sha(out/'manifest.json'),worker_sha256=sha(worker),
        independent_escape_relaxations=2,force_acceptance_eV_A=.0005,NELECT=110,ENCUT_eV=950,kmesh=[4,4,3],CPU_scientific_fallback=False,
        source_negative_direction_raw_audit_sha256=sha(audit_path),vacancy_identity_not_assumed=True,not_a_NEB_pair=True)
    (ROOT/'results/Li3N_escape_negative_endpoint_submission.json').write_text(json.dumps(receipt,indent=2),encoding='utf-8');print(json.dumps(receipt))

if __name__=='__main__':main()
