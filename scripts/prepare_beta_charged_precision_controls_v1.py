"""Queue two charged ideal-beta SCF controls after the successful capacity pilot.

Reuse the actual capacity SCF as reference; do not repeat it or admit transport.
"""
from pathlib import Path
import hashlib,json,subprocess
from pymatgen.io.vasp import Incar,Kpoints
from normalize_VASP_text_inputs import normalize_vasp_text_inputs

ROOT=Path(__file__).resolve().parents[1]
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def main():
    pointer=json.loads((ROOT/'results/nitride_static_followup_latest_stdout.json').read_text(encoding='utf-8-sig'));audit_path=ROOT/pointer['output']/'analysis.json';report=next(r for r in json.loads(audit_path.read_text())['reports'] if r['case']=='beta_Li3N_charged_capacity_v1')
    if not report['all_expected_static_calls_raw_verified'] or not report['charged_capacity_SCF_succeeded']:raise ValueError('Successful raw-audited capacity reference required')
    source=ROOT/'deployment/beta_Li3N_charged_capacity_v1';config=json.loads((source/'manifest.json').read_text())
    if sha(source/'manifest.json')!=report['package_manifest_sha256']:raise ValueError('Reference package changed')
    out=ROOT/'deployment/beta_Li3N_charged_precision_controls_v1';out.mkdir(exist_ok=False);records=[]
    for label,cut,mesh in [('cut1150',1150,[7,7,7]),('kfine888',1050,[8,8,8])]:
        leaf=out/label;leaf.mkdir()
        for name in ['POSCAR','INCAR','KPOINTS']:
            p=source/'initial_static'/name
            if sha(p)!=config['files']['initial_static/'+name]:raise ValueError('Reference source input changed')
            (leaf/name).write_bytes(p.read_bytes())
        incar=Incar.from_file(leaf/'INCAR');incar.update(ENCUT=cut,EDIFF=1e-8,NSW=0,IBRION=-1,ISIF=2,ISYM=0,NELECT=110,LWAVE=False,LCHARG=False);incar.write_file(leaf/'INCAR');Kpoints.gamma_automatic(mesh).write_file(leaf/'KPOINTS');normalize_vasp_text_inputs(leaf)
        records.append(dict(endpoint=label,folder=label,NELECT=110,ENCUT_eV=cut,kmesh=mesh))
    meta=dict(config['metadata']);meta.update(case=out.name,source_capacity_raw_audit=audit_path.relative_to(ROOT).as_posix(),source_capacity_raw_audit_sha256=sha(audit_path),
        existing_reference_call=report['checks'][0],new_reference_DFT_calls=0,
        scope='Charged starting geometry numerical controls before endpoint relaxation; not relaxed-endpoint or barrier convergence',
        endpoint_relaxation_admitted=False,charged_numerical_convergence_verified=False,
        preliminary_energy_difference_limit_eV_atom=.001,preliminary_force_component_difference_limit_eV_A=.001,preliminary_stress_component_difference_limit_GPa=.05)
    manifest=dict(metadata=meta,records=records,calculation_kind='static_single_point',PAW_source_kind='private_supplement',private_PAW_source='combined/Li_sv_N/POTCAR',expected_PAW_sha256=config['expected_PAW_sha256'],production_transport_admitted=False,training_admitted=False,files={p.relative_to(out).as_posix():sha(p) for p in out.rglob('*') if p.is_file()})
    (out/'manifest.json').write_text(json.dumps(manifest,indent=2),encoding='utf-8')
    host='aiuser@<GPU_NODE_P40>';remote='<P40_ROOT>/sei_inverse_design';job='beta_Li3N_charged_precision_controls_P40_v1_20261107';alias='queue_beta_Li3N_charged_precision_controls_v1.py'
    state=subprocess.check_output(['ssh',host,f'test ! -e {remote}/deployment/{out.name} && test ! -e {remote}/queue/{job} && test ! -e {remote}/scripts/{alias} && squeue -h -o "%i %u %T %j"'],text=True)
    if state.strip():raise ValueError('Dedicated Slurm reservation requires inspection')
    subprocess.run(['scp','-r',str(out),host+':'+remote+'/deployment/'],check=True);worker=ROOT/'scripts/queue_dedicated_charged_endpoints.py';subprocess.run(['scp',str(worker),host+':'+remote+'/scripts/'+alias],check=True)
    command=f'cd {remote} || exit 2\nnohup runtime/p40_CPU_portable_v1_20261105/bin/python scripts/{alias} --project {remote} --job {job} --package {out.name} --host-kind p40 --gpu 0 > queue/{job}.launcher.log 2>&1 < /dev/null &\n';subprocess.run(['ssh',host,command],check=True,timeout=20)
    receipt=dict(job=job,GPU=0,waits_for_existing_strict_oxide_NEB_lock=True,package=out.relative_to(ROOT).as_posix(),package_manifest_sha256=sha(out/'manifest.json'),worker_sha256=sha(worker),new_static_controls=2,existing_reference_SCF_reused=1,CPU_scientific_fallback=False,full_occupancy_ideal_beta=True,production_transport_admitted=False)
    (ROOT/'results/beta_Li3N_charged_precision_controls_submission.json').write_text(json.dumps(receipt,indent=2),encoding='utf-8');print(json.dumps(receipt))

if __name__=='__main__':main()
