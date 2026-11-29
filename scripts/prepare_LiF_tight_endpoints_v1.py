"""Tighten the actual LiF pilot endpoints on the same audited neutral lattice."""
from pathlib import Path
from contextlib import closing
import hashlib,json,sqlite3,subprocess
from ase.io import read,write
from pymatgen.io.vasp import Incar,Kpoints
from normalize_VASP_text_inputs import normalize_vasp_text_inputs

ROOT=Path(__file__).resolve().parents[1]
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def main():
    registry=json.loads((ROOT/'config/job_registry.json').read_text());graph_path=ROOT/registry['LiF_actual_periodic_graph_audit'];graph=json.loads(graph_path.read_text())
    source=ROOT/'results/LiF_NEB_GPU_194815';audit=json.loads((source/'audit.json').read_text());trajectory=source/'climb.traj';inputs=ROOT/'campaigns/transport_endpoints_v2/LiF_VLi_minus1';meta=json.loads((inputs/'metadata.json').read_text())
    if sha(trajectory)!=audit['source_climb_trajectory_sha256'] or sha(trajectory)!=graph['source_actual_trajectory_sha256'] or not audit['original_pilot_force_gate_accepted']:raise ValueError('Audited actual LiF path required')
    if sha(inputs/'perfect_reference_POSCAR')!=graph['perfect_reference_sha256']:raise ValueError('Vacancy reference changed')
    with closing(sqlite3.connect(ROOT/'results/crystal_database_v1/sei_crystal_phases.sqlite')) as c:
        bound=c.execute("SELECT count(*) FROM calculation_geometry g JOIN calculation_record c ON c.id=g.calculation_id WHERE g.raw_structure_sha256=? AND c.calculation_type='native_elastic_halfstep'",(meta['parent_CONTCAR_sha256'],)).fetchone()[0]
    if bound!=1:raise ValueError('Neutral lattice not bound to the admitted actual LiF elastic parent')
    original=ROOT/'deployment/LiF_frozen_checks_v1';frozen=json.loads((original/'manifest.json').read_text());control=json.loads((ROOT/registry['LiF_frozen_cut_k_raw_audit']).read_text())
    if sha(original/'manifest.json')!=control['source_package_manifest_sha256']:raise ValueError('Prior precision source changed')
    images=read(trajectory,index='-7:');out=ROOT/'deployment/LiF_tight_endpoints_v1';out.mkdir(exist_ok=False);records=[]
    for label,index in [('initial',0),('final',6)]:
        leaf=out/label;leaf.mkdir();atoms=images[index].copy();atoms.calc=None
        if len(atoms)!=53:raise ValueError('Wrong actual endpoint composition')
        write(leaf/'POSCAR',atoms,format='vasp',direct=True,sort=False)
        incar=Incar.from_file(original/'reference_initial/INCAR');incar.update(IBRION=2,ISIF=2,ISYM=0,NSW=300,EDIFF=1e-9,EDIFFG=-.0003,POTIM=.15,NELM=240,ENCUT=1050,NELECT=268,LWAVE=False,LCHARG=False)
        incar.write_file(leaf/'INCAR');Kpoints.gamma_automatic([3,3,3]).write_file(leaf/'KPOINTS');normalize_vasp_text_inputs(leaf)
        records.append(dict(endpoint=label,folder=label,NELECT=268,source_actual_trajectory_frame=index,source_actual_old_force_eV_A=graph['actual_endpoint_max_forces_eV_A'][0 if index==0 else 1]))
    (out/'perfect_reference_POSCAR').write_bytes((inputs/'perfect_reference_POSCAR').read_bytes())
    metadata=dict(meta,case=out.name,source_actual_graph_audit=graph_path.relative_to(ROOT).as_posix(),source_actual_graph_audit_sha256=sha(graph_path),source_trajectory_sha256=sha(trajectory),
        expected_paw_valence={'Li':3,'F':7},source_neutral_parent_unchanged=True,
        scope='Tighter fixed-cell charged endpoints from the actual LiF pilot. Reassess identities and complete tighter path before updating the old barrier',stable_endpoint_minima_proven=False,full_Hessian_verified=False)
    manifest=dict(metadata=metadata,records=records,calculation_kind='endpoint_relaxation',force_acceptance_eV_A=.0005,PAW_source_kind='private_supplement',private_PAW_source='combined/Li_sv_F/POTCAR',expected_PAW_sha256=control['actual_PAW_sha256'],production_transport_admitted=False,training_admitted=False,files={p.relative_to(out).as_posix():sha(p) for p in out.rglob('*') if p.is_file()})
    (out/'manifest.json').write_text(json.dumps(manifest,indent=2),encoding='utf-8')
    host='aiuser@<GPU_NODE_P40>';remote='<P40_ROOT>/sei_inverse_design';job='LiF_tight_endpoints_P40_v1_20261107';alias='queue_LiF_tight_endpoints_v1.py'
    observed=subprocess.check_output(['ssh',host,f'test ! -e {remote}/deployment/{out.name} && test ! -e {remote}/queue/{job} && test ! -e {remote}/scripts/{alias} && squeue -h -o "%i %u %T %j"'],text=True)
    if observed.strip():raise ValueError('Dedicated Slurm reservation requires inspection')
    subprocess.run(['scp','-r',str(out),host+':'+remote+'/deployment/'],check=True);worker=ROOT/'scripts/queue_dedicated_charged_endpoints.py';subprocess.run(['scp',str(worker),host+':'+remote+'/scripts/'+alias],check=True)
    command=f'cd {remote} || exit 2\nnohup runtime/p40_CPU_portable_v1_20261105/bin/python scripts/{alias} --project {remote} --job {job} --package {out.name} --host-kind p40 --gpu 1 > queue/{job}.launcher.log 2>&1 < /dev/null &\n';subprocess.run(['ssh',host,command],check=True,timeout=20)
    receipt=dict(job=job,GPU=1,package=out.relative_to(ROOT).as_posix(),package_manifest_sha256=sha(out/'manifest.json'),worker_sha256=sha(worker),source_neutral_parent_CONTCAR_sha256=meta['parent_CONTCAR_sha256'],force_acceptance_eV_A=.0005,EDIFF_eV=1e-9,ENCUT_eV=1050,kmesh=[3,3,3],NELECT=268,waits_for_existing_nitride_escape_GPU1_lock=True,CPU_scientific_fallback=False,old_barrier_replaced=False)
    (ROOT/'results/LiF_tight_endpoints_submission.json').write_text(json.dumps(receipt,indent=2),encoding='utf-8');print(json.dumps(receipt))

if __name__=='__main__':main()
