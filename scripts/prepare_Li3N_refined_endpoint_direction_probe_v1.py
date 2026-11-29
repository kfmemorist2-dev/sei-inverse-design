"""Probe local curvature at the refined high-energy endpoint along the actual NEB departure.

Five fresh charged static calls; this is neither a full Hessian nor a barrier.
"""
from pathlib import Path
import hashlib,json,subprocess,zipfile
import numpy as np
from ase.io import read,write
from pymatgen.io.vasp import Incar
from normalize_VASP_text_inputs import normalize_vasp_text_inputs

ROOT=Path(__file__).resolve().parents[1]
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def main():
    pointer=json.loads((ROOT/'results/Li3N_cross_refined_initial_latest_stdout.json').read_text(encoding='utf-8-sig'))
    audit_path=ROOT/pointer['output']/'Li3N_cross_endpoint_refinement_P40_v1_20261107/audit.json'
    audited=json.loads(audit_path.read_text());raw=audit_path.parent/'initial_raw.zip'
    if not audited['endpoint_accepted'] or audited['max_force_eV_A']>.0005 or sha(raw)!=audited['raw_archive_sha256']:raise ValueError('Verified tight endpoint required')
    source=ROOT/'deployment/Li3N_cross_endpoint_refinement_v1';source_config=json.loads((source/'manifest.json').read_text())
    previous_pointer=json.loads((ROOT/'results/Li3N_cross_orbit_complete_raw_audit_latest_stdout.json').read_text())
    previous=ROOT/previous_pointer['output'];old_audit=json.loads((previous/'audit.json').read_text());trajectory=previous/'climb.traj'
    if sha(trajectory)!=old_audit['source_climb_trajectory_sha256']:raise ValueError('Audited actual path changed')
    images=read(trajectory,index='-7:')
    out=ROOT/'deployment/Li3N_refined_endpoint_direction_probe_v1';out.mkdir(exist_ok=False)
    with zipfile.ZipFile(raw) as z:
        xml=z.read('vasprun.xml')
        if hashlib.sha256(xml).hexdigest()!=audited['XML_sha256']:raise ValueError('Actual refined geometry changed')
        (out/'source_refined_initial.xml').write_bytes(xml)
        incar=Incar.from_str(z.read('INCAR').decode());kpoints=z.read('KPOINTS')
    atoms=read(out/'source_refined_initial.xml',format='vasp-xml')
    if len(atoms)!=31 or atoms.get_chemical_symbols()!=images[0].get_chemical_symbols() or not np.allclose(atoms.cell.array,images[0].cell.array,atol=1e-7,rtol=0):raise ValueError('Probe source order/cell mismatch')
    direction=images[1].positions-images[0].positions
    direction-=direction.mean(axis=0) # remove uniform translation, preserve unwrapped departure
    scale=float(np.linalg.norm(direction,axis=1).max())
    if scale<=.01 or not np.isfinite(direction).all():raise ValueError('Actual departure direction unavailable')
    direction/=scale
    incar.update(IBRION=-1,NSW=0,ISIF=2,ISYM=0,EDIFF=1e-9,NELECT=110,ENCUT=950,NELM=240,LWAVE=False,LCHARG=False)
    records=[]
    for label,amplitude in [('center',0.),('minus015',-.015),('plus015',.015),('minus030',-.03),('plus030',.03)]:
        leaf=out/label;leaf.mkdir();displaced=atoms.copy();displaced.calc=None;displaced.positions=atoms.positions+amplitude*direction
        write(leaf/'POSCAR',displaced,format='vasp',direct=True,sort=False);incar.write_file(leaf/'INCAR');(leaf/'KPOINTS').write_bytes(kpoints)
        normalize_vasp_text_inputs(leaf)
        records.append(dict(endpoint=label,folder=label,NELECT=110,amplitude_A=amplitude))
    metadata=dict(source_config['metadata'],case=out.name,source_refined_endpoint_audit=audit_path.relative_to(ROOT).as_posix(),
        source_refined_endpoint_audit_sha256=sha(audit_path),source_raw_archive_sha256=sha(raw),source_XML_sha256=audited['XML_sha256'],
        source_actual_NEB_trajectory_sha256=sha(trajectory),direction_max_atom_normalized=direction.tolist(),
        direction_definition='Actual old converged chain image1-image0, unwrapped Cartesian; uniform translation removed; maximum atom norm normalized to1',
        direction_source_image_indices=[0,1],probe_amplitudes_A=[.015,.03],
        stable_endpoint_minima_proven=False,full_Hessian_verified=False,barrierless_transport_proven=False,
        scope='Local finite-amplitude direction probe at actual tightly refined charged initial endpoint; no equilibrium defect concentration or activation energy label')
    config=dict(metadata=metadata,records=records,calculation_kind='static_single_point',PAW_source_kind='private_supplement',
        private_PAW_source='combined/Li_sv_N/POTCAR',expected_PAW_sha256=audited['actual_PAW_sha256'],
        production_transport_admitted=False,training_admitted=False,
        files={p.relative_to(out).as_posix():sha(p) for p in out.rglob('*') if p.is_file()})
    (out/'manifest.json').write_text(json.dumps(config,indent=2),encoding='utf-8')
    host='aiuser@<GPU_NODE_P40>';remote='<P40_ROOT>/sei_inverse_design';job='Li3N_refined_endpoint_direction_probe_P40_v1_20261107';alias='queue_Li3N_refined_endpoint_direction_probe_v1.py'
    observation=subprocess.check_output(['ssh','-o','BatchMode=yes',host,f'test ! -e {remote}/deployment/{out.name} && test ! -e {remote}/queue/{job} && test ! -e {remote}/scripts/{alias} && squeue -h -o "%i %u %T %j"'],text=True)
    if observation.strip():raise ValueError('Slurm reservation requires resource inspection before enqueue')
    subprocess.run(['scp','-r',str(out),host+':'+remote+'/deployment/'],check=True)
    worker=ROOT/'scripts/queue_dedicated_charged_endpoints.py';subprocess.run(['scp',str(worker),host+':'+remote+'/scripts/'+alias],check=True)
    command=f'cd {remote} || exit 2\nnohup runtime/p40_CPU_portable_v1_20261105/bin/python scripts/{alias} --project {remote} --job {job} --package {out.name} --host-kind p40 --gpu 1 > queue/{job}.launcher.log 2>&1 < /dev/null &\n'
    subprocess.run(['ssh',host,command],check=True,timeout=20)
    receipt=dict(job=job,package=out.relative_to(ROOT).as_posix(),package_manifest_sha256=sha(out/'manifest.json'),worker_sha256=sha(worker),
        GPU=1,fresh_static_calls=5,NELECT=110,ENCUT_eV=950,kmesh=[4,4,3],EDIFF_eV=1e-9,
        GPU_lock_queue_after_existing_beta_capacity=True,CPU_scientific_fallback=False,full_Hessian_verified=False,activation_energy_label_admitted=False)
    (ROOT/'results/Li3N_refined_endpoint_direction_probe_submission.json').write_text(json.dumps(receipt,indent=2),encoding='utf-8');print(json.dumps(receipt))

if __name__=='__main__':main()
