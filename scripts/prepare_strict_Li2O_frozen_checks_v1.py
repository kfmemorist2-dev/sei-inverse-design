"""Freeze and queue cut/k controls for the newly audited strict-parent path."""
from pathlib import Path
import hashlib
import json
import subprocess
from ase.io import read, write
from pymatgen.io.vasp import Incar, Kpoints
from audit_strict_Li2O_source_binding import audit as source_binding
from normalize_VASP_text_inputs import normalize_vasp_text_inputs

ROOT = Path(__file__).resolve().parents[1]


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    binding = source_binding()
    source = ROOT / 'results/dedicated_NEB_raw_audits/20261107T132906Z/Li2O_strict_parent_NEB_P40_v1_20261107'
    audit = json.loads((source / 'audit.json').read_bytes())
    if not audit['full_pilot_force_gate_accepted'] or audit['package_manifest_sha256'] != binding['package_manifest_sha256']:
        raise ValueError('Actual new strict-parent NEB source required')
    trajectory = source / 'climb.traj'
    if sha(trajectory) != audit['source_climb_trajectory_sha256']:
        raise ValueError('Actual source trajectory differs')
    images = read(trajectory, index='-7:')
    saddle = max(range(len(images)), key=lambda i: images[i].get_potential_energy())
    if saddle in [0, len(images)-1]:
        raise ValueError('Resolved internal sampled energy maximum required')
    out = ROOT / 'deployment/Li2O_strict_parent_frozen_checks_v2'
    out.mkdir(exist_ok=False)
    records = []
    for setting, cut, mesh in [('reference',1150,[4,4,4]),('cut1350',1350,[4,4,4]),('kfine',1150,[5,5,5])]:
        for label, index in [('initial',0),('saddle',saddle)]:
            leaf = out / (setting + '_' + label)
            leaf.mkdir()
            atoms = images[index].copy()
            atoms.calc = None
            write(leaf/'POSCAR', atoms, format='vasp', direct=True, sort=False)
            Incar(dict(ENCUT=cut,PREC='Accurate',EDIFF=1e-8,IBRION=-1,NSW=0,ISYM=0,ISPIN=1,NELECT=94,
                       ISMEAR=0,SIGMA=.05,LREAL=False,LASPH=True,ADDGRID=True,LWAVE=False,LCHARG=False,
                       NELM=220,ALGO='Normal',GGA='PE',NCORE=1,NPAR=1,KPAR=1)).write_file(leaf/'INCAR')
            Kpoints.gamma_automatic(mesh).write_file(leaf/'KPOINTS')
            normalize_vasp_text_inputs(leaf)
            records.append(dict(endpoint=leaf.name,folder=leaf.name,setting=setting,geometry=label,
                                image_index=index,NELECT=94,ENCUT_eV=cut,kmesh=mesh))
    meta = dict(audit['metadata'])
    meta.update(case=out.name,source_trajectory_sha256=sha(trajectory),source_raw_audit= str((source/'audit.json').relative_to(ROOT)).replace('\\','/'),
                source_raw_audit_sha256=sha(source/'audit.json'),reference_pilot_barrier_eV=audit['forward_barrier_eV'],
                frozen_difference_target_eV=.01,old_parent_controls_reused=False,
                limitation='New strict-parent actual fixed initial/sampled maximum;10meV energy-difference sensitivity only. No stronger-setting reoptimized path or size convergence.')
    components = json.loads((ROOT/'results/Li2O_control_PAW_metadata.json').read_bytes())['components']
    manifest = dict(metadata=meta,records=records,calculation_kind='static_path_convergence',
                    PAW_source_kind='private_supplement_components',private_PAW_components=components,
                    expected_PAW_sha256=audit['actual_PAW_sha256'],force_acceptance_eV_A=.025,
                    production_transport_admitted=False,training_admitted=False,
                    files={p.relative_to(out).as_posix():sha(p) for p in out.rglob('*') if p.is_file()})
    (out/'manifest.json').write_text(json.dumps(manifest,indent=2),encoding='utf-8')
    host='aiuser@<GPU_NODE_P40>'; remote='<P40_ROOT>/sei_inverse_design'
    job='Li2O_strict_parent_frozen_checks_P40_v2_20261107'; alias='queue_Li2O_strict_parent_frozen_checks_v2.py'
    observed=subprocess.check_output(['ssh','-o','BatchMode=yes',host,
        f'test ! -e {remote}/deployment/{out.name} && test ! -e {remote}/queue/{job} && test ! -e {remote}/scripts/{alias} && squeue -h -o "%i %u %T %j"'],text=True)
    if observed.strip():raise ValueError('Dedicated Slurm reservation requires inspection')
    worker=ROOT/'scripts/queue_dedicated_charged_endpoints.py'
    subprocess.run(['scp','-r',str(out),host+':'+remote+'/deployment/'],check=True)
    subprocess.run(['scp',str(worker),host+':'+remote+'/scripts/'+alias],check=True)
    command=f'cd {remote} || exit 2\nnohup runtime/p40_CPU_portable_v1_20261105/bin/python scripts/{alias} --project {remote} --job {job} --package {out.name} --host-kind p40 --gpu 0 > queue/{job}.launcher.log 2>&1 < /dev/null &\n'
    subprocess.run(['ssh','-o','BatchMode=yes',host,command],check=True,timeout=20)
    receipt=dict(job=job,GPU=0,package=out.relative_to(ROOT).as_posix(),package_manifest_sha256=sha(out/'manifest.json'),
                 worker_sha256=sha(worker),new_static_calls=6,source_actual_path_sha256=sha(trajectory),
                 old_parent_controls_reused=False,CPU_scientific_fallback=False,production_transport_admitted=False)
    (ROOT/'results/Li2O_strict_parent_frozen_checks_submission.json').write_text(json.dumps(receipt,indent=2),encoding='utf-8')
    print(json.dumps(receipt))


if __name__ == '__main__':main()
