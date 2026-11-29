"""Freeze fresh numerical controls on the actual80atom initial and sampled maximum."""
from pathlib import Path
import ast,hashlib,json
from ase.io import read,write
from pymatgen.io.vasp import Incar,Kpoints
from normalize_VASP_text_inputs import normalize_vasp_text_inputs

ROOT=Path(__file__).resolve().parents[1]
def sha(data):return hashlib.sha256(data).hexdigest()

def main():
    source=ROOT/'results/dedicated_NEB_raw_audits/20261107T211531Z/Li2S_size_NEB_V100_v2_20261105';audit=json.loads((source/'audit.json').read_bytes());trajectory=source/'climb.traj'
    if not audit['full_pilot_force_gate_accepted'] or sha(trajectory.read_bytes())!=audit['source_climb_trajectory_sha256'] or audit['metadata']['atoms']!=80 or audit['metadata']['NELECT']!=322 or audit['metadata']['charge_e']!=-1:raise ValueError('Actual independently audited80atom source required')
    images=read(trajectory,index='-7:');peak=max(range(len(images)),key=lambda i:images[i].get_potential_energy())
    if len(images)!=7 or peak in [0,6]:raise ValueError('Resolved actual internal sampled maximum required')
    out=ROOT/'deployment/Li2S_size_frozen_checks_v1';out.mkdir(exist_ok=False);records=[]
    for setting,cut,mesh in [('reference',750,[3,3,3]),('cut950',950,[3,3,3]),('kfine',750,[4,4,4])]:
        for label,index in [('initial',0),('saddle',peak)]:
            leaf=out/(setting+'_'+label);leaf.mkdir();atoms=images[index].copy();atoms.calc=None
            write(leaf/'POSCAR',atoms,format='vasp',direct=True,sort=False)
            Incar(dict(ENCUT=cut,PREC='Accurate',EDIFF=1e-8,IBRION=-1,NSW=0,ISYM=0,ISPIN=1,NELECT=322,
                       ISMEAR=0,SIGMA=.05,LREAL=False,LASPH=True,ADDGRID=True,LWAVE=False,LCHARG=False,
                       NELM=220,ALGO='Normal',GGA='PE',NCORE=1,NPAR=1,KPAR=1)).write_file(leaf/'INCAR')
            Kpoints.gamma_automatic(mesh).write_file(leaf/'KPOINTS');normalize_vasp_text_inputs(leaf)
            records.append(dict(endpoint=leaf.name,folder=leaf.name,setting=setting,geometry=label,image_index=index,NELECT=322,ENCUT_eV=cut,kmesh=mesh))
    metadata=dict(audit['metadata']);metadata.update(case=out.name,source_raw_audit=(source/'audit.json').relative_to(ROOT).as_posix(),source_raw_audit_sha256=sha((source/'audit.json').read_bytes()),
        source_trajectory_sha256=sha(trajectory.read_bytes()),reference_pilot_barrier_eV=audit['forward_barrier_eV'],frozen_difference_target_eV=.001,
        fresh_reference_EDIFF_eV=1e-8,source_path_EDIFF_eV=1e-7,old23atom_controls_reused=False,
        limitation='Six fresh fixed80atom geometry calls atEDIFF1e-8. Tests source SCF/cut/k sensitivity; no stronger-setting reoptimized path, finite-size convergence, full Hessian/network or conductivity admission.')
    components=json.loads((ROOT/'results/Li2S_size_control_PAW_metadata_v1.json').read_bytes())['components']
    worker=(ROOT/'scripts/queue_dedicated_charged_endpoints.py').read_text(encoding='utf-8-sig')
    before="purpose=config.get('calculation_kind','endpoint_relaxation')"
    if worker.count(before)!=1:raise ValueError('Unexpected canonical worker context')
    worker=worker.replace(before,"if approved['binary_sha256']!=config['required_GPU_binary_sha256']:raise ValueError('Frozen GPU binary differs')\n        "+before)
    ast.parse(worker);(out/'queue_Li2S_size_frozen_checks_v1.py').write_bytes(worker.replace('\r\n','\n').encode())
    manifest=dict(metadata=metadata,records=records,calculation_kind='static_path_convergence',PAW_source_kind='private_supplement_components',private_PAW_components=components,
        expected_PAW_sha256=audit['actual_PAW_sha256'],required_GPU_binary_sha256='43aff5967f03503e0ad38fc52fc92ad97f09bad8d1ad4fbb4e4246b8e46fcce2',
        force_acceptance_eV_A=.025,production_transport_admitted=False,training_admitted=False,
        files={p.relative_to(out).as_posix():sha(p.read_bytes()) for p in out.rglob('*') if p.is_file()})
    (out/'manifest.json').write_text(json.dumps(manifest,indent=2),encoding='utf-8')
    report=dict(package=out.relative_to(ROOT).as_posix(),package_manifest_sha256=sha((out/'manifest.json').read_bytes()),new_static_calls=6,atoms=80,NELECT=322,
        source_actual_path_sha256=sha(trajectory.read_bytes()),fresh_reference_EDIFF_eV=1e-8,source_path_EDIFF_eV=1e-7,frozen_difference_target_eV=.001,
        old23atom_controls_reused=False,size_convergence_admitted=False,submitted=False)
    (ROOT/'results/Li2S_size_frozen_checks_preparation_v1.json').write_text(json.dumps(report,indent=2));print(json.dumps(report))

if __name__=='__main__':main()
