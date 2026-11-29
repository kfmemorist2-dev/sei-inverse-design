"""Freeze fresh cut/k controls on the actual accepted tighter LiF path."""
from pathlib import Path
import hashlib,io,json,zipfile
from ase.io import read,write
from pymatgen.io.vasp import Incar,Kpoints
from normalize_VASP_text_inputs import normalize_vasp_text_inputs
ROOT=Path(__file__).resolve().parents[1]
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
 audit_path=ROOT/'results/LiF_tight_seeded_NEB_complete_raw_audit_v1.json';a=json.loads(audit_path.read_bytes());path_package=ROOT/'deployment/LiF_tight_seeded_NEB_P40_v1';cfg=json.loads((path_package/'manifest.json').read_bytes())
 if not a['full_tight_path_raw_accepted'] or sha(path_package/'manifest.json')!=a['package_manifest_sha256']:raise ValueError('Accepted actual tight path required')
 entry=a['source_checkpoint'];matches=list((ROOT/'results/dedicated_checkpoints').glob('*/'+entry['local_file']))
 if len(matches)!=1 or sha(matches[0])!=entry['sha256']:raise ValueError('Actual source checkpoint changed')
 with zipfile.ZipFile(matches[0]) as z:
  trajectory=z.read('campaigns/dedicated_charged_NEB_v1/'+a['job']+'/climb.traj')
  if hashlib.sha256(trajectory).hexdigest()!=a['source_climb_trajectory_sha256']:raise ValueError('Actual closed path changed')
  images=read(io.BytesIO(trajectory),format='traj',index='-7:');peak=max(range(len(images)),key=lambda i:images[i].get_potential_energy());proof=next(r for r in a['raw_checks'] if r['image']==peak);data=z.read(proof['raw_call'])
  if hashlib.sha256(data).hexdigest()!=proof['raw_call_sha256']:raise ValueError('Actual sampled maximum raw call changed')
 with zipfile.ZipFile(io.BytesIO(data)) as z:template=Incar.from_str(z.read('INCAR').decode())
 if len(images)!=7 or peak in [0,6] or len(images[0])!=53:raise ValueError('Actual resolved 53-atom internal maximum required')
 out=ROOT/'deployment/LiF_tight_path_frozen_checks_v1';out.mkdir(exist_ok=False);(out/'source_climb.traj').write_bytes(trajectory);records=[]
 for setting,cut,mesh in [('reference',1050,[3,3,3]),('cut1150',1150,[3,3,3]),('kfine',1050,[4,4,4])]:
  for geometry,index in [('initial',0),('saddle',peak)]:
   leaf=out/(setting+'_'+geometry);leaf.mkdir();atoms=images[index].copy();atoms.calc=None;write(leaf/'POSCAR',atoms,format='vasp',direct=True,sort=False)
   inc=Incar(dict(template));inc.update(ENCUT=cut,EDIFF=1e-9,IBRION=-1,NSW=0,ISYM=0,NELM=240,NELECT=268,LWAVE=False,LCHARG=False,NCORE=1,NPAR=1,KPAR=1);inc.write_file(leaf/'INCAR');Kpoints.gamma_automatic(mesh).write_file(leaf/'KPOINTS');normalize_vasp_text_inputs(leaf)
   records.append(dict(endpoint=leaf.name,folder=leaf.name,setting=setting,geometry=geometry,image_index=index,NELECT=268,ENCUT_eV=cut,kmesh=mesh))
 paw=json.loads((ROOT/'results/server_snapshots/LiF/paw_metadata.json').read_bytes());alias='queue_LiF_tight_path_frozen_checks_v1.py';worker=ROOT/'deployment/Li2S_size_remaining_v2/queue_Li2S_size_remaining_v2.py';(out/alias).write_bytes(worker.read_bytes())
 meta=dict(cfg['metadata']);meta.update(case=out.name,source_raw_audit=audit_path.relative_to(ROOT).as_posix(),source_raw_audit_sha256=sha(audit_path),source_trajectory_sha256=sha(out/'source_climb.traj'),reference_pilot_barrier_eV=a['forward_barrier_eV'],frozen_difference_target_eV=.001,fresh_reference_EDIFF_eV=1e-9,source_path_EDIFF_eV=1e-9,old_coarser_path_controls_reused=False,scope='Six fresh same-geometry tighter-path controls; neither reoptimized higher-precision NEB nor defect size/network/carrier-concentration convergence')
 manifest=dict(metadata=meta,records=records,calculation_kind='static_path_convergence',PAW_source_kind='private_supplement_components',private_PAW_components=[dict(file='potpaw_PBE/'+r['species']+'/POTCAR',sha256=r['sha256']) for r in paw],expected_PAW_sha256=cfg['PAW_sha256'],required_GPU_binary_sha256='43aff5967f03503e0ad38fc52fc92ad97f09bad8d1ad4fbb4e4246b8e46fcce2',force_acceptance_eV_A=.025,production_transport_admitted=False,training_admitted=False,files={p.relative_to(out).as_posix():sha(p) for p in out.rglob('*') if p.is_file()})
 (out/'manifest.json').write_text(json.dumps(manifest,indent=2),encoding='utf-8');print(json.dumps(dict(package=out.name,source_actual_peak=peak,calls=6,manifest_sha256=sha(out/'manifest.json'))))
if __name__=='__main__':main()
