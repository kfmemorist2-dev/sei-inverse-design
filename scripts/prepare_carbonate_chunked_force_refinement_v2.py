"""Freeze bounded-process carbonate strain refinement from verified closed geometry."""
from pathlib import Path
import ast,copy,hashlib,json,shutil,zipfile
from neb_raw_identity_contract import paw_signature
ROOT=Path(__file__).resolve().parents[1]
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
 old=ROOT/'deployment/carbonate_all_force_refinement_GPU_v1';cfg=json.loads((old/'manifest.json').read_bytes())
 for n,h in cfg['files'].items():
  if sha(old/n)!=h:raise ValueError('Frozen source differs: '+n)
 out=ROOT/'deployment/carbonate_chunked_force_refinement_GPU_v2';out.mkdir(exist_ok=False)
 for p in old.iterdir():
  if p.is_file() and p.name!='manifest.json':shutil.copy2(p,out/p.name)
 helpers=ROOT/'deployment/LiOH_soft_point0_chunked_GPU_v2'
 shutil.copy2(old/'INCAR',out/'template_INCAR')
 for n in ['profiled_GPU_run.py','neb_raw_identity_contract.py','vasp_runtime_precision_contract.py']:shutil.copy2(helpers/n,out/n)
 source=(ROOT/'scripts/run_LiOH_soft_point0_chunked_GPU_v2.py').read_text(encoding='utf-8-sig')
 source=source.replace('import hashlib,json,os,shutil,socket,tarfile,sys','import argparse,hashlib,json,os,shutil,socket,tarfile,sys')
 a=source.index(" source=ROOT/cfg['failed_source_work']");b=source.index(' approval=json.loads',a)
 source=source[:a]+''' parser=argparse.ArgumentParser();parser.add_argument('--index',type=int,required=True);args=parser.parse_args()
 if args.index not in cfg['refinement_indices']:raise ValueError('Unregistered point')
 point_config=cfg['points'][args.index];source=ROOT/point_config['source_closed_work']
 if sha(source/'relax/CONTCAR')!=point_config['source_CONTCAR_sha256'] or sha(source/'relax/vasprun.xml')!=point_config['source_XML_sha256']:raise ValueError('Actual closed source differs')
 initial=read(package/'parent_POSCAR',format='vasp');seed=read(package/point_config['POSCAR_file'],format='vasp')
 if not np.allclose(initial.cell.array@np.array(point_config['deformation_gradient']).T,seed.cell.array,atol=1e-7,rtol=0) or initial.get_chemical_symbols()!=seed.get_chemical_symbols():raise ValueError('Prescribed strain/source seed differs')
''' + source[b:]
 source=source.replace("work=ROOT/'campaigns'/cfg['case']/('job_'","work=ROOT/'campaigns'/cfg['case']/('point_'+str(args.index).zfill(2))/('job_'")
 source=source.replace("failed_source_job=cfg['failed_source_job'],seed_sha256=cfg['seed_sha256'],point=cfg['point']","source_closed_job=point_config['source_closed_work'],seed_sha256=point_config['source_CONTCAR_sha256'],point=point_config")
 source=source.replace("q['NELECT']!=20 or len(atoms)!=6","q['NELECT']!=cfg['NELECT'] or len(atoms)!=cfg['atoms']")
 source=source.replace("position=package/'restart_seed_POSCAR'","position=package/point_config['POSCAR_file']").replace("dict(index=0,point=cfg['point']","dict(index=args.index,point=point_config")
 ast.parse(source);(out/'run_carbonate_chunked_force_refinement_GPU_v2.py').write_bytes(source.replace('\r\n','\n').encode())
 signature=json.loads((ROOT/'results/carbonate_all24_actual_raw_audit_v1.json').read_bytes())
 baseline=ROOT/'results/server_bundles'/cfg['baseline_archive']['file']
 if sha(baseline)!=cfg['baseline_archive']['sha256']:raise ValueError('Actual baseline differs')
 with zipfile.ZipFile(baseline) as z:
  matches=[z.read(n) for n in z.namelist() if n.endswith('vasprun.xml') and hashlib.sha256(z.read(n)).hexdigest()==cfg['baseline_XML_sha256']]
 if len(matches)!=1:raise ValueError('Actual parent XML missing/ambiguous')
 cfg.update(case=out.name,source_package_manifest_sha256=sha(old/'manifest.json'),expected_PAW_sha256=signature['actual_PAW_sha256'],actual_PAW_signature=paw_signature(matches[0]),ionic_steps_per_process=8,maximum_relaxation_processes=64,required_consecutive_force_gates=2,independent_final_static_required=True,zero_stress_gate_applied_to_strained_cell=False)
 cfg['files']={p.name:sha(p) for p in out.iterdir() if p.is_file()};(out/'manifest.json').write_text(json.dumps(cfg,indent=2));print(sha(out/'manifest.json'))
if __name__=='__main__':main()
