import os,json,hashlib,shutil,tarfile
from pathlib import Path
import numpy as np
from run_bulk_pilot import run
from neb_raw_identity_contract import paw_signature,require_same_paw,require_normal_gpu_termination
from queue_dedicated_DFT_parity import charge_and_result
from crystal_level1_contract import require_GPU_environment
ROOT=Path('<MAIN_SERVER_ROOT>/sei_inverse_design')
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
 require_GPU_environment(os.environ)
 package=Path(__file__).resolve().parent;cfg=json.loads((package/'manifest.json').read_bytes())
 for n,h in cfg['files'].items():
  if sha(package/n)!=h:raise ValueError('Frozen package changed')
 approval=json.loads(Path(os.environ['SEI_VASP_GPU_APPROVAL']).read_bytes())
 if not approval['accepted'] or approval['binary_sha256']!=cfg['binary_sha256']:raise ValueError('GPU backend differs')
 entry=cfg['materials'][int(os.environ['SLURM_ARRAY_TASK_ID'])]
 work=ROOT/'campaigns'/cfg['case']/entry['case']/('job_'+os.environ['SLURM_JOB_ID']);work.mkdir(parents=True,exist_ok=False)
 shutil.copy2(__file__,work/'executed_driver.py')
 paw=work/'POTCAR'
 with tarfile.open('/public/software/somepackages/VASP/potpaw_PBE.54.tar_0_0.gz','r:gz') as z:
  paw.write_bytes(b''.join(z.extractfile(n+'/POTCAR').read() for n in ('Li_sv','N')))
 if sha(paw)!=cfg['PAW_sha256']:raise ValueError('PAW differs')
 leaf=work/'static';leaf.mkdir()
 for n in ('INCAR','KPOINTS'):shutil.copy2(package/entry['case']/n,leaf/n)
 result=run(leaf,package/entry['POSCAR'],paw)
 xml=(leaf/'vasprun.xml').read_bytes()
 require_same_paw(xml,paw_signature((package/'source_initial_vasprun.xml').read_bytes()))
 require_normal_gpu_termination((leaf/'OUTCAR').read_bytes(),(leaf/'vasp.stdout').read_bytes())
 q=charge_and_result(leaf)
 if q['charge_e']!=-1 or q['NELECT']!=110 or not np.isfinite(q['forces_eV_A']).all():raise ValueError('Charge/force differs')
 (work/'result.json').write_text(json.dumps(dict(entry=entry,XML_sha256=sha(leaf/'vasprun.xml'),energy_eV=q['energy_eV'],force_projection_eV_A=float(np.sum(q['forces_eV_A']*np.array(json.loads((package/'direction.json').read_bytes())))),scientific_admission=False)))
if __name__=='__main__':main()
