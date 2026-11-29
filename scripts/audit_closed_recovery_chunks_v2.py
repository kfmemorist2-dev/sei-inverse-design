"""Reaudit closed chunks from a live campaign without admitting a final parent."""
from pathlib import Path
import argparse,hashlib,json,re,zipfile
import numpy as np
from pymatgen.io.vasp import Incar
from pymatgen.io.ase import AseAtomsAdaptor
import audit_oxalate_chunked_Level1_v1 as oxalate
import audit_sulfate_chunked_Level1_v1 as sulfate
from crystal_anion_contract import screen_oxalate_motif
from sulfate_motif_contract import screen_sulfate_motif
ROOT=Path(__file__).resolve().parents[1]
def sha(b):return hashlib.sha256(b).hexdigest()
def audit(receipt_path):
 receipt=json.loads(receipt_path.read_bytes());archive=ROOT/receipt['local_file'];results=[]
 if not receipt['transfer_SHA_and_length_verified'] or receipt['active_outputs_included'] or receipt['licensed_payload_included'] or archive.stat().st_size!=receipt['bytes'] or sha(archive.read_bytes())!=receipt['sha256']:raise ValueError('Verified closed-only scientific archive required')
 with zipfile.ZipFile(archive) as z:
  for material,module in [('oxalate',oxalate),('sulfate',sulfate)]:
   package,config,original,submitted=module.source_preflight();source=next(r for r in receipt['sources'] if r['material']==material);job=submitted['Slurm_job'];prefix=source['source_work']+'/'
   if source['source_job']!=job or source['package_manifest_sha256']!=sha((package/'manifest.json').read_bytes()) or source['active_leaf_included'] or z.read(package.relative_to(ROOT).as_posix()+'/manifest.json')!=(package/'manifest.json').read_bytes() or z.read(prefix+'executed_driver.py')!=(package/('run_'+package.name+'.py')).read_bytes():raise ValueError('Actual source/driver/package identity differs')
   scheduler=z.read(prefix+'scheduler_at_capture.txt').decode()
   if not re.search(r'(?:^|\s)JobId='+str(job)+r'(?:\s|$)',scheduler):raise ValueError('Actual scheduler identity differs')
   rows=json.loads(z.read(prefix+'captured_closed_chunks.json'))['points'];labels=[r['label'] for r in rows]
   if labels!=['relax_chunk_'+str(i+1).zfill(2) for i in range(len(rows))] or len(rows)!=source['closed_chunks']:raise ValueError('Sequential closed chunk snapshot required')
   actual_labels={n[len(prefix):].split('/')[0] for n in z.namelist() if n.startswith(prefix+'relax_chunk_')}
   if actual_labels!=set(labels):raise ValueError('Active or unreported leaf entered snapshot')
   position=(package/'restart_seed_POSCAR').read_bytes();template=Incar.from_file(package/'template_INCAR');proofs=[]
   for row in rows:
    label=row['label'];inc=Incar(dict(template));inc.update(ENCUT=config['unchanged_cutoff_eV'],IBRION=2,ISIF=3,NSW=config['ionic_steps_per_process'])
    value,proof,atoms,cont,tree=module.audit_leaf(z,prefix+label+'/',position,inc,config['selected_kmesh'],config,job,True)
    if any(row[k]!=proof[k] for k in ['XML_sha256','CONTCAR_sha256','POSCAR_sha256','INCAR_sha256','maximum_sampled_resident_KiB']) or abs(value['energy_eV']-row['energy_eV'])>1e-7 or abs(value['max_force_eV_A']-row['max_force_eV_A'])>1e-7 or not np.allclose(value['stress_GPa'],row['stress_GPa'],atol=1e-7,rtol=0) or row['ionic_steps']!=proof['ionic_calculations'] or not row['electronic_converged']:raise ValueError('Actual chunk quantum/report binding differs')
    completed=json.loads(z.read(prefix+label+'/completed.json'))
    if any(completed[k]!=row[k] for k in ['energy_eV','max_force_eV_A','stress_GPa','ionic_steps','electronic_converged']):raise ValueError('Actual completion record differs')
    motif=(screen_oxalate_motif if material=='oxalate' else screen_sulfate_motif)(AseAtomsAdaptor.get_structure(atoms))
    proofs.append(dict(label=label,**proof,energy_eV=value['energy_eV'],evaluated_geometry_motif_passed=motif['geometric_motif_passed'],evaluated_force_and_stress_gate_passed=value['max_force_eV_A']<=.005 and float(abs(np.asarray(value['stress_GPa'])).max())<=.05));position=cont
   results.append(dict(material=material,source_job=job,closed_chunks_raw_verified=len(proofs),raw_checks=proofs,final_parent_admitted=False,final_static_controls_verified=False,memory_growth_root_cause_proven=False))
 return dict(sources=results,source_archive_receipt=receipt,active_leaf_audited=False,new_DFT_property_labels=0,analyzer_sha256=sha(Path(__file__).read_bytes()))
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--receipt',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args()
 if a.output.exists():raise ValueError('Do not overwrite a previous audit')
 result=audit(a.receipt);a.output.write_text(json.dumps(result,indent=2,allow_nan=False),encoding='utf-8');print(json.dumps(dict(output=str(a.output),closed_chunks=[(r['material'],r['closed_chunks_raw_verified']) for r in result['sources']],final_parents_admitted=False)))
