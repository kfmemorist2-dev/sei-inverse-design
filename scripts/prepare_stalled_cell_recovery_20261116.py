"""Continue two force-stopped cells using verified final geometry and external stress gates."""
import hashlib,io,json,re,shutil,tempfile,zipfile
from pathlib import Path
import numpy as np
from ase.io import read
from ase.geometry import find_mic
from queue_dedicated_DFT_parity import charge_and_result
from neb_raw_identity_contract import require_normal_gpu_termination,require_same_paw
ROOT=Path(__file__).resolve().parents[1]
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
    old='crystal_cohort_wave3_convergence_recovery_GPU_v1';name='sei_stalled_cell_recovery_GPU_20261116';src=ROOT/'deployment'/old;dst=ROOT/'deployment'/name;shutil.copytree(src,dst)
    cfg=json.loads((src/'manifest.json').read_bytes());cfg['materials']=cfg['materials'][:2]
    for e,job in zip(cfg['materials'],(196739,196740)):
        receipt=json.loads((ROOT/f'results/{old}_raw/job{job}/collection_receipt.json').read_bytes());archive=ROOT/receipt['local_file'];assert sha(archive)==receipt['sha256']
        prefix=f"campaigns/{old}/{e['case']}/job_{job}/"
        with zipfile.ZipFile(archive) as z,tempfile.TemporaryDirectory() as temp:
            points=json.loads(z.read(prefix+'partial_result.json'))['points'];last=points[-1];assert last['label']=='relax_chunk_40'
            leaf=prefix+last['label']+'/';folder=Path(temp)
            for fn in ('vasprun.xml','CONTCAR','OUTCAR','vasp.stdout'):(folder/fn).write_bytes(z.read(leaf+fn))
            q=charge_and_result(folder);assert q['charge_e']==0 and q['NELECT']==e['NELECT'] and len(q['forces_eV_A'])==e['atoms']
            require_normal_gpu_termination((folder/'OUTCAR').read_bytes(),(folder/'vasp.stdout').read_bytes())
            counts={s:read(folder/'CONTCAR',format='vasp').get_chemical_symbols().count(s) for s in e['species_order']}
            signature=[dict(atomspertype=counts[s],element=s,valence=p['ZVAL'],pseudopotential=p['TITEL']) for s,p in zip(e['species_order'],e['PAW_metadata'])];require_same_paw((folder/'vasprun.xml').read_bytes(),signature)
            cont=read(folder/'CONTCAR',format='vasp');xml=read(folder/'vasprun.xml',format='vasp-xml')
            assert cont.get_chemical_symbols()==xml.get_chemical_symbols() and np.allclose(cont.cell.array,xml.cell.array,atol=1e-7,rtol=0)
            assert max(find_mic(cont.positions-xml.positions,cont.cell,pbc=True)[1])<1e-6
            seed=dst/e['case']/'restart_seed_POSCAR';seed.write_bytes((folder/'CONTCAR').read_bytes())
            proof=dict(source_job=job,source_archive_sha256=receipt['sha256'],source_final_XML_sha256=sha(folder/'vasprun.xml'),source_final_CONTCAR_sha256=sha(seed),source_scf_normal_GPU_PAW_electrons_geometry_verified=True,max_force_eV_A=float(np.linalg.norm(q['forces_eV_A'],axis=1).max()),max_stress_GPa=float(abs(q['stress_VASP_kbar']).max())*.1,geometry_only_reuse=True,previous_force_only_stop_disabled=True,scientific_admission=False)
            (dst/e['case']/'source_audit.json').write_text(json.dumps(proof,indent=2),encoding='utf-8');e['stalled_cell_recovery']=proof
            e['recovery']['seed_sha256']=sha(seed)
    driver=dst/'run_crystal_cohort_level1_GPU_v1.py';s=driver.read_text().replace(old,name).replace('EDIFF=1e-8','EDIFF=1e-9').replace('NSW=8 if relax','NSW=2 if relax').replace('EDIFFG=-.003','EDIFFG=0 if relax else -.003').replace('range(1,41)','range(1,161)')
    compile(s,str(driver),'exec');driver.write_text(s,encoding='utf-8',newline='\n')
    cfg['files']={p.relative_to(dst).as_posix():sha(p) for p in dst.rglob('*') if p.is_file() and p.name!='manifest.json' and '__pycache__' not in p.parts};(dst/'manifest.json').write_text(json.dumps(cfg,indent=2),encoding='utf-8')
    queue=ROOT/'deployment/sei_continuous_GPU_20261116/tasks.json';config=json.loads(queue.read_bytes());boundary=next(i for i,t in enumerate(config['tasks']) if t.get('property')=='relaxed_ion_native_elastic_tensor')
    new=[dict(id=name+'_'+str(i),package=name,index=i,driver=driver.name,manifest_sha256=sha(dst/'manifest.json'),material=e['case'],cause='force-only EDIFFG stops before residual stress gate',remedy=dict(EDIFFG=0,ionic_steps_per_process=2,external_force_and_stress_gates=True),scientific_admission=False) for i,e in enumerate(cfg['materials'])]
    config['tasks'][boundary:boundary]=new
    # All still-pending variable-cell repair families need the same external
    # force+stress stop; do not change frozen native-derivative jobs.
    for package_name in {t['package'] for t in config['tasks'] if t.get('property')!='relaxed_ion_native_elastic_tensor'}:
        package=ROOT/'deployment'/package_name;manifest=json.loads((package/'manifest.json').read_bytes());p=package/'run_crystal_cohort_level1_GPU_v1.py';s=p.read_text()
        s=re.sub(r'EDIFFG=(-[.0-9]+)',r'EDIFFG=0 if relax else \1',s)
        compile(s,str(p),'exec');p.write_text(s,encoding='utf-8',newline='\n');manifest['files'][p.name]=sha(p);manifest['external_stress_gate_requires_no_internal_force_only_stop']=True
        (package/'manifest.json').write_text(json.dumps(manifest,indent=2),encoding='utf-8')
        for t in config['tasks']:
            if t['package']==package_name:t['manifest_sha256']=sha(package/'manifest.json')
    queue.write_text(json.dumps(config,indent=2),encoding='utf-8');print(json.dumps(dict(added_stalled_cells=2,total_tasks=len(config['tasks']))))
if __name__=='__main__':main()
