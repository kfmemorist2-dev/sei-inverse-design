"""Queue cause-specific recovery of completed-but-unqualified Level1 sources."""
import hashlib,json,shutil,zipfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
    rows=json.loads((ROOT/'results/terminal_numerical_causes_20261116.json').read_bytes());new=[]
    for wave in (4,5):
        selected=[r for r in rows if r['wave']==wave and 'independent_auditor_failure_requires_separate_investigation' not in r['causes']]
        if not selected:continue
        name=f'sei_numerical_cause_wave{wave}_20261116';package=ROOT/'deployment'/name
        shutil.copytree(ROOT/'deployment'/f'sei_cause_repair_wave{wave}_20261116',package)
        cfg=json.loads((ROOT/'deployment'/f'crystal_cohort_level1_GPU_wave{wave}_v1/manifest.json').read_bytes());entries=[]
        for row in selected:
            e=dict(cfg['materials'][row['index']]);e.update(repair_source=row,repair_ALGO='Normal',repair_TCP=False,repair_SIGMA=.01 if 'finite_smearing_free_energy_derivative_semantics' in row['causes'] else .05)
            dest=ROOT/f"results/crystal_cohort_GPU_wave{wave}_raw/job{row['source_job']}"
            receipt=json.loads((dest/'collection_receipt.json').read_bytes())
            with zipfile.ZipFile(ROOT/receipt['local_file']) as archive:
                prefix=f"campaigns/crystal_level1_GPU_wave{wave}_v1/{row['case']}/job_{row['source_job']}/"
                original=json.loads(archive.read(prefix+'result.json'))
            if 'final_cutoff_convergence_gate' in row['causes']:
                floor=max(p['ENCUT_eV'] for p in original['points'])
                e['repair_cutoff_floor']=floor
                cfg['cutoffs_eV']=sorted(set(cfg['cutoffs_eV']+[floor+offset for offset in (0,100,200,300)]))
            if 'final_kpoint_convergence_gate' in row['causes']:
                e['repair_kmesh_floor']=next(p['kmesh'] for p in original['points'] if p['label']=='final_kpoint_control')
            entries.append(e)
        cfg['materials']=entries
        p=package/'run_crystal_cohort_level1_GPU_v1.py';s=p.read_text().replace(f'sei_cause_repair_wave{wave}_20261116',name)
        s=s.replace('SIGMA=.05','SIGMA=entry.get(\'repair_SIGMA\',.05)').replace('for spacing in [.16,.128,.1024]:','for spacing in [.16,.128,.1024,.08192,.065536,.0524288]:')
        s=s.replace("for cut in manifest['cutoffs_eV']:","for cut in [c for c in manifest['cutoffs_eV'] if c>=entry.get('repair_cutoff_floor',min(manifest['cutoffs_eV']))]:")
        s=s.replace("mesh=gamma_mesh(structure.cell.array,.20);previous=None;cutoff_control=None","mesh=[max(a,b) for a,b in zip(gamma_mesh(structure.cell.array,.20),entry.get('repair_kmesh_floor',[1,1,1]))];previous=None;cutoff_control=None")
        s=s.replace("refined=gamma_mesh(structure.cell.array,spacing)","refined=[max(a,b) for a,b in zip(mesh,gamma_mesh(structure.cell.array,spacing))]")
        s=s.replace('import numpy as np','import numpy as np\nimport xml.etree.ElementTree as ET')
        needle="            result.update(label=label,ENCUT_eV=cut,kmesh=mesh,XML_sha256=sha(folder/'vasprun.xml'),CONTCAR_sha256=sha(folder/'CONTCAR'))"
        assert needle in s
        s=s.replace(needle,"""            tree=ET.parse(folder/'vasprun.xml');last=tree.findall('calculation')[-1]
            free=float(last.find("energy/i[@name='e_fr_energy']").text)
            energy_difference=abs(free-quantum['energy_eV'])/entry['atoms']
            if energy_difference>.0001:raise ValueError('Smearing/free-energy derivative gate remains open; no property admission')
"""+needle)
        compile(s,str(p),'exec');p.write_text(s,encoding='utf-8',newline='\n')
        cfg['repair_scope']='observed numerical causes; smearing gate retained, expanded k search, bounded relaxation; new raw auditor required'
        cfg['files']={p.relative_to(package).as_posix():sha(p) for p in package.rglob('*') if p.is_file() and p.name!='manifest.json' and '__pycache__' not in p.parts}
        (package/'manifest.json').write_text(json.dumps(cfg,indent=2),encoding='utf-8')
        for index,e in enumerate(entries):new.append(dict(id=name+'_'+str(index),package=name,index=index,driver='run_crystal_cohort_level1_GPU_v1.py',manifest_sha256=sha(package/'manifest.json'),material=e['case'],cause=e['repair_source']['causes'],remedy=dict(SIGMA=e['repair_SIGMA'],kpoint_search_extended=True,ionic_steps_per_process=2,consecutive_parent_gates=2),scientific_admission=False))
    queue=ROOT/'deployment/sei_continuous_GPU_20261116/tasks.json';tasks=json.loads(queue.read_bytes());boundary=next((i for i,t in enumerate(tasks['tasks']) if t.get('property')=='relaxed_ion_native_elastic_tensor'),len(tasks['tasks']))
    tasks['tasks'][boundary:boundary]=new
    staged=queue.with_suffix('.next.json');staged.write_text(json.dumps(tasks,indent=2),encoding='utf-8');staged.replace(queue)
    (ROOT/'results/continuous_numerical_repair_inventory_20261116.json').write_text(json.dumps(dict(tasks=new,cases=len(new),total_continuous_tasks=len(tasks['tasks'])),indent=2),encoding='utf-8')
    print(json.dumps(dict(numerical_repair_cases=len(new),total_tasks=len(tasks['tasks']))))
if __name__=='__main__':main()
