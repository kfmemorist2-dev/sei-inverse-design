"""Freeze 48 relaxed-ion cut/k controls from the accepted 24 actual final statics."""
import hashlib,json,shutil,subprocess,zipfile
from pathlib import Path
import numpy as np
from ase.io import read
from pymatgen.io.vasp import Incar
ROOT=Path(__file__).resolve().parents[1]
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
    audit_path=ROOT/'results/carbonate_complete24_replacement_raw_audit_20261117.json';audit=json.loads(audit_path.read_bytes())
    assert audit['elastic_properties_admitted'] and len(audit['raw_points'])==24
    assert sha(audit_path.with_suffix('.executed_analyzer.py'))==audit['analyzer_sha256']
    queue=ROOT/'deployment/sei_continuous_GPU_20261116/tasks.json';before=queue.read_bytes();config=json.loads(before);new=[]
    for variant,cut,mesh in [('cut1150',1150,[10,10,7]),('kfine',1050,[12,12,9])]:
        name='carbonate_tensor_'+variant+'_GPU_20261117';src=ROOT/'deployment/carbonate_failed_points_restart_GPU_v4';package=ROOT/'deployment'/name;shutil.copytree(src,package)
        cfg=json.loads((src/'manifest.json').read_bytes());cfg.update(case=name,ENCUT_eV=cut,kmesh=mesh,refinement_indices=list(range(24)),materials=[dict(case=f'point_{i:02d}') for i in range(24)],restart_sources={},precision_variant=variant,source_strict24_raw_audit_sha256=sha(audit_path),source_tensor_properties=audit['tensor']['properties'],precision_control_admitted=False)
        shutil.copy2(audit_path,package/'source_strict24_raw_audit.json')
        for record in audit['raw_points']:
            index=record['point']['index'];job=record['source_job']
            if index in (18,22):
                archive=ROOT/f'results/carbonate_restart_raw_20261117/job{job}/job{job}.zip';receipt=json.loads(archive.with_suffix('.json').read_bytes());campaign='carbonate_failed_points_restart_GPU_v4'
            else:
                receipt=record['source_archive_receipt'];archive=ROOT/receipt['local_file'];campaign='carbonate_chunked_force_refinement_GPU_v3'
            assert sha(archive)==receipt['sha256'] and archive.stat().st_size==receipt['bytes']
            work=f'campaigns/{campaign}/point_{index:02d}/job_{job}'
            with zipfile.ZipFile(archive) as z:
                geometry=z.read(work+'/final_static/CONTCAR');xml=z.read(work+'/final_static/vasprun.xml')
            assert hashlib.sha256(geometry).hexdigest()==record['final_reference']['CONTCAR_sha256']
            assert hashlib.sha256(xml).hexdigest()==record['final_reference']['XML_sha256']
            seed=f'precision_point_{index:02d}_POSCAR';(package/seed).write_bytes(geometry)
            point=cfg['points'][index];point.update(POSCAR_file=seed,source_closed_work=work,source_CONTCAR_sha256=hashlib.sha256(geometry).hexdigest(),source_XML_sha256=hashlib.sha256(xml).hexdigest())
            cfg['restart_sources'][str(index)]=dict(source_job=job,POSCAR_file=seed,restart_seed_sha256=point['source_CONTCAR_sha256'],source_final_XML_sha256=point['source_XML_sha256'],source_archive_sha256=receipt['sha256'],geometry_only_restart=True,source_quantum_labels_reused=False)
            parent=read(package/'parent_POSCAR',format='vasp');atoms=read(package/seed,format='vasp')
            assert np.allclose(parent.cell.array@np.array(point['deformation_gradient']).T,atoms.cell.array,atol=1e-7,rtol=0)
        template=Incar.from_file(src/'template_INCAR');template['ENCUT']=cut;template.write_file(package/'template_INCAR')
        (package/'KPOINTS').write_text('Frozen strict carbonate tensor precision\n0\nGamma\n'+' '.join(map(str,mesh))+'\n0 0 0\n',encoding='ascii')
        p=package/'run_carbonate_chunked_force_refinement_GPU_v2.py';s=p.read_text()
        s=s.replace("parser.add_argument('--index',type=int,required=True)","parser.add_argument('--index',type=int,default=int(os.environ['SLURM_ARRAY_TASK_ID']))")
        s=s.replace("source/'relax/CONTCAR'","source/'final_static/CONTCAR'").replace("source/'relax/vasprun.xml'","source/'final_static/vasprun.xml'")
        compile(s,str(p),'exec');p.write_text(s,encoding='utf-8',newline='\n')
        cfg['files']={p.relative_to(package).as_posix():sha(p) for p in package.rglob('*') if p.is_file() and p.name!='manifest.json' and '__pycache__' not in p.parts}
        (package/'manifest.json').write_text(json.dumps(cfg,indent=2),encoding='utf-8')
        for i in range(24):new.append(dict(id=name+'_'+str(i),package=name,index=i,driver=p.name,manifest_sha256=sha(package/'manifest.json'),material='Li2CO3',property='relaxed_ion_finite_strain_tensor_precision',variant=variant,strain_index=i,scientific_admission=False))
    # Prioritize this remaining core-phase gate without changing running claims.
    config['tasks'][6:6]=new
    assert len({t['id'] for t in config['tasks']})==len(config['tasks'])
    for name in sorted({t['package'] for t in new}):subprocess.run(['scp','-r',str(ROOT/'deployment'/name),'battery-server:<HPC_ROOT>/sei_inverse_design/deployment/'],check=True)
    remote=ROOT/'results/carbonate_tensor_precision_remote_queue_before_20261117.json'
    subprocess.run(['scp','battery-server:<HPC_ROOT>/sei_inverse_design/deployment/sei_continuous_GPU_20261116/tasks.json',str(remote)],check=True)
    assert remote.read_bytes()==before
    queue.write_text(json.dumps(config,indent=2),encoding='utf-8')
    subprocess.run(['scp',str(queue),'battery-server:<HPC_ROOT>/sei_inverse_design/deployment/sei_continuous_GPU_20261116/tasks.next.json'],check=True)
    subprocess.run(['ssh','battery-server','mv <HPC_ROOT>/sei_inverse_design/deployment/sei_continuous_GPU_20261116/tasks.next.json <HPC_ROOT>/sei_inverse_design/deployment/sei_continuous_GPU_20261116/tasks.json'],check=True)
    after=ROOT/'results/carbonate_tensor_precision_remote_queue_after_20261117.json';subprocess.run(['scp','battery-server:<HPC_ROOT>/sei_inverse_design/deployment/sei_continuous_GPU_20261116/tasks.json',str(after)],check=True);assert after.read_bytes()==queue.read_bytes()
    receipt=dict(continuous_job=196891,added_tasks=new,total_internal_tasks=len(config['tasks']),source_raw_audit_sha256=sha(audit_path),force_limit_eV_A=.0001,required_consecutive_force_gates=2,independent_final_static_required=True,PAW_charge_XC_cell_and_strain_definition_retained=True,source_geometry_hashes_verified=True,remote_queue_exact_bytes_verified=True,running_worker_mutation=False,precision_control_admitted=False)
    (ROOT/'results/carbonate_tensor_precision_submission_20261117.json').write_text(json.dumps(receipt,indent=2),encoding='utf-8');print(json.dumps(dict(added_tasks=48,total_tasks=len(config['tasks']),cut_eV=1150,kfine=[12,12,9])))
if __name__=='__main__':main()
