"""GPU Level1 recovery using fresh bounded relaxation processes and inherited closed scans."""
from pathlib import Path
from datetime import datetime,timezone
import hashlib,json,os,re,shutil,socket,tarfile,threading
import numpy as np
from ase.io import read
from pymatgen.io.vasp import Incar,Kpoints
from crystal_level1_contract import require_GPU_environment,gamma_mesh,static_difference
from run_bulk_pilot import run
from queue_dedicated_DFT_parity import charge_and_result
from neb_raw_identity_contract import require_same_paw,require_normal_gpu_termination
ROOT=Path('<MAIN_SERVER_ROOT>/sei_inverse_design')
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def save(p,v):
    tmp=p.with_suffix(p.suffix+'.tmp');tmp.write_text(json.dumps(v,indent=2,allow_nan=False));tmp.replace(p)

def run_profiled(folder,position,potcar,binary):
    """Observe only our own VASP descendants; do not alter runtime or affinity."""
    samples=[];stop=threading.Event()
    def sample():
        while not stop.is_set():
            pending=[os.getpid()];seen=set()
            while pending:
                pid=pending.pop()
                if pid in seen:continue
                seen.add(pid);proc=Path('/proc')/str(pid)
                try:
                    pending.extend(map(int,(proc/'task'/str(pid)/'children').read_text().split()))
                    if (proc/'cwd').resolve()!=folder.resolve() or (proc/'exe').resolve()!=binary.resolve():continue
                    text=(proc/'status').read_text();fields={}
                    for key in ['VmRSS','VmHWM','VmSize']:
                        m=re.search(r'^'+key+r':\s*([0-9]+)\s+kB',text,re.M)
                        if m:fields[key+'_KiB']=int(m[1])
                    meminfo=Path('/proc/meminfo').read_text();available=re.search(r'^MemAvailable:\s*([0-9]+)\s+kB',meminfo,re.M)
                    if available:fields['node_MemAvailable_KiB']=int(available.group(1))
                    try:
                        for line in (proc/'cgroup').read_text().splitlines():
                            _,controllers,relative=line.split(':',2)
                            if 'memory' not in controllers.split(','):continue
                            group=Path('/sys/fs/cgroup/memory')/relative.lstrip('/')
                            for filename,key in [('memory.usage_in_bytes','cgroup_memory_current_bytes'),('memory.max_usage_in_bytes','cgroup_memory_peak_bytes'),('memory.limit_in_bytes','cgroup_memory_limit_bytes')]:
                                value=(group/filename).read_text().strip()
                                if value.isdecimal():fields[key]=int(value)
                    except (OSError,ValueError):pass
                    samples.append(dict(utc=datetime.now(timezone.utc).isoformat(),pid=pid,**fields))
                    if len(samples)%4==0:save(folder/'resident_memory_samples.json',samples)
                except (OSError,ProcessLookupError,ValueError):continue
            stop.wait(5)
    worker=threading.Thread(target=sample,daemon=True);worker.start()
    try:return run(folder,position,potcar)
    finally:stop.set();worker.join();save(folder/'resident_memory_samples.json',samples)

def main():
    require_GPU_environment(os.environ);package=Path(__file__).resolve().parent;config=json.loads((package/'manifest.json').read_bytes());entry=config['source_case']
    for name,digest in config['files'].items():
        if sha(package/name)!=digest:raise ValueError('Frozen recovery input/helper differs')
    approval=json.loads(Path(os.environ['SEI_VASP_GPU_APPROVAL']).read_bytes())
    if not approval['accepted'] or approval['binary_sha256']!=config['required_GPU_binary_sha256']:raise ValueError('Recovery requires the original approved GPU backend')
    source=ROOT/config['source_work'];source_state=json.loads((source/'status.json').read_bytes())
    if source_state['stage']!=config['required_source_stage'] or source_state['Slurm_job']!=str(config['source_job']) or source_state['package_manifest_sha256']!=config['source_package_manifest_sha256']:raise ValueError('Wrong previous unaccepted source execution')
    audit=json.loads((package/'source_closed_stages_audit.json').read_bytes())
    if audit['actual_closed_static_scan_count']!=5 or audit['actual_closed_relaxation_count']!=2 or not audit['source_terminal_scheduler_state_independently_verified'] or not audit['independent_restart_seed_only'] or not audit['inherited_initial_cutoff_control']['accepted'] or not audit['inherited_initial_kpoint_control']['accepted']:raise ValueError('Closed source precision evidence is not accepted')
    for row in audit['raw_checks']:
        leaf=source/row['label']
        if sha(leaf/'vasprun.xml')!=row['XML_sha256'] or sha(leaf/'CONTCAR')!=row['CONTCAR_sha256']:raise ValueError('Actual earlier closed scan changed')
    if sha(source/'relax2/CONTCAR')!=config['original_restart_seed_CONTCAR_sha256'] or sha(source/'relax2/vasprun.xml')!=config['source_last_closed_XML_sha256']:raise ValueError('Interrupted source seed/evidence changed')
    previous=ROOT/config['previous_failed_work'];previous_state=json.loads((previous/'status.json').read_bytes())
    recovered=json.loads((package/'previous_failed_closed_chunks_audit.json').read_bytes())
    if sha(package/'previous_failed_closed_chunks_audit.json')!=config['previous_failed_closed_chunks_audit_sha256'] or previous_state['stage']!='failed_requires_review' or previous_state['Slurm_job']!=str(config['previous_failed_job']) or previous_state['package_manifest_sha256']!=config['previous_failed_package_manifest_sha256']:raise ValueError('Specific failed continuation differs')
    for proof in recovered['raw_checks']:
        leaf=previous/proof['label']
        if sha(leaf/'vasprun.xml')!=proof['XML_sha256'] or sha(leaf/'CONTCAR')!=proof['CONTCAR_sha256']:raise ValueError('Actual earlier closed chunk changed')
    if sha(previous/recovered['last_closed_label']/'CONTCAR')!=config['restart_seed_CONTCAR_sha256'] or (previous/recovered['last_closed_label']/'CONTCAR').read_bytes()!=(package/'restart_seed_POSCAR').read_bytes():raise ValueError('Restart is not latest audited closed CONTCAR')
    work=ROOT/'campaigns/sulfate_Level1_8step_isolated_GPU_v2'/entry['case']/('job_'+os.environ['SLURM_JOB_ID']);work.mkdir(parents=True,exist_ok=False)
    state=dict(stage='private_PAW_preflight',Slurm_job=os.environ['SLURM_JOB_ID'],hostname=socket.gethostname(),source=entry,previous_source_job=config['previous_failed_job'],original_source_job=config['source_job'],package_manifest_sha256=sha(package/'manifest.json'),CPU_scientific_fallback=False,DFT_property_admitted=False)
    save(work/'status.json',state);save(work/'frozen_manifest.json',config);shutil.copy2(Path(__file__),work/'executed_driver.py')
    try:
        blocks=[]
        with tarfile.open(config['PAW_archive'],'r:gz') as archive:
            for paw in entry['PAW_metadata']:
                handle=archive.extractfile(paw['species']+'/POTCAR')
                if handle is None:raise ValueError('Required private PAW absent')
                data=handle.read()
                if hashlib.sha256(data).hexdigest()!=paw['sha256']:raise ValueError('Selected private PAW changed')
                blocks.append(data)
        potcar=work/'POTCAR';potcar.write_bytes(b''.join(blocks))
        if potcar.read_bytes()!=(source/'POTCAR').read_bytes():raise ValueError('Recovery PAW differs from actual original source')
        signature=config['actual_XML_PAW_signature'];template=Incar.from_file(package/'template_INCAR');points=[]
        save(work/'provenance.json',dict(actual_PAW_sha256=sha(potcar),source_closed_stages_audit_sha256=sha(package/'source_closed_stages_audit.json'),restart_seed_CONTCAR_sha256=config['restart_seed_CONTCAR_sha256'],inherited_scans_recomputed=False,memory_growth_root_cause_proven=False))
        def point(label,position,cut,mesh,relax):
            leaf=work/label;leaf.mkdir();inc=Incar(dict(template));inc.update(ENCUT=cut,IBRION=2 if relax else -1,ISIF=3 if relax else 2,NSW=config['ionic_steps_per_process'] if relax else 0)
            inc.write_file(leaf/'INCAR');Kpoints.gamma_automatic(mesh).write_file(leaf/'KPOINTS');state.update(stage='actual_GPU_'+label);save(work/'status.json',state)
            values=run_profiled(leaf,position,potcar,Path(approval['binary']))
            require_normal_gpu_termination((leaf/'OUTCAR').read_bytes(),(leaf/'vasp.stdout').read_bytes());require_same_paw((leaf/'vasprun.xml').read_bytes(),signature)
            q=charge_and_result(leaf)
            if q['charge_e']!=0 or q['NELECT']!=entry['NELECT'] or len(q['forces_eV_A'])!=entry['atoms'] or not np.isfinite(q['forces_eV_A']).all():raise ValueError('Actual recovery neutral model/force differs')
            values.update(label=label,ENCUT_eV=cut,kmesh=mesh,XML_sha256=sha(leaf/'vasprun.xml'),CONTCAR_sha256=sha(leaf/'CONTCAR'),POSCAR_sha256=sha(leaf/'POSCAR'),INCAR_sha256=sha(leaf/'INCAR'))
            memory=json.loads((leaf/'resident_memory_samples.json').read_bytes());values['maximum_sampled_resident_KiB']=max((s.get('VmRSS_KiB',0) for s in memory),default=0)
            points.append(values);save(work/'partial_result.json',dict(points=points));return values,leaf/'CONTCAR'
        position=package/'restart_seed_POSCAR';cut=config['unchanged_cutoff_eV'];mesh=config['selected_kmesh'];consecutive=0;relaxed=False
        for index in range(config['maximum_relaxation_processes']):
            row,position=point('relax_chunk_'+str(index+1).zfill(2),position,cut,mesh,True)
            passed=row['max_force_eV_A']<=.005 and float(abs(np.asarray(row['stress_GPa'])).max())<=.05
            consecutive=consecutive+1 if passed else 0
            if consecutive>=2:relaxed=True;break
        if not relaxed:
            state.update(stage='requires_further_parent_relaxation',closed_chunks=len(points));save(work/'status.json',state);return
        parent_stage=row['label'];atoms=read(position,format='vasp');mesh=[max(a,b) for a,b in zip(mesh,gamma_mesh(atoms.cell.array,.16))]
        reference,_=point('final_static',position,cut,mesh,False);high,_=point('final_cutoff_control',position,cut+100,mesh,False)
        fine=[max(a+1,b) for a,b in zip(mesh,gamma_mesh(atoms.cell.array,.128))];dense,_=point('final_kpoint_control',position,cut,fine,False)
        controls=dict(cutoff=static_difference(reference,high,entry['atoms']),kpoint=static_difference(reference,dense,entry['atoms']))
        parent_pass=reference['max_force_eV_A']<=.005 and float(abs(np.asarray(reference['stress_GPa'])).max())<=.05;passed=parent_pass and all(v['accepted'] for v in controls.values())
        save(work/'result.json',dict(source=entry,points=points,inherited_initial_controls=dict(cutoff=audit['inherited_initial_cutoff_control'],kpoint=audit['inherited_initial_kpoint_control']),actual_final_parent_stage=parent_stage,final_controls=controls,parent_QA_passed=parent_pass,provisional_parent_and_controls_passed=passed,requires_independent_raw_audit=True,earlier_source_scans_recomputed=False,elastic_tensor=None,ionic_conductivity_S_cm=None,formation_energy_eV_atom=None,full_phonon_stability_verified=False,DFT_property_admitted=False))
        state.update(stage='closed_parent_requires_independent_raw_audit' if passed else 'closed_parent_requires_numerical_review');save(work/'status.json',state)
    except Exception as exc:state.update(stage='failed_requires_review',error=str(exc));save(work/'status.json',state);raise

if __name__=='__main__':main()
