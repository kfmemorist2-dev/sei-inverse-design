"""Queue one ideal-beta vacancy SCF after the core endpoint refinement.

A user cgroup caps this canary at40GiB; it cannot consume the oxide NEB's
remaining host RAM. No charged convergence or endpoint minimum is admitted.
"""
from pathlib import Path
import hashlib,json,subprocess,shlex
from pymatgen.io.vasp import Incar

ROOT=Path(__file__).resolve().parents[1]
def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    source=ROOT/'deployment/polymorph_vacancy_endpoints_v1';manifest=json.loads((source/'manifest.json').read_text());audit=json.loads((ROOT/'results/polymorph_vacancy_inputs_audit_v1/analysis.json').read_text())
    if sha(source/'manifest.json')!=audit['manifest_sha256'] or not audit['all_geometric_inputs_accepted']:raise ValueError('Prepared geometric source differs')
    case=next(r for r in manifest['cases'] if r['case']=='beta_Li3N_ideal_class0');phase=next(r for r in manifest['phases'] if r['phase']=='beta_Li3N_ideal');folder=source/case['case']
    out=ROOT/'deployment/beta_Li3N_charged_capacity_v1';out.mkdir(exist_ok=False);leaf=out/'initial_static';leaf.mkdir()
    for name in ['POSCAR','INCAR','KPOINTS']:
        p=folder/'initial'/name
        if sha(p)!=case['files']['initial/'+name]:raise ValueError('Canonical initial source differs')
        (leaf/name).write_bytes(p.read_bytes())
    if sha(folder/'perfect_reference_POSCAR')!=case['files']['perfect_reference_POSCAR']:raise ValueError('Perfect reference differs')
    (out/'perfect_reference_POSCAR').write_bytes((folder/'perfect_reference_POSCAR').read_bytes())
    incar=Incar.from_file(leaf/'INCAR');incar.update(IBRION=-1,NSW=0,EDIFF=1e-8,LWAVE=False,LCHARG=False,NCORE=1,NPAR=1,KPAR=1);incar.write_file(leaf/'INCAR')
    if incar['NELECT']!=110 or incar['ENCUT']!=1050:raise ValueError('Unexpected charged canary state')
    cross=json.loads((ROOT/'deployment/Li3N_cross_orbit_NEB_P40_v1/manifest.json').read_text())
    metadata=dict(case=out.name,phase='beta_Li3N_ideal',atoms=31,charge_e=-1,NELECT=110,expected_paw_valence={'Li':3,'N':5},ENCUT_eV=1050,kmesh=phase['defect_kmesh'],
                  original_polymorph_manifest_sha256=sha(source/'manifest.json'),source_case=case['case'],source_initial_POSCAR_sha256=case['files']['initial/POSCAR'],
                  source_neutral_parent_CONTCAR_sha256=phase['parent_CONTCAR_sha256'],ideal_full_occupancy_reference=True,experimental_partial_occupancy_model=False,
                  charged_cut_k_convergence_verified=False,relaxed_charged_endpoint_verified=False,defect_size_convergence=False,ionic_conductivity_S_cm=None,
                  memory_hard_limit_GiB=40,scope='One charged static capacity/SCF pilot at the independently prepared ideal beta reference; no inherited alpha transport or experimental partial-site labels')
    config=dict(metadata=metadata,records=[dict(endpoint='initial_static',folder='initial_static',NELECT=110)],calculation_kind='static_path_convergence',PAW_source_kind='private_supplement',private_PAW_source='combined/Li_sv_N/POTCAR',expected_PAW_sha256=cross['PAW_sha256'],
                production_transport_admitted=False,training_admitted=False,files={p.relative_to(out).as_posix():sha(p) for p in out.rglob('*') if p.is_file()})
    (out/'manifest.json').write_text(json.dumps(config,indent=2),encoding='utf-8')
    host='aiuser@<GPU_NODE_P40>';remote='<P40_ROOT>/sei_inverse_design';job='beta_Li3N_charged_capacity_P40_v1_20261107';alias='queue_beta_Li3N_charged_capacity_v1.py';unit='sei-beta-charged-capacity-v1'
    preflight=subprocess.check_output(['ssh','-o','BatchMode=yes',host,f'test ! -e {remote}/deployment/{out.name} && test ! -e {remote}/queue/{job} && test ! -e {remote}/scripts/{alias} && squeue -h -o "%i %u %T %j"'],text=True)
    if preflight.strip():raise ValueError('Other-task Slurm assignment requires inspection')
    subprocess.run(['scp','-o','BatchMode=yes','-r',str(out),host+':'+remote+'/deployment/'],check=True)
    worker=ROOT/'scripts/queue_dedicated_charged_endpoints.py';subprocess.run(['scp','-o','BatchMode=yes',str(worker),host+':'+remote+'/scripts/'+alias],check=True)
    argv=['systemd-run','--user','--quiet','--unit='+unit,'--property=MemoryMax=40G','--property=MemorySwapMax=0','--property=OOMPolicy=stop','--property=KillMode=control-group','--property=WorkingDirectory='+remote,
          remote+'/runtime/p40_CPU_portable_v1_20261105/bin/python',remote+'/scripts/'+alias,'--project',remote,'--job',job,'--package',out.name,'--host-kind','p40','--gpu','1']
    subprocess.run(['ssh','-o','BatchMode=yes',host,shlex.join(argv)],check=True,timeout=20)
    evidence=subprocess.check_output(['ssh','-o','BatchMode=yes',host,'systemctl --user show '+unit+' -p ActiveState -p MainPID -p ControlGroup -p MemoryMax -p MemorySwapMax -p OOMPolicy'],text=True)
    properties=dict(line.split('=',1) for line in evidence.splitlines() if '=' in line)
    if properties.get('MemoryMax')!=str(40*1024**3) or properties.get('MemorySwapMax')!='0':raise ValueError('Hard memory envelope was not established')
    actual_limit=subprocess.check_output(['ssh','-o','BatchMode=yes',host,'cat /sys/fs/cgroup'+properties['ControlGroup']+'/memory.max'],text=True).strip()
    if actual_limit!=str(40*1024**3):raise ValueError('Kernel cgroup memory limit differs')
    receipt=dict(job=job,GPU=1,unit=unit,source_package_manifest_sha256=sha(out/'manifest.json'),worker_sha256=sha(worker),hard_memory_limit_bytes=40*1024**3,kernel_memory_max=actual_limit,unit_properties=properties,
                 waits_for_core_Li3N_endpoint_refinement_GPU1_lock=True,new_SCF_calls=1,CPU_scientific_fallback=False,charged_endpoint_admitted=False)
    (ROOT/'results/beta_Li3N_charged_capacity_submission.json').write_text(json.dumps(receipt,indent=2),encoding='utf-8');print(json.dumps(receipt))


if __name__=='__main__':main()
