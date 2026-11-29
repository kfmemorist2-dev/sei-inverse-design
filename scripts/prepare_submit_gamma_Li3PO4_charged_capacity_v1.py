from pathlib import Path
import hashlib,json,shlex,subprocess
from pymatgen.io.vasp import Incar
root=Path.cwd()
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
host='compute@<GPU_NODE_V100>'
remote='<V100_ROOT>/sei_inverse_design'
job='gamma_Li3PO4_charged_capacity_V100_v1_20261109'
unit='sei-gamma-charged-capacity-v1'
opts=['-i',str(Path.home()/'.ssh/id_ed25519_v100_cluster'),'-o','IdentitiesOnly=yes','-o','BatchMode=yes','-o','ConnectTimeout=10']
def ssh(command):return subprocess.check_output(['ssh',*opts,host,command],text=True,timeout=25)
original=root/'deployment/polymorph_vacancy_endpoints_v1'
manifest=json.loads((original/'manifest.json').read_bytes())
audit_path=root/'results/polymorph_vacancy_inputs_audit_v1/analysis.json'
audit=json.loads(audit_path.read_bytes())
assert audit['manifest_sha256']==sha(original/'manifest.json') and audit['all_geometric_inputs_accepted']
case=next(c for c in manifest['cases'] if c['case']=='gamma_Li3PO4_class0')
phase=next(c for c in manifest['phases'] if c['phase']=='gamma_Li3PO4')
elastic=json.loads((root/'results/gamma_refined_all12_actual_raw_audit_v1.json').read_bytes())
parent=root/'deployment/gamma_normal_force_refinement_GPU_v1'
parent_config=json.loads((parent/'manifest.json').read_bytes())
assert elastic['elastic_properties_admitted'] and elastic['package_manifest_sha256']==sha(parent/'manifest.json')
assert phase['parent_CONTCAR_sha256']==parent_config['baseline_CONTCAR_sha256']
paw={p['PAW_sha256'] for p in elastic['refined_raw_evidence']}
assert len(paw)==1
components=[dict(file='potpaw_PBE/'+m['species']+'/POTCAR',sha256=m['sha256']) for m in parent_config['expected_PAW_metadata']]
paw_root=remote+'/runtime/private_PAW_supplement_v1'
remote_paw=ssh('sha256sum '+shlex.join([paw_root+'/'+c['file'] for c in components]))
assert [line.split()[0] for line in remote_paw.splitlines()]==[c['sha256'] for c in components]
combined=ssh('cat '+shlex.join([paw_root+'/'+c['file'] for c in components])+' | sha256sum').split()[0]
assert combined==next(iter(paw))
out=root/'deployment/gamma_Li3PO4_charged_capacity_GPU_v1'
leaf=out/'initial_static'
leaf.mkdir(parents=True)
source=original/case['case']
for name in ('POSCAR','INCAR','KPOINTS','perfect_reference_POSCAR'):
 key=name if name=='perfect_reference_POSCAR' else 'initial/'+name
 p=source/key
 assert sha(p)==case['files'][key]
 (out/key if name=='perfect_reference_POSCAR' else leaf/name).write_bytes(p.read_bytes())
incar=Incar.from_file(leaf/'INCAR')
incar.update(IBRION=-1,NSW=0,ISTART=0,ICHARG=2,LWAVE=False,LCHARG=False)
assert incar['NELECT']==606 and incar['ENCUT']==1050 and incar['EDIFF']==1e-8
(leaf/'INCAR').write_bytes(incar.get_str().encode())
alias='queue_gamma_Li3PO4_charged_capacity_v1.py'
worker=root/'deployment/Li2S_size_remaining_v2/queue_Li2S_size_remaining_v2.py'
(out/alias).write_bytes(worker.read_bytes())
metadata=dict(case=out.name,phase='gamma_Li3PO4',atoms=127,charge_e=-1,NELECT=606,expected_paw_valence={'Li':3,'P':5,'O':6},
 ENCUT_eV=1050,kmesh=phase['defect_kmesh'],source_case=case['case'],original_polymorph_manifest_sha256=sha(original/'manifest.json'),
 original_input_audit_sha256=sha(audit_path),source_neutral_parent_CONTCAR_sha256=phase['parent_CONTCAR_sha256'],
 source_initial_POSCAR_sha256=case['files']['initial/POSCAR'],memory_hard_limit_GiB=10,endpoint_relaxed=False,production_transport_admitted=False)
config=dict(metadata=metadata,records=[dict(endpoint='initial_static',folder='initial_static',NELECT=606)],
 calculation_kind='static_path_convergence',PAW_source_kind='private_supplement_components',private_PAW_components=components,
 expected_PAW_sha256=combined,required_GPU_binary_sha256='43aff5967f03503e0ad38fc52fc92ad97f09bad8d1ad4fbb4e4246b8e46fcce2',
 production_transport_admitted=False,training_admitted=False,files={p.relative_to(out).as_posix():sha(p) for p in out.rglob('*') if p.is_file()})
(out/'manifest.json').write_text(json.dumps(config,indent=2))
ssh(f'test ! -e {remote}/deployment/{out.name} && test ! -e {remote}/queue/{job}')
gpu=ssh('/usr/lib/wsl/lib/nvidia-smi -i 2 --query-gpu=memory.used --format=csv,noheader,nounits').strip()
assert int(gpu)<=256
subprocess.run(['scp',*opts,'-q','-r',str(out),host+':'+remote+'/deployment/'],check=True)
argv=['systemd-run','--user','--quiet','--unit='+unit,'--property=MemoryMax=10G','--property=MemorySwapMax=0',
 '--property=OOMPolicy=stop','--property=KillMode=control-group','--property=WorkingDirectory='+remote,
 remote+'/runtime/v100_portable_v1_20261105/bin/python',remote+'/deployment/'+out.name+'/'+alias,
 '--project',remote,'--job',job,'--package',out.name,'--host-kind','v100','--gpu','2']
ssh(shlex.join(argv))
receipt_path=root/'results/gamma_Li3PO4_charged_capacity_submission_v1.json'
receipt=dict(job=job,GPU=2,unit=unit,package_manifest_sha256=sha(out/'manifest.json'),worker_sha256=sha(out/alias),
 hard_memory_limit_bytes=10*1024**3,new_SCF_calls=1,CPU_fallback=False,endpoint_admitted=False)
receipt_path.write_text(json.dumps(receipt,indent=2))
properties=dict(line.split('=',1) for line in ssh('systemctl --user show '+unit+' -p ActiveState -p MainPID -p ControlGroup -p MemoryMax -p MemorySwapMax').splitlines())
kernel=ssh('cat /sys/fs/cgroup'+properties['ControlGroup']+'/memory.max').strip()
receipt.update(unit_properties=properties,kernel_memory_max=kernel)
receipt_path.write_text(json.dumps(receipt,indent=2))
assert kernel==str(receipt['hard_memory_limit_bytes']) and properties['MemorySwapMax']=='0'
print(json.dumps(receipt))
