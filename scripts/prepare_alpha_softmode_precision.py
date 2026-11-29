"""Actual GPU frozen-displacement precision controls for the shallow nitride soft mode."""
from pathlib import Path
import hashlib
import json
import math
import shutil
import subprocess
from pymatgen.io.vasp import Incar,Kpoints
ROOT=Path(__file__).resolve().parents[1]
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def main():
    report_path=ROOT/'results/alpha_softmode_GPU_v1_analysis/report.json';report=json.loads(report_path.read_text())
    source=ROOT/'deployment/alpha_Li3N_softmode_GPU_v1';config=json.loads((source/'manifest.json').read_text())
    receipt=json.loads((ROOT/'results/alpha_softmode_GPU_v1_submission.json').read_text())
    if not report['raw_scan_audit_passed'] or report['failures'] or sha(source/'manifest.json')!=receipt['manifest_sha256']:raise ValueError('Original actual scan not admitted')
    if sha(ROOT/'results/alpha_softmode_GPU_v1_analysis/executed_analyzer.py')!=receipt['analyzer_sha256']:raise ValueError('Executed scan audit differs')
    for name,digest in config['files'].items():
        if sha(source/name)!=digest:raise ValueError('Original immutable scan input differs')
    pair=next(r for r in report['pairs'] if r['amplitude_A']==.03)
    if not pair['energy_central_curvature_eV_A2']<0 or not pair['force_central_curvature_eV_A2']<0:raise ValueError('No corroborated outward reference direction')
    source_incar=Incar.from_file(source/'INCAR');lines=(source/'KPOINTS').read_text().splitlines();mesh=[int(v) for v in lines[3].split()]
    fine=[math.ceil(v*1.3) for v in mesh];cut=int(source_incar['ENCUT'])
    package=ROOT/'deployment/alpha_Li3N_softmode_precision_v1';package.mkdir(exist_ok=False);records=[]
    for setting,encut,kmesh in [('reference',cut,mesh),('cutoff',cut+200,mesh),('kfine',cut,fine),('joint',cut+200,fine)]:
        for label,index,amplitude in [('center',0,0.),('minus',3,-.03),('plus',4,.03)]:
            folder=package/(setting+'_'+label);folder.mkdir();shutil.copy2(source/f'point_{index:02d}_POSCAR',folder/'POSCAR')
            incar=source_incar.copy();incar['ENCUT']=encut;incar.write_file(folder/'INCAR');Kpoints.gamma_automatic(kmesh).write_file(folder/'KPOINTS')
            records.append(dict(endpoint=folder.name,folder=folder.name,setting=setting,amplitude_A=amplitude,source_scan_index=index,NELECT=14,ENCUT_eV=encut,kmesh=kmesh))
    for p in package.rglob('*'):
        if p.is_file():p.write_bytes(p.read_bytes().replace(b'\r\n',b'\n'))
    metadata=dict(case=package.name,phase='alpha_Li3N',atoms=4,charge_e=0,NELECT=14,expected_paw_valence={'Li':3,'N':5},
        source_scan_report_sha256=sha(report_path),source_package_manifest_sha256=sha(source/'manifest.json'),
        source_amplitude_A=.03,direction_max_atom_normalized=config['direction_max_atom_normalized'],
        reference_energy_curvature_eV_A2=pair['energy_central_curvature_eV_A2'],reference_force_curvature_eV_A2=pair['force_central_curvature_eV_A2'],
        curvature_relative_limit=.10,curvature_absolute_limit_eV_A2=.02,energy_odd_component_limit_eV=2e-6,
        source_parent_scope='strict original alpha neutral4atom cell; not beta or the31atom charged transport model',
        limitation='Frozen center/+/-0.03A curvature precision, including fresh backend reference and joint stronger settings. Not a new relaxed phase, full phonon stability, finite-temperature stability, or transport label.')
    actual_PAW=json.loads((ROOT/'results/frozen_barrier_raw_audits/20261106T000859Z/Li3N_refined_chain_frozen_checks_v2/analysis.json').read_text())['actual_PAW_sha256']
    frozen=dict(metadata=metadata,records=records,calculation_kind='static_path_convergence',PAW_source_kind='private_supplement',
        private_PAW_source='combined/Li_sv_N/POTCAR',expected_PAW_sha256=actual_PAW,force_acceptance_eV_A=.005,
        production_transport_admitted=False,files={str(p.relative_to(package)).replace('\\','/'):sha(p) for p in package.rglob('*') if p.is_file()})
    (package/'manifest.json').write_text(json.dumps(frozen,indent=2))
    host='compute@<GPU_NODE_V100>';remote='<V100_ROOT>/sei_inverse_design';options=['-i',str(Path.home()/'.ssh/id_ed25519_v100_cluster'),'-o','IdentitiesOnly=yes','-o','BatchMode=yes']
    subprocess.run(['scp',*options,'-r',str(package),host+':'+remote+'/deployment/'],check=True)
    alias=remote+'/scripts/queue_alpha_softmode_precision_v1.py';subprocess.run(['scp',*options,str(ROOT/'scripts/queue_dedicated_charged_endpoints.py'),host+':'+alias],check=True)
    job='alpha_Li3N_softmode_precision_V100_v1_20261106'
    command=(f'cd {remote} || exit 2\n'+f'if test -e queue/{job}; then cat queue/{job}/status.json; exit 0; fi\n'+
        f'nohup runtime/v100_portable_v1_20261105/bin/python {alias} --project {remote} --job {job} --package {package.name} --gpu 0 --host-kind v100 > queue/{job}.launcher.log 2>&1 < /dev/null &\n')
    observation=subprocess.run(['ssh',*options,host,command],capture_output=True,text=True,check=True,timeout=20)
    (ROOT/'results/alpha_softmode_precision_submission_v1.json').write_text(json.dumps(dict(job=job,GPU=0,calls=12,manifest_sha256=sha(package/'manifest.json'),
        worker_sha256=sha(ROOT/'scripts/queue_dedicated_charged_endpoints.py'),phase='alpha_Li3N',CPU_fallback=False,health_gate='3 healthy60s samples before launch',observation=observation.stdout),indent=2))
    print(json.dumps(dict(job=job,calls=12,reference_cutoff_eV=cut,strong_cutoff_eV=cut+200,reference_kmesh=mesh,strong_kmesh=fine)))

if __name__=='__main__':main()
