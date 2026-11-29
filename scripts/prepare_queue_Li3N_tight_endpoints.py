"""Tighten endpoint minima separately from the fixed-endpoint CI sensitivity run."""
from pathlib import Path
import hashlib
import json
import shutil
import subprocess
from pymatgen.io.vasp import Incar
from pymatgen.core import Structure
from audit_vacancy_endpoints import identify_vacancy

ROOT=Path(__file__).resolve().parents[1]


def main():
    source=ROOT/'results/charged_endpoint_pair_audit_v1/Li3N_VLi_minus1'
    audit=json.loads((source/'audit.json').read_text());metadata=audit['metadata'].copy()
    if not audit['ready_for_pilot_NEB']:raise ValueError('Source endpoint audit rejected')
    inputs=ROOT/'campaigns/transport_endpoints_v2/Li3N_VLi_minus1'
    package=ROOT/'deployment/Li3N_basal_tight_endpoints_v1';package.mkdir(exist_ok=False)
    shutil.copy2(inputs/'perfect_reference_POSCAR',package/'perfect_reference_POSCAR')
    reference=Structure.from_file(package/'perfect_reference_POSCAR');records=[]
    for label,key in [('initial','vacancy_site_in_perfect'),('final','final_vacancy_site_in_perfect')]:
        record=audit['endpoints'][label];original=source/label/'CONTCAR'
        if hashlib.sha256(original.read_bytes()).hexdigest()!=record['CONTCAR_sha256']:raise ValueError('Audited endpoint changed')
        folder=package/label;folder.mkdir();shutil.copy2(original,folder/'POSCAR')
        check=identify_vacancy(reference,Structure.from_file(folder/'POSCAR'))
        if check['vacancy_site_in_pristine']!=metadata[key]:raise ValueError('Input vacancy identity changed')
        incar=Incar.from_file(inputs/label/'INCAR');incar.update(EDIFF=1e-8,EDIFFG=-.003,NSW=220,NCORE=1,NPAR=1,KPAR=1)
        incar.write_file(folder/'INCAR');shutil.copy2(inputs/label/'KPOINTS',folder/'KPOINTS')
        records.append(dict(endpoint=label,folder=label,NELECT=110,parent_endpoint_energy_eV=record.get('energy_eV'),input_identity=check))
    for path in package.rglob('*'):
        if path.is_file():path.write_bytes(path.read_bytes().replace(b'\r\n',b'\n'))
    metadata.update(case=package.name,source_endpoint_audit_sha256=hashlib.sha256((source/'audit.json').read_bytes()).hexdigest(),
        force_target_eV_A=.003,force_acceptance_eV_A=.005,
        scope='Endpoint minimum refinement for about 10.6meV basal barrier; no new NEB or conductivity')
    config=dict(metadata=metadata,records=records,calculation_kind='endpoint_relaxation',
        PAW_source_kind='private_supplement',private_PAW_source='combined/Li_sv_N/POTCAR',
        force_acceptance_eV_A=.005,production_transport_admitted=False,
        files={str(p.relative_to(package)).replace('\\','/'):hashlib.sha256(p.read_bytes()).hexdigest() for p in package.rglob('*') if p.is_file()})
    (package/'manifest.json').write_text(json.dumps(config,indent=2))
    host='aiuser@<GPU_NODE_P40>';root='<P40_ROOT>/sei_inverse_design'
    subprocess.run(['scp','-o','BatchMode=yes','-r',str(package),host+':'+root+'/deployment/'],check=True)
    alias=root+'/scripts/queue_Li3N_tight_endpoints_v1.py'
    subprocess.run(['scp','-o','BatchMode=yes',str(ROOT/'scripts/queue_dedicated_charged_endpoints.py'),host+':'+alias],check=True)
    job='Li3N_basal_tight_endpoints_P40_v1_20261105'
    command=(f'cd {root} || exit 2\n'+f'if test -e queue/{job}; then cat queue/{job}/status.json; exit 0; fi\n'+
        f'nohup runtime/p40_CPU_portable_v1_20261105/bin/python {alias} --project {root} --job {job} --package {package.name} '
        f'--host-kind p40 --gpu 0 > queue/{job}.launcher.log 2>&1 < /dev/null &\n')
    result=subprocess.run(['ssh','-o','BatchMode=yes',host,command],check=True,capture_output=True,text=True,timeout=20)
    (ROOT/'results/Li3N_tight_endpoints_submission.json').write_text(json.dumps(dict(job=job,GPU=0,waiting_behind_Li2O_endpoints=True,
        package_manifest_sha256=hashlib.sha256((package/'manifest.json').read_bytes()).hexdigest(),observation=result.stdout),indent=2))
    print('Queued two tighter endpoint minima; the CI continuation retains its original endpoints')


if __name__=='__main__':main()
