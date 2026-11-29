"""Admit both actual Li2O endpoints before queuing an independent CI-NEB pilot."""
from pathlib import Path
import hashlib
import json
import subprocess
import tempfile
import zipfile
import numpy as np
from ase.io import read
from ase.geometry import find_mic

ROOT=Path(__file__).resolve().parents[1]
JOB='Li2O_charged_endpoints_P40_v2_20261105'


def main():
    sources={'initial':ROOT/'results/dedicated_endpoint_audits/20261105T095921Z'/JOB,
             'final':ROOT/'results/dedicated_endpoint_audits/20261105T100831Z'/JOB}
    package=ROOT/'deployment/Li2O_charged_NEB_P40_v1';package.mkdir(exist_ok=False)
    endpoints={};energies=[];provenances=[];geometries=[]
    for label,source in sources.items():
        audit=json.loads((source/'audit.json').read_text())
        accepted=audit.get('endpoint_accepted',audit.get('accepted_initial_endpoint',False))
        if not accepted:raise ValueError('Actual endpoint audit rejected')
        row=next(r for r in json.loads((source/'partial_result.json').read_text())['results'] if r['endpoint']==label)
        provenance=json.loads((source/'provenance.json').read_text());provenances.append(provenance)
        folder=package/label;folder.mkdir()
        with zipfile.ZipFile(source/(label+'_raw.zip')) as z:
            for name,key in [('CONTCAR','CONTCAR_sha256'),('vasprun.xml','XML_sha256')]:
                payload=z.read(name)
                if hashlib.sha256(payload).hexdigest()!=row[key]:raise ValueError('Actual output differs from report')
                (folder/name).write_bytes(payload)
        atoms=read(folder/'vasprun.xml',format='vasp-xml');contcar=read(folder/'CONTCAR',format='vasp')
        _,distance=find_mic(atoms.positions-contcar.positions,atoms.cell,pbc=True)
        if max(distance)>1e-6 or not np.allclose(atoms.cell.array,contcar.cell.array,atol=1e-7,rtol=0):
            raise ValueError('Actual force geometry and CONTCAR differ')
        if atoms.get_chemical_symbols()!=contcar.get_chemical_symbols() or len(atoms)!=23:
            raise ValueError('Actual atom identities differ')
        geometries.append(atoms);energies.append(float(atoms.get_potential_energy()))
        endpoints[label]=dict(endpoint_accepted=True,CONTCAR_sha256=row['CONTCAR_sha256'],XML_sha256=row['XML_sha256'],
            actual_vacancy=audit['actual_vacancy_audit'],max_force_eV_A=audit['max_force_eV_A'],
            source_audit_sha256=hashlib.sha256((source/'audit.json').read_bytes()).hexdigest())
    if not np.allclose(geometries[0].cell.array,geometries[1].cell.array,atol=1e-7,rtol=0):raise ValueError('Endpoint cells differ')
    if provenances[0]['PAW_sha256']!=provenances[1]['PAW_sha256']:raise ValueError('Endpoint PAW differs')
    meta=provenances[0]['package']['metadata']
    if meta!=provenances[1]['package']['metadata'] or meta['NELECT']!=94 or meta['charge_e']!=-1:
        raise ValueError('Endpoint physical contracts differ')
    if endpoints['initial']['actual_vacancy']['vacancy_site_in_pristine']==endpoints['final']['actual_vacancy']['vacancy_site_in_pristine']:
        raise ValueError('Vacancy endpoints collapsed')
    gap=abs(energies[1]-energies[0])
    if gap>.001:raise ValueError('Symmetry-equivalent pilot endpoint energies require review')
    audit=dict(ready_for_pilot_NEB=True,metadata=meta,endpoints=endpoints,endpoint_energy_difference_eV=gap,
        quantum_geometry_identity_verified=True,production_transport_admitted=False)
    (package/'audit.json').write_text(json.dumps(audit,indent=2))
    manifest=dict(case='Li2O_VLi_minus1',metadata=meta,source_pending_hold_required=False,
        PAW_sha256=provenances[0]['PAW_sha256'],intermediate_images=5,
        scientific_scope='Single 23atom Li2O qminus1 bulk-vacancy path; not size/charge/network-validated conductivity',
        files={str(p.relative_to(package)).replace('\\','/'):hashlib.sha256(p.read_bytes()).hexdigest() for p in package.rglob('*') if p.is_file()})
    (package/'manifest.json').write_text(json.dumps(manifest,indent=2))
    host='aiuser@<GPU_NODE_P40>';root='<P40_ROOT>/sei_inverse_design';job='Li2O_charged_NEB_P40_v1_20261105'
    subprocess.run(['scp','-o','BatchMode=yes','-r',str(package),host+':'+root+'/deployment/'],check=True)
    alias=root+'/scripts/queue_Li2O_charged_NEB_v1.py'
    subprocess.run(['scp','-o','BatchMode=yes',str(ROOT/'scripts/queue_dedicated_pair_NEB_v2.py'),host+':'+alias],check=True)
    command=(f'cd {root} || exit 2\n'+f'if test -e queue/{job}; then cat queue/{job}/status.json; exit 0; fi\n'+
        f'nohup runtime/p40_CPU_portable_v1_20261105/bin/python {alias} --project {root} --job {job} --package {package.name} '
        f'--gpu 0 > queue/{job}.launcher.log 2>&1 < /dev/null &\n')
    result=subprocess.run(['ssh','-o','BatchMode=yes',host,command],check=True,capture_output=True,text=True,timeout=20)
    (ROOT/'results/Li2O_NEB_submission.json').write_text(json.dumps(dict(job=job,GPU=0,
        package_manifest_sha256=hashlib.sha256((package/'manifest.json').read_bytes()).hexdigest(),
        pair_audit=audit,observation=result.stdout),indent=2))
    print(json.dumps(dict(job=job,endpoint_energy_difference_eV=gap,endpoint_forces=[endpoints[k]['max_force_eV_A'] for k in ['initial','final']])))


if __name__=='__main__':main()
