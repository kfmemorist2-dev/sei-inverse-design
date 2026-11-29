"""Admit strict same-orbit direct vertical endpoints as a separate GPU NEB pilot."""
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
SOURCE='Li3N_direct_vertical_endpoints_V100_v1_20261105'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    stamps={'initial':'20261105T175500Z','final':'20261105T224854Z'}
    package=ROOT/'deployment/Li3N_direct_vertical_NEB_P40_v1';package.mkdir(exist_ok=True)
    if any(package.iterdir()):raise ValueError('Output package already populated; preserve it')
    rows={};provenances=[];atoms_pair=[];energies=[]
    for label,stamp in stamps.items():
        source=ROOT/'results/dedicated_endpoint_audits'/stamp/SOURCE
        audit=json.loads((source/'audit.json').read_text())
        if not audit.get('endpoint_accepted',audit.get('accepted_initial_endpoint',False)):
            raise ValueError('Actual endpoint audit failed')
        provenance=json.loads((source/'provenance.json').read_text());provenances.append(provenance)
        native=next(r for r in json.loads((source/'partial_result.json').read_text())['results'] if r['endpoint']==label)
        folder=package/label;folder.mkdir()
        with zipfile.ZipFile(source/(label+'_raw.zip')) as z:
            for name,key in [('CONTCAR','CONTCAR_sha256'),('vasprun.xml','XML_sha256')]:
                payload=z.read(name)
                if hashlib.sha256(payload).hexdigest()!=native[key]:raise ValueError('Actual output changed')
                (folder/name).write_bytes(payload)
        atoms=read(folder/'vasprun.xml',format='vasp-xml');contcar=read(folder/'CONTCAR',format='vasp')
        _,distance=find_mic(atoms.positions-contcar.positions,atoms.cell,pbc=True)
        if max(distance)>1e-6 or not np.allclose(atoms.cell.array,contcar.cell.array,atol=1e-7,rtol=0):raise ValueError('Force geometry differs')
        if len(atoms)!=31 or atoms.get_chemical_symbols()!=contcar.get_chemical_symbols():raise ValueError('Atomic identity differs')
        if audit['charge_e']!=-1 or audit['NELECT']!=110 or audit['max_force_eV_A']>.005:raise ValueError('Charge/force differs')
        energy=float(atoms.get_potential_energy())
        if abs(energy-audit['energy_eV'])>1e-7:raise ValueError('Energy differs')
        atoms_pair.append(atoms);energies.append(energy)
        rows[label]=dict(endpoint_accepted=True,CONTCAR_sha256=native['CONTCAR_sha256'],XML_sha256=native['XML_sha256'],
            actual_vacancy=audit['actual_vacancy_audit'],max_force_eV_A=audit['max_force_eV_A'],
            source_audit_sha256=sha(source/'audit.json'))
    meta=provenances[0]['package']['metadata']
    if meta!=provenances[1]['package']['metadata'] or provenances[0]['PAW_sha256']!=provenances[1]['PAW_sha256']:raise ValueError('Pair physical contracts differ')
    if not np.allclose(atoms_pair[0].cell.array,atoms_pair[1].cell.array,atol=1e-7,rtol=0):raise ValueError('Pair cells differ')
    if atoms_pair[0].get_chemical_symbols()!=atoms_pair[1].get_chemical_symbols():raise ValueError('Pair atom order differs')
    if not meta['same_symmetry_orbit']:raise ValueError('Expected same-orbit direct vertical pair')
    for label,key in [('initial','vacancy_site_in_perfect'),('final','final_vacancy_site_in_perfect')]:
        if rows[label]['actual_vacancy']['vacancy_site_in_pristine']!=meta[key]:raise ValueError('Vacancy identity changed')
    delta=energies[1]-energies[0]
    if abs(delta)>.0005:raise ValueError('Equivalent strict endpoints differ by more than0.5meV')
    audit=dict(ready_for_pilot_NEB=True,metadata=meta,endpoints=rows,endpoint_energies_eV=energies,
        signed_final_minus_initial_eV=delta,equal_endpoint_energies_required=True,endpoint_equality_tolerance_eV=.0005,periodic_winding_from_final_NEB_verified=False,
        barrier_convention='Forward and reverse use their own endpoint. Efinal-Einitial is a site-energy difference, not the migration barrier.',
        quantum_geometry_identity_verified=True,production_transport_admitted=False)
    (package/'audit.json').write_text(json.dumps(audit,indent=2))
    manifest=dict(case='alpha_Li3N_direct_basal_vertical_VLi_minus1',metadata=meta,source_pending_hold_required=False,
        PAW_sha256=provenances[0]['PAW_sha256'],intermediate_images=5,
        scientific_scope='31atom direct basal-to-basal vertical qminus1 vacancy pilot; actual trajectory winding and size/network/conductivity still require audit.',
        files={str(p.relative_to(package)).replace('\\','/'):sha(p) for p in package.rglob('*') if p.is_file()})
    (package/'manifest.json').write_text(json.dumps(manifest,indent=2))
    host='aiuser@<GPU_NODE_P40>';remote='<P40_ROOT>/sei_inverse_design';job='Li3N_direct_vertical_NEB_P40_v1_20261105'
    subprocess.run(['scp','-o','BatchMode=yes','-r',str(package),host+':'+remote+'/deployment/'],check=True)
    alias=remote+'/scripts/queue_Li3N_direct_vertical_NEB_v1.py'
    subprocess.run(['scp','-o','BatchMode=yes',str(ROOT/'scripts/queue_dedicated_pair_NEB_v3.py'),host+':'+alias],check=True)
    command=(f'cd {remote} || exit 2\n'+f'if test -e queue/{job}; then cat queue/{job}/status.json; exit 0; fi\n'+
        f'nohup runtime/p40_CPU_portable_v1_20261105/bin/python {alias} --project {remote} --job {job} --package {package.name} '
        f'--host-kind p40 --gpu 0 --ediff 1e-8 --climb-fmax .04 > queue/{job}.launcher.log 2>&1 < /dev/null &\n')
    result=subprocess.run(['ssh','-o','BatchMode=yes',host,command],check=True,capture_output=True,text=True,timeout=20)
    receipt=dict(job=job,GPU=0,EDIFF_eV=1e-8,climb_fmax_eV_A=.04,package_manifest_sha256=sha(package/'manifest.json'),pair_audit=audit,observation=result.stdout)
    (ROOT/'results/Li3N_direct_vertical_NEB_submission.json').write_text(json.dumps(receipt,indent=2))
    print(json.dumps(dict(job=job,signed_endpoint_energy_difference_eV=delta,actual_vacancies=[meta['vacancy_site_in_perfect'],meta['final_vacancy_site_in_perfect']])))


if __name__=='__main__':main()
