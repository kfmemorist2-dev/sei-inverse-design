"""Compare independently audited tight endpoint minima to the coarse NEB pair."""
from pathlib import Path
import hashlib
import json
import zipfile
import tempfile
import numpy as np
from ase.io import read
from ase.geometry import find_mic

ROOT=Path(__file__).resolve().parents[1]
JOB='Li3N_basal_tight_endpoints_P40_v1_20261105'


def main():
    old_path=ROOT/'results/charged_endpoint_pair_audit_v1/Li3N_VLi_minus1/audit.json'
    old=json.loads(old_path.read_text())
    folders={'initial':'20261105T115216Z','final':'20261105T115241Z'}
    records={};provenances=[];cells=[]
    for label,stamp in folders.items():
        folder=ROOT/'results/dedicated_endpoint_audits'/stamp/JOB
        audit_path=folder/'audit.json';audit=json.loads(audit_path.read_text())
        if not audit['endpoint_accepted']:raise ValueError('Actual tight endpoint audit failed')
        if audit['max_force_eV_A']>.005:raise ValueError('Tight endpoint force failed')
        if audit['NELECT']!=110 or audit['charge_e']!=-1:raise ValueError('Charge differs')
        provenance=json.loads((folder/'provenance.json').read_text());provenances.append(provenance)
        if provenance['package']['metadata']['parent_CONTCAR_sha256']!=old['metadata']['parent_CONTCAR_sha256']:
            raise ValueError('Parent lattice differs')
        with zipfile.ZipFile(folder/(label+'_raw.zip')) as z,tempfile.TemporaryDirectory() as tmp:
            if hashlib.sha256(z.read('vasprun.xml')).hexdigest()!=audit['XML_sha256']:raise ValueError('Quantum output changed')
            path=Path(tmp);(path/'vasprun.xml').write_bytes(z.read('vasprun.xml'));(path/'CONTCAR').write_bytes(z.read('CONTCAR'))
            atoms=read(path/'vasprun.xml',format='vasp-xml');contcar=read(path/'CONTCAR',format='vasp')
            _,dist=find_mic(atoms.positions-contcar.positions,atoms.cell,pbc=True)
            if max(dist)>1e-6 or not np.allclose(atoms.cell.array,contcar.cell.array,atol=1e-7,rtol=0):raise ValueError('Force geometry differs')
            if abs(atoms.get_potential_energy()-audit['energy_eV'])>1e-7:raise ValueError('Actual energy differs')
            cells.append(atoms.cell.array)
        previous=old['endpoints'][label]
        records[label]=dict(energy_eV=audit['energy_eV'],max_force_eV_A=audit['max_force_eV_A'],
            shift_from_coarse_meV=1000*(audit['energy_eV']-previous['energy_eV']),
            actual_vacancy=audit['actual_vacancy_audit']['vacancy_site_in_pristine'],
            source_audit_sha256=hashlib.sha256(audit_path.read_bytes()).hexdigest(),
            XML_sha256=audit['XML_sha256'],source_folder=str(folder.relative_to(ROOT)))
    if not np.allclose(*cells,atol=1e-7,rtol=0):raise ValueError('Endpoint cells differ')
    if provenances[0]['PAW_sha256']!=provenances[1]['PAW_sha256']:raise ValueError('Pair PAW differs')
    old_prov=json.loads((ROOT/'deployment/Li3N_charged_NEB_P40_v1/manifest.json').read_text())
    if old_prov.get('PAW_sha256') and old_prov['PAW_sha256']!=provenances[0]['PAW_sha256']:raise ValueError('Coarse PAW differs')
    delta=1000*abs(records['initial']['energy_eV']-records['final']['energy_eV'])
    result=dict(endpoints=records,endpoint_energy_difference_meV=delta,
        endpoint_refinement_audited=True,existing_tight_CI_uses_old_endpoints=True,
        quantum_geometry_identity_verified=True,production_transport_admitted=False,
        limitation='Endpoint corrections alone do not establish convergence of the saddle, finite-size limit, or conductivity.')
    out=ROOT/'results/Li3N_tight_endpoint_comparison_v1';out.mkdir(exist_ok=False)
    (out/'analysis.json').write_text(json.dumps(result,indent=2))
    (out/'summary.md').write_text('Li3N basal tight endpoints: '+json.dumps(records)+'\n\nPair gap '+str(delta)+' meV. No new barrier or conductivity admitted.\n')
    print(json.dumps(result))


if __name__=='__main__':main()
