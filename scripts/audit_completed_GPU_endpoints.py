"""Audit archived GPU minima against explicit vacancy, charge and atom identities."""
from pathlib import Path
import hashlib
import json
import sys
import zipfile
import xml.etree.ElementTree as ET
import numpy as np
from pymatgen.core import Structure

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'scripts'))
from audit_vacancy_endpoints import identify_vacancy
from validate_interface_snapshot import electron_charge_from_xml


def digest(payload):return hashlib.sha256(payload).hexdigest()


def main():
    bundles=ROOT/'results/server_bundles'
    manifest=json.loads((bundles/'manifest.json').read_text())
    found={}
    for archive in manifest['archives']:
        if archive.get('kind')!='GPU_migration_resume_completed_stage':continue
        case,endpoint=archive['phase'].rsplit('_',1)
        if endpoint not in ['initial','final']:continue
        found.setdefault(case,{})[endpoint]=archive
    output=ROOT/'results/charged_endpoint_pair_audit_v1';output.mkdir(exist_ok=True)
    cases=[]
    for case,records in found.items():
        source=ROOT/'campaigns/transport_endpoints_v2'/case
        meta=json.loads((source/'metadata.json').read_text())
        reference=Structure.from_file(source/'perfect_reference_POSCAR')
        rows={};local=output/case;local.mkdir(exist_ok=True)
        structures={}
        for endpoint,record in records.items():
            path=bundles/record['file'];payload=path.read_bytes()
            if digest(payload)!=record['sha256']:raise ValueError('Archive digest differs')
            with zipfile.ZipFile(path) as archive:
                name=next(n for n in archive.namelist() if n.endswith('/completed.json'))
                prefix=name.rsplit('/',1)[0]+'/'
                raw={n:archive.read(prefix+n) for n in ['CONTCAR','vasprun.xml','INCAR','KPOINTS','completed.json','provenance.json']}
            xml=ET.fromstring(raw['vasprun.xml']);steps=xml.findall('calculation')
            nelm=int(xml.find("parameters//i[@name='NELM']").text)
            electronic_ok=bool(steps and all(0<len(step.findall('scstep'))<nelm for step in steps))
            last=steps[-1]
            forces=np.array([[float(v) for v in x.text.split()] for x in last.findall("varray[@name='forces']/v")])
            basis=np.array([[float(v) for v in x.text.split()] for x in last.findall("structure/crystal/varray[@name='basis']/v")])
            coords=np.array([[float(v) for v in x.text.split()] for x in last.findall("structure/varray[@name='positions']/v")])
            structure=Structure.from_str(raw['CONTCAR'].decode(),'poscar');structures[endpoint]=structure
            identity=identify_vacancy(reference,structure)
            expected=meta['vacancy_site_in_perfect' if endpoint=='initial' else 'final_vacancy_site_in_perfect']
            delta=coords-structure.frac_coords;delta-=np.round(delta)
            geometry_difference=float(np.linalg.norm(delta@basis,axis=1).max())
            charge=electron_charge_from_xml(raw['vasprun.xml'])
            actual_nelect=float(xml.find("parameters//i[@name='NELECT']").text)
            energy=float(last.find("energy/i[@name='e_0_energy']").text)
            row=dict(endpoint=endpoint,archive=record,XML_sha256=digest(raw['vasprun.xml']),
                CONTCAR_sha256=digest(raw['CONTCAR']),energy_eV=energy,
                max_force_eV_A=float(np.linalg.norm(forces,axis=1).max()),
                charge_e=charge,NELECT=actual_nelect,SCF_converged=electronic_ok,
                vacancy=identity,expected_vacancy_site=expected,
                XML_CONTCAR_max_distance_A=geometry_difference,
                INCAR_sha256=digest(raw['INCAR']),KPOINTS_sha256=digest(raw['KPOINTS']))
            row['endpoint_accepted']=bool(electronic_ok and row['max_force_eV_A']<=.025
                and identity['vacancy_site_in_pristine']==expected and identity['Li_assignment_max_A']<.75
                and abs(charge-meta['charge_e'])<1e-8 and actual_nelect==meta['NELECT']
                and np.allclose(basis,structure.lattice.matrix,atol=1e-7) and geometry_difference<1e-5)
            folder=local/endpoint;folder.mkdir(exist_ok=True)
            for filename,data in raw.items():(folder/filename).write_bytes(data)
            rows[endpoint]=row
        pair_ok=False;pair_detail={}
        if set(rows)=={'initial','final'}:
            a,b=structures['initial'],structures['final']
            same=bool(a.species==b.species and np.allclose(a.lattice.matrix,b.lattice.matrix,atol=1e-8))
            ea,eb=rows['initial']['energy_eV'],rows['final']['energy_eV']
            pair_detail=dict(same_atom_species_order_and_cell=same,endpoint_energy_difference_eV=abs(ea-eb),
                distinct_actual_vacancies=rows['initial']['vacancy']['vacancy_site_in_pristine']!=rows['final']['vacancy']['vacancy_site_in_pristine'])
            pair_ok=bool(same and pair_detail['distinct_actual_vacancies'] and all(r['endpoint_accepted'] for r in rows.values())
                and rows['initial']['INCAR_sha256']==rows['final']['INCAR_sha256']
                and rows['initial']['KPOINTS_sha256']==rows['final']['KPOINTS_sha256'])
        report=dict(case=case,endpoints=rows,metadata=meta,pair=pair_detail,ready_for_pilot_NEB=pair_ok,
            conductivity_S_cm=None,production_transport_admitted=False,
            limitation='Endpoint admission only; no barrier, size convergence or equilibrium carrier population inferred')
        (local/'audit.json').write_text(json.dumps(report,indent=2),encoding='utf-8');cases.append(report)
    (output/'summary.json').write_text(json.dumps(cases,indent=2),encoding='utf-8')
    print(json.dumps([dict(case=r['case'],NEB_ready=r['ready_for_pilot_NEB'],pair=r['pair'],
        endpoints={k:dict(force=v['max_force_eV_A'],charge=v['charge_e'],vacancy=v['vacancy']['vacancy_site_in_pristine']) for k,v in r['endpoints'].items()}) for r in cases],indent=2))


if __name__=='__main__':main()
