from pathlib import Path
import json
from pymatgen.core import Structure
from audit_vacancy_endpoints import identify_vacancy

ROOT=Path(__file__).resolve().parents[1]

def main():
    campaign=ROOT/'campaigns/transport_endpoints_v2';rows=[]
    for case in sorted(campaign.iterdir()):
        if not case.is_dir():continue
        reference=Structure.from_file(case/'perfect_reference_POSCAR')
        meta=json.loads((case/'metadata.json').read_text())
        for endpoint,key in [('initial','vacancy_site_in_perfect'),('final','final_vacancy_site_in_perfect')]:
            s=Structure.from_file(case/endpoint/'POSCAR');audit=identify_vacancy(reference,s)
            if audit['vacancy_site_in_pristine']!=meta[key]:raise ValueError('Vacancy identity incorrect before DFT')
            ionic_charge=sum({'Li':1,'F':-1,'N':-3}[site.specie.symbol] for site in s)
            if ionic_charge!=-1 or len(s)!=meta['atoms'] or meta['NELECT']%2:raise ValueError('Stoichiometry/charge input mismatch')
            rows.append(dict(case=case.name,endpoint=endpoint,input_identity_verified=True,
                audit=audit,formal_ionic_charge_e=ionic_charge,atoms=len(s),NEB_ready=False))
    (ROOT/'results/transport_endpoint_input_audit.json').write_text(json.dumps(rows,indent=2))
    print('Read-back vacancy identity and ionic charge checks passed for',len(rows),'endpoints')

if __name__=='__main__':main()
