"""Freeze all carbonate/phosphate geometric path classes, without claiming GPU submission."""
from pathlib import Path
import hashlib
import json
import zipfile
import numpy as np
from pymatgen.core import Structure
from pymatgen.io.vasp import Incar,Kpoints,Poscar
from audit_vacancy_endpoints import identify_vacancy

ROOT=Path(__file__).resolve().parents[1]


def main():
    requests=ROOT/'results/Li_hop_symmetry_v1/requests.json';data=json.loads(requests.read_text())
    catalog=json.loads((ROOT/'results/server_bundles/manifest.json').read_text())
    out=ROOT/'campaigns/remaining_transport_classes_v1';out.mkdir(exist_ok=False);rows=[]
    valence={'Li':3,'C':4,'P':5,'O':6}
    for phase in ['Li2CO3','Li3PO4']:
        record=next(r for r in catalog['archives'] if r['phase']==phase and not r.get('kind'))
        archive=ROOT/'results/server_bundles'/record['file']
        if hashlib.sha256(archive.read_bytes()).hexdigest()!=record['sha256']:raise ValueError('Parent archive differs')
        with zipfile.ZipFile(archive) as z:
            prefix='campaigns/bulk_pilot_v1/'+phase+'/'
            payload=z.read(prefix+'relax/CONTCAR');conv=json.loads(z.read(prefix+'convergence.json'))
        network=next(r for r in data['phases'] if r['phase']==phase)
        if not conv['accepted'] or hashlib.sha256(payload).hexdigest()!=network['source_CONTCAR_sha256']:
            raise ValueError('Parent convergence/geometry differs')
        parent=Structure.from_str(payload.decode(),fmt='poscar');parent.add_site_property('primitive_site',list(range(len(parent))))
        perfect=parent.copy();perfect.make_supercell([2,2,2])
        # Match the reciprocal spacing of the existing charged pilots.
        mesh=[max(1,int(np.ceil(v/.30))) for v in perfect.lattice.reciprocal_lattice.abc]
        cutoff=int(''.join(c for c in conv['chosen'] if c.isdigit()))
        for index,group in enumerate(network['classes']):
            edge=group['representative'];a,b=edge['initial_primitive_site'],edge['final_primitive_site']
            vacancy=next(i for i,s in enumerate(perfect) if s.properties['primitive_site']==a)
            # Select the explicit member direction, rather than an arbitrary
            # equidistant neighbor which could belong to a different class.
            intended=np.array(edge['displacement_A']);best=None
            for i,s in enumerate(perfect):
                if s.properties['primitive_site']!=b:continue
                fractional=perfect[vacancy].frac_coords+perfect.lattice.get_fractional_coords(intended)
                distance,image=perfect.lattice.get_distance_and_image(fractional,s.frac_coords)
                if best is None or distance<best[0]:best=(distance,i,image)
            mismatch,moving,image=best
            if mismatch>1e-6 or moving==vacancy:raise ValueError('Supercell does not resolve selected periodic hop')
            initial=perfect.copy();final=perfect.copy()
            # Current moving atom is the intended periodic neighbor modulo cell;
            # translate target by the opposite image to preserve the short hop.
            final.replace(moving,'Li',perfect[vacancy].frac_coords-image)
            initial.remove_sites([vacancy]);final.remove_sites([vacancy])
            folder=out/(phase+'_class'+str(index));folder.mkdir();Poscar(perfect).write_file(folder/'perfect_reference_POSCAR')
            nelect=sum(valence[s.specie.symbol] for s in initial)+1
            audits=[]
            for endpoint,structure,expected in [('initial',initial,vacancy),('final',final,moving)]:
                leaf=folder/endpoint;leaf.mkdir();Poscar(structure).write_file(leaf/'POSCAR')
                Incar(dict(ENCUT=cutoff,PREC='Accurate',EDIFF=1e-7,EDIFFG=-.02,IBRION=2,NSW=220,
                    ISIF=2,ISYM=0,ISPIN=1,NELECT=nelect,ISMEAR=0,SIGMA=.05,LREAL=False,LASPH=True,
                    ADDGRID=True,LWAVE=False,LCHARG=False,NELM=200,ALGO='Normal',GGA='PE',NCORE=1,NPAR=1,KPAR=1)).write_file(leaf/'INCAR')
                Kpoints.gamma_automatic(mesh).write_file(leaf/'KPOINTS')
                audit=identify_vacancy(perfect,Structure.from_file(leaf/'POSCAR'))
                if audit['vacancy_site_in_pristine']!=expected:raise ValueError('Vacancy read-back differs')
                audits.append(dict(endpoint=endpoint,**audit))
            for path in folder.rglob('*'):
                if path.is_file():path.write_bytes(path.read_bytes().replace(b'\r\n',b'\n'))
            rows.append(dict(case=folder.name,phase=phase,class_index=index,representative=edge,
                parent_archive=record,source_requests_sha256=hashlib.sha256(requests.read_bytes()).hexdigest(),
                supercell=[2,2,2],atoms=len(initial),charge_e=-1,NELECT=nelect,ENCUT_eV=cutoff,kmesh=mesh,
                vacancy_site_in_perfect=vacancy,final_vacancy_site_in_perfect=moving,
                geometric_symmetry_multiplicity=group['multiplicity'],input_audits=audits,
                GPU_job_submitted=False,resource_capacity_preflight_required=True,
                endpoint_energy_equality_assumed=False,production_transport_admitted=False,
                barrier_eV=None,ionic_conductivity_S_cm=None,
                files={str(p.relative_to(folder)).replace('\\','/'):hashlib.sha256(p.read_bytes()).hexdigest() for p in folder.rglob('*') if p.is_file()}))
    (out/'manifest.json').write_text(json.dumps(dict(cases=rows,scope='Eight complete input pairs; no DFT labels or resource admission'),indent=2))
    print(json.dumps([dict(case=r['case'],atoms=r['atoms'],NELECT=r['NELECT'],kmesh=r['kmesh']) for r in rows]))


if __name__=='__main__':main()
