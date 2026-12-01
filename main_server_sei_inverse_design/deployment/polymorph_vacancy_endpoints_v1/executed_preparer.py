"""Prepare independent beta-nitride/gamma-phosphate charged vacancy endpoints."""
from pathlib import Path
import hashlib
import itertools
import json
import zipfile
import numpy as np
from pymatgen.core import Structure
from pymatgen.io.vasp import Incar,Kpoints,Poscar
from audit_vacancy_endpoints import identify_vacancy
from polymorph_endpoint_geometry import choose_diagonal_supercell
ROOT=Path(__file__).resolve().parents[1]
def sha(data):return hashlib.sha256(data).hexdigest()

def main():
    request_path=ROOT/'results/polymorph_Li_hop_requests_v1/requests.json';requests=json.loads(request_path.read_text())
    catalog=json.loads((ROOT/'results/server_bundles/manifest.json').read_text())
    out=ROOT/'deployment/polymorph_vacancy_endpoints_v1';out.mkdir(exist_ok=False)
    cases=[];phases=[];unique=[];known={}
    for phase in requests['phases']:
        phase_id=phase['phase'];source=phase['source_archive'];archive=ROOT/'results/server_bundles'/source['file']
        if sha(archive.read_bytes())!=source['sha256'] or sha((ROOT/phase['parent_audit']).read_bytes())!=phase['parent_audit_sha256']:raise ValueError('Audited neutral source changed')
        with zipfile.ZipFile(archive) as z:
            contcar=next(n for n in z.namelist() if n.endswith('/relax2/CONTCAR'))
            prefix=contcar.rsplit('/',1)[0]+'/';payload=z.read(contcar)
            incar=Incar.from_str(z.read(prefix+'INCAR').decode());meshtext=z.read(prefix+'KPOINTS').decode().splitlines()
        if sha(payload)!=phase['parent_CONTCAR_sha256']:raise ValueError('Strict source structure differs')
        if meshtext[1].strip()!='0' or not meshtext[2].strip().lower().startswith('g'):raise ValueError('Explicit gamma mesh source required')
        parent_mesh=[int(x) for x in meshtext[3].split()]
        if any(float(x) for line in meshtext[4:] for x in line.split()):raise ValueError('Nonzero mesh offset not supported')
        parent=Structure.from_str(payload.decode(),fmt='poscar');parent.add_site_property('primitive_site',list(range(len(parent))))
        maximum=max(c['representative']['distance_A'] for c in phase['classes'])
        supercell=choose_diagonal_supercell(parent.lattice.matrix,maximum)
        perfect=parent.copy();perfect.make_supercell(supercell['diagonal'])
        mesh=[int(np.ceil(k/s)) for k,s in zip(parent_mesh,supercell['diagonal'])]
        cutoff=int(incar['ENCUT']);valence={'Li':3,'N':5,'P':5,'O':6}
        paw_source=next(r for r in catalog['archives'] if r.get('kind')=='polymorph_GPU_completed_stages' and r['phase']==phase_id)
        paw_archive=ROOT/'results/server_bundles'/paw_source['file']
        if sha(paw_archive.read_bytes())!=paw_source['sha256']:raise ValueError('Original polymorph PAW metadata archive differs')
        with zipfile.ZipFile(paw_archive) as z:
            names=[n for n in z.namelist() if n.endswith('/paw_metadata.json')]
            if len(names)!=1:raise ValueError('Ambiguous source PAW metadata')
            paw=json.loads(z.read(names[0]))
        phase_record=dict(phase=phase_id,source_archive=source,parent_CONTCAR_sha256=sha(payload),
            parent_audit=phase['parent_audit'],supercell=supercell,perfect_atoms=len(perfect),defect_atoms=len(perfect)-1,
            ENCUT_eV=cutoff,parent_kmesh=parent_mesh,defect_kmesh=mesh,expected_PAW_metadata=paw,PAW_metadata_archive=paw_source,
            charged_cut_k_convergence_verified=False,defect_size_convergence_verified=False)
        phases.append(phase_record)
        for ci,group in enumerate(phase['classes']):
            edge=group['representative'];a,b=edge['initial_parent_site'],edge['final_parent_site']
            vacancy=next(i for i,s in enumerate(perfect) if s.properties['primitive_site']==a)
            expected=np.asarray(edge['displacement_A']);target=perfect[vacancy].frac_coords+perfect.lattice.get_fractional_coords(expected)
            found=[]
            for i,site in enumerate(perfect):
                if site.properties['primitive_site']!=b:continue
                distance,image=perfect.lattice.get_distance_and_image(target,site.frac_coords)
                if distance<1e-6:found.append((i,image))
            if len(found)!=1 or found[0][0]==vacancy:raise ValueError('Chosen supercell does not uniquely resolve the periodic hop')
            moving,image=found[0]
            initial=perfect.copy();final=perfect.copy()
            final.replace(moving,'Li',perfect[vacancy].frac_coords-image)
            initial.remove_sites([vacancy]);final.remove_sites([vacancy])
            moving_after=moving-int(moving>vacancy)
            actual=initial.lattice.get_cartesian_coords(final[moving_after].frac_coords-initial[moving_after].frac_coords)
            if not np.allclose(actual,-expected,atol=1e-7,rtol=0):raise ValueError('Actual moving-Li image direction differs')
            # Verify the hop remains the unique minimum image in this cell.
            distance,_=initial.lattice.get_distance_and_image(initial[moving_after].frac_coords,final[moving_after].frac_coords)
            if abs(distance-np.linalg.norm(expected))>1e-6:raise ValueError('Minimum image folds the intended hop')
            name=phase_id+'_class'+str(ci);folder=out/name;folder.mkdir()
            Poscar(perfect).write_file(folder/'perfect_reference_POSCAR')
            nelect=sum(valence[site.specie.symbol] for site in initial)+1
            endpoints=[]
            for endpoint,s,expected_vacancy in [('initial',initial,vacancy),('final',final,moving)]:
                leaf=folder/endpoint;leaf.mkdir();Poscar(s).write_file(leaf/'POSCAR')
                Incar(dict(ENCUT=cutoff,PREC='Accurate',EDIFF=1e-8,EDIFFG=-.003,IBRION=2,NSW=240,POTIM=.2,ISIF=2,
                    ISYM=0,ISPIN=1,NELECT=nelect,ISMEAR=0,SIGMA=.05,LREAL=False,LASPH=True,ADDGRID=True,
                    LWAVE=False,LCHARG=False,NELM=220,ALGO='Normal',GGA='PE',NCORE=1,NPAR=1,KPAR=1)).write_file(leaf/'INCAR')
                Kpoints.gamma_automatic(mesh).write_file(leaf/'KPOINTS')
                identity=identify_vacancy(perfect,Structure.from_file(leaf/'POSCAR'))
                if identity['vacancy_site_in_pristine']!=expected_vacancy or identity['Li_assignment_max_A']>1e-5:raise ValueError('Read-back vacancy differs')
                endpoints.append(dict(endpoint=endpoint,expected_vacancy_site=expected_vacancy,input_geometry_audit=identity))
            for p in folder.rglob('*'):
                if p.is_file():p.write_bytes(p.read_bytes().replace(b'\r\n',b'\n'))
            files={str(p.relative_to(folder)).replace('\\','/'):sha(p.read_bytes()) for p in folder.rglob('*') if p.is_file()}
            for endpoint in endpoints:
                signature=(phase_id,nelect,files['perfect_reference_POSCAR'],tuple(files[endpoint['endpoint']+'/'+n] for n in ['POSCAR','INCAR','KPOINTS']))
                if signature not in known:
                    known[signature]=len(unique);unique.append(dict(index=len(unique),case=name,phase=phase_id,endpoint=endpoint['endpoint'],
                        atoms=len(initial),NELECT=nelect,charge_e=-1,ENCUT_eV=cutoff,kmesh=mesh,
                        expected_vacancy_site=endpoint['expected_vacancy_site'],expected_PAW_metadata=paw,files=files))
                endpoint['canonical_unique_endpoint_index']=known[signature]
            cases.append(dict(case=name,phase=phase_id,class_index=ci,representative=edge,geometric_multiplicity=group['multiplicity'],
                moving_Li_index_after_vacancy=moving_after,moving_Li_displacement_A=actual.tolist(),
                pristine_vacancy_index=vacancy,final_vacancy_index=moving,atoms=len(initial),NELECT=nelect,charge_e=-1,
                endpoints=endpoints,files=files,DFT_endpoint_jobs_submitted=False,NEB_barrier_eV=None,ionic_conductivity_S_cm=None))
    manifest=dict(phases=phases,cases=cases,unique_endpoint_requests=unique,source_request_sha256=sha(request_path.read_bytes()),
        all_input_vacancies_and_image_directions_verified=True,DFT_endpoint_jobs_submitted=False,production_transport_admitted=False,
        force_acceptance_eV_A=.005,queue_policy='Prepared only; existing eight-seed GPU computations retain priority. Submit a GPU capacity canary before scheduling the full unique-endpoint set.',
        limitation='Geometry and numerical starting inputs only. Original neutral-parent cutoff/mesh do not independently certify charged defects. No inherited transport labels, equilibrium defect concentration, finite-size or full phonon-stability admission.')
    (out/'manifest.json').write_text(json.dumps(manifest,indent=2,allow_nan=False))
    (out/'executed_preparer.py').write_bytes(Path(__file__).read_bytes())
    print(json.dumps(dict(package=str(out.relative_to(ROOT)),classes=len(cases),unique_endpoints=len(unique),phases=phases)))

if __name__=='__main__':main()
