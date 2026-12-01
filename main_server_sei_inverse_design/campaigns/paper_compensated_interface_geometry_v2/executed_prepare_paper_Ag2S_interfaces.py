"""Paper-orientation candidates with an explicit CIF-to-DFT lattice-basis bridge."""
from pathlib import Path
import hashlib
import json
import zipfile
import numpy as np
from monty.serialization import dumpfn
from pymatgen.core import Structure
from pymatgen.analysis.interfaces.coherent_interfaces import CoherentInterfaceBuilder
from pymatgen.analysis.interfaces.zsl import ZSLGenerator
from pymatgen.analysis.structure_matcher import StructureMatcher

ROOT=Path(__file__).resolve().parents[1]
OXI={'Li':1,'Ag':1,'F':-1,'S':-2}


def restore_reference_basis(reference,initial,relaxed):
    matrix=reference.lattice.matrix@np.linalg.inv(initial.lattice.matrix)
    integer=np.rint(matrix).astype(int)
    if not np.allclose(matrix,integer,atol=1e-6,rtol=0) or round(np.linalg.det(integer))<1:
        raise ValueError('No unambiguous integer CIF-to-DFT basis bridge')
    check=initial.copy();check.make_supercell(integer)
    if not np.allclose(check.lattice.matrix,reference.lattice.matrix,atol=1e-6,rtol=0) or check.composition!=reference.composition:
        raise ValueError('Reference-cell metric/composition reconstruction failed')
    matcher=StructureMatcher(ltol=1e-5,stol=1e-5,angle_tol=1e-4,primitive_cell=False,scale=False,attempt_supercell=False)
    if not matcher.fit(reference,check):raise ValueError('Reference-cell atomic correspondence failed')
    result=relaxed.copy();result.make_supercell(integer)
    return result,integer


def geometry_audit(s):
    q=np.array([OXI[site.specie.symbol] for site in s]);normal=np.cross(*s.lattice.matrix[:2]);area=np.linalg.norm(normal);normal/=area
    height=float(s.lattice.matrix[2]@normal);z=np.mod(s.cart_coords@normal,height);ordered=np.sort(z)
    gaps=np.diff(np.r_[ordered,ordered[0]+height]);cut=ordered[(np.argmax(gaps)+1)%len(ordered)]
    unwrapped=np.mod(z-cut,height);dipole=float(q@unwrapped)
    distances=s.distance_matrix;np.fill_diagonal(distances,np.inf)
    labels=s.site_properties['interface_label'];components={}
    for label in sorted(set(labels)):
        counts={}
        for i,site in enumerate(s):
            if labels[i]==label:counts[site.specie.symbol]=counts.get(site.specie.symbol,0)+1
        components[label]=dict(counts=counts,formal_charge_e=sum(OXI[k]*v for k,v in counts.items()))
    neutral=all(r['formal_charge_e']==0 for r in components.values()) and q.sum()==0
    return dict(atoms=len(s),area_A2=float(area),minimum_periodic_distance_A=float(distances.min()),
        formal_charge_e=int(q.sum()),component_partition=components,vacuum_gap_A=float(gaps.max()),
        formal_normal_dipole_eA=dipole,formal_dipole_density_e_A=dipole/area,
        geometric_screen_passed=bool(neutral and distances.min()>1.2 and gaps.max()>=14.9 and abs(dipole/area)<=.05),
        electronic_polarization_verified=False,DFT_labels_created=0,ground_state_interface_search_complete=False)


def main():
    out=ROOT/'campaigns/paper_Ag2S_interface_geometry_v3';out.mkdir(exist_ok=False)
    seeds=json.loads((ROOT/'campaigns/bulk_pilot_v1/manifest.json').read_text())
    catalog=json.loads((ROOT/'results/server_bundles/manifest.json').read_text());parents={};parent_meta={}
    for phase in ['Li2S','LiF','Ag2S']:
        seed=next(r for r in seeds if r['phase']==phase);cif=ROOT/'inputs/cod'/(seed['cod_id']+'.cif')
        if hashlib.sha256(cif.read_bytes()).hexdigest()!=seed['source_sha256']:raise ValueError('CIF source differs')
        record=next(r for r in catalog['archives'] if r['phase']==phase and not r.get('kind'));archive=ROOT/'results/server_bundles'/record['file']
        if hashlib.sha256(archive.read_bytes()).hexdigest()!=record['sha256']:raise ValueError('DFT source archive differs')
        with zipfile.ZipFile(archive) as z:
            prefix='campaigns/bulk_pilot_v1/'+phase+'/'
            initial=Structure.from_str(z.read(prefix+'POSCAR').decode(),fmt='poscar')
            payload=z.read(prefix+'relax/CONTCAR');relaxed=Structure.from_str(payload.decode(),fmt='poscar')
        restored,matrix=restore_reference_basis(Structure.from_file(cif),initial,relaxed)
        parents[phase]=restored;restored.to(filename=str(out/(phase+'_DFT_in_reference_basis.cif')))
        parent_meta[phase]=dict(reference_CIF_sha256=seed['source_sha256'],source_archive=record,
            source_relaxed_CONTCAR_sha256=hashlib.sha256(payload).hexdigest(),primitive_to_reference_supercell_matrix=matrix.tolist(),
            original_reference_frame_reconstructed_before_applying_Miller_indices=True)
    protocol=ROOT/'config/paper_protocol.json';rows=[]
    tiers=[dict(name='strict250',area=250,length=.03,angle=.01),
           dict(name='expanded500',area=500,length=.05,angle=.03),
           dict(name='strained750',area=750,length=.08,angle=.03)]
    settings=dict(search_tiers=tiers,nominal_slab_thickness_A=10,vacuum_A=15,initial_gap_A=2,max_candidates_per_tier=2)
    for pair in json.loads(protocol.read_text())['AIMD']['interfaces']:
        if pair['b']!='Ag2S':continue
        name=pair['a']+'_'+pair['b']
        for tier in tiers:
            folder=out/name/tier['name'];folder.mkdir(parents=True)
            builder=CoherentInterfaceBuilder(substrate_structure=parents[pair['a']],film_structure=parents[pair['b']],
                substrate_miller=tuple(pair['a_hkl']),film_miller=tuple(pair['b_hkl']),label_index=True,
                zslgen=ZSLGenerator(max_area=tier['area'],max_length_tol=tier['length'],max_angle_tol=tier['angle']))
            candidates=[]
            if builder.zsl_matches:
                for termination in builder.terminations:
                    for interface in builder.get_interfaces(termination,gap=2,vacuum_over_film=15,
                            film_thickness=10,substrate_thickness=10,in_layers=False):
                        if len(candidates)>=2:break
                        path=folder/('candidate_'+str(len(candidates))+'.json');dumpfn(interface,path)
                        strain=interface.interface_properties.get('strain')
                        maximum=float(abs(np.linalg.eigvalsh(np.asarray(strain))).max()) if strain is not None else None
                        candidates.append(dict(file=str(path.relative_to(out)),termination=list(termination),
                            structure_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),geometry=geometry_audit(interface),
                            coherent_strain=strain,maximum_absolute_principal_Green_strain=maximum,
                            strain_energy_validated=False,DFT_job_submitted=False))
                    if len(candidates)>=2:break
            rows.append(dict(pair=name,search_tier=tier,paper_orientations=pair,ZSL_lattice_matches=len(builder.zsl_matches),
                termination_choices=len(builder.terminations),candidates=candidates,
                status='geometry_only' if candidates else 'no_match_in_explicit_search_window',
                search_exhausted=False,original_author_interface_recovered=False))
            print(name,tier['name'],'matches',len(builder.zsl_matches),'candidates',len(candidates),flush=True)
    # pymatgen strain objects are serialized as explicit arrays, not repr text.
    def encode(value):
        if hasattr(value,'tolist'):return value.tolist()
        raise TypeError(type(value).__name__)
    (out/'manifest.json').write_text(json.dumps(dict(parent_provenance=parent_meta,settings=settings,pairs=rows,
        source_protocol_sha256=hashlib.sha256(protocol.read_bytes()).hexdigest(),
        scope='Paper Miller directions, independently relaxed parent cells; geometry only, not author atomic interface or validated properties'),indent=2,default=encode))
    print(json.dumps([dict(pair=r['pair'],tier=r['search_tier']['name'],matches=r['ZSL_lattice_matches'],candidates=len(r['candidates']),
        geometric_passes=sum(c['geometry']['geometric_screen_passed'] for c in r['candidates'])) for r in rows]))


if __name__=='__main__':main()
