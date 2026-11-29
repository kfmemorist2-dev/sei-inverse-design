"""Actual periodic binary/ternary atoms; geometry only, no mixed-property labels."""
from pathlib import Path
import hashlib
import itertools
import json
import zipfile
import numpy as np
from monty.json import MontyEncoder
from monty.serialization import loadfn
from pymatgen.core import Structure,Lattice
from pymatgen.core.surface import SlabGenerator
from pymatgen.symmetry.analyzer import SpacegroupAnalyzer
from pymatgen.io.vasp import Poscar

ROOT=Path(__file__).resolve().parents[1]
OXI={'Li':1,'F':-1,'S':-2,'O':-2}
ANION={'LiF':'F','Li2S':'S','Li2O':'O'}


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def audit(structure,phase_volumes):
    n=np.cross(*structure.lattice.matrix[:2]);area=np.linalg.norm(n);n/=area
    period=float(structure.lattice.matrix[2]@n)
    h=np.mod(structure.cart_coords@n,period)
    h[np.isclose(h,period,atol=1e-7,rtol=0)]=0
    h[np.isclose(h,0,atol=1e-7,rtol=0)]=0
    phase=np.array(structure.site_properties['phase_label'])
    q=np.array([OXI[s.specie.symbol] for s in structure]);rows={}
    for label in dict.fromkeys(phase):
        mask=phase==label;indices=np.flatnonzero(mask);symbols=[structure[int(i)].specie.symbol for i in indices]
        units=symbols.count(ANION[label]);lithium=1 if label=='LiF' else 2
        if units==0 or symbols.count('Li')!=lithium*units or len(indices)!=(lithium+1)*units:
            raise ValueError('Phase stoichiometry incorrect: '+label)
        if abs(q[mask].sum())>1e-8:raise ValueError('Charged constituent slab')
        # A neutral phase block crossing z=0 must be unwrapped as a whole.
        # Otherwise a numerical -1e-15 coordinate changes its reported dipole
        # by q*cell_length, despite an identical physical structure.
        phase_h=np.sort(h[mask]);phase_gaps=np.diff(np.r_[phase_h,phase_h[0]+period])
        largest=int(np.argmax(phase_gaps));cut=(phase_h[largest]+phase_gaps[largest]/2)%period
        unwrapped=np.mod(h[mask]-cut,period)
        rows[label]=dict(atoms=len(indices),formula_units=units,
            reference_unstrained_bulk_volume_A3=float(units*phase_volumes[label]),
            formal_charge_e=float(q[mask].sum()),
            formal_normal_dipole_density_e_per_A=float(q[mask]@(unwrapped-unwrapped.mean())/area),
            span_A=float(np.ptp(unwrapped)))
    total=sum(r['reference_unstrained_bulk_volume_A3'] for r in rows.values())
    for r in rows.values():r['nominal_volume_fraction']=r['reference_unstrained_bulk_volume_A3']/total
    # Spatial neighbor lists avoid O(N^2) full distance matrices for ternaries.
    centers,neighbors,offsets,distances=structure.get_neighbor_list(3.5,exclude_self=True)
    if not len(distances):raise ValueError('No neighbors in atomic structure')
    minimum=float(min(distances))
    if minimum<1.5:raise ValueError('Atomic collision under periodic boundaries')
    levels=np.sort(h);gaps=np.diff(np.r_[levels,levels[0]+period]);max_gap=float(max(gaps))
    if max_gap>3.5:raise ValueError('Macroscopic empty slab remains in periodic RVE')
    # Count the ordered phase blocks along the normal, including the seam.
    ordered=phase[np.argsort(h)];changes=sum(ordered[i]!=ordered[(i+1)%len(ordered)] for i in range(len(ordered)))
    if changes!=len(rows):raise ValueError('Expected one contiguous layer of each phase per periodic cell')
    return dict(atoms=len(structure),phases=rows,periodic_unlike_interfaces=int(changes),
        area_A2=float(area),normal_period_A=period,maximum_empty_plane_gap_A=max_gap,
        minimum_periodic_distance_A=minimum,total_formal_charge_e=float(q.sum()),
        box_volume_A3=float(structure.volume),geometry_density_g_cm3=float(structure.density))


def save_case(folder,structure,metadata):
    folder.mkdir(parents=True,exist_ok=False)
    structure.add_site_property('canonical_site_index',list(range(len(structure))))
    ordered=structure.get_sorted_structure()
    path=folder/'structure.json';path.write_text(json.dumps(ordered.as_dict(),cls=MontyEncoder,indent=2),encoding='utf-8')
    ordered.to(filename=str(folder/'structure.cif'))
    Poscar(ordered).write_file(folder/'POSCAR')
    metadata.update(structure_sha256=sha(path),POSCAR_sha256=sha(folder/'POSCAR'),
        stage='unrelaxed_periodic_geometry_only',DFT_energy_eV=None,Cij_GPa=None,ionic_conductivity_S_cm=None,
        fracture_toughness=None,production_MD_admitted=False,
        fraction_definition='formula counts times unstrained DFT bulk formula volumes; nominal, not an interface-volume partition')
    (folder/'metadata.json').write_text(json.dumps(metadata,indent=2),encoding='utf-8')
    return metadata


def binary(dest):
    source=ROOT/'campaigns/mixture_geometry_v1/LiF_Li2S_101_101'
    manifest=json.loads((source/'manifest.json').read_text())
    records=[];volumes=manifest['reference_volume_A3_per_formula']
    for r in manifest['structures']:
        path=source/r['case']/'structure.json'
        if sha(path)!=r['structure_sha256']:raise ValueError('Frozen binary slab changed')
        slab=loadfn(path);normal=np.cross(*slab.lattice.matrix[:2]);normal/=np.linalg.norm(normal)
        heights=slab.cart_coords@normal;positions=slab.cart_coords-normal*min(heights)
        period=float(np.ptp(heights)+2.0)
        lattice=np.vstack([slab.lattice.matrix[:2],normal*period])
        labels=['LiF' if v=='substrate' else 'Li2S' for v in slab.site_properties['interface_label']]
        structure=Structure(lattice,[s.specie for s in slab],positions,coords_are_cartesian=True,to_unit_cell=True,
            site_properties={'phase_label':labels,'source_slab_atom_index':list(range(len(slab)))})
        check=audit(structure,volumes)
        for phase in volumes:
            original=r['audit']['phases'][phase]['nominal_volume_fraction']
            if abs(check['phases'][phase]['nominal_volume_fraction']-original)>1e-12:raise ValueError('Binary composition changed')
        records.append(save_case(dest/r['case'],structure,dict(case=r['case'],phases=['LiF','Li2S'],
            source_slab_sha256=r['structure_sha256'],source_slab=str(path.relative_to(ROOT)),
            retained_internal_interface_gap_A=2,new_periodic_seam_gap_A=2,
            target_nominal_volume_fractions={'LiF':r['target_nominal_LiF_volume_fraction'],'Li2S':1-r['target_nominal_LiF_volume_fraction']},
            registry_fractional_ab=r['film_registry_fractional_ab'],audit=check,
            caveats=['Two distinct unlike interfaces; periodic seam has not been relaxed',
                'Initial coherent lateral strain inherited from the source slab',
                'No vacuum or fixed end layers; all atoms free in future relaxation'])))
    return dict(structures=records,phases=['LiF','Li2S'],computed_property_labels=0,
        source_manifest_sha256=sha(source/'manifest.json'),reference_volume_A3_per_formula=volumes)


def ternary(dest):
    manifest_path=ROOT/'results/server_bundles/manifest.json';m=json.loads(manifest_path.read_text())
    phases=['LiF','Li2S','Li2O'];bulk={};sources={};volumes={};standards={};unit_period={};cache={}
    for phase in phases:
        row=next(x for x in m['archives'] if x['phase']==phase and 'kind' not in x)
        archive=ROOT/'results/server_bundles'/row['file']
        if sha(archive)!=row['sha256']:raise ValueError('Bulk source archive changed')
        member='campaigns/bulk_pilot_v1/'+phase+'/relax/CONTCAR'
        with zipfile.ZipFile(archive) as z:payload=z.read(member)
        bulk[phase]=Structure.from_str(payload.decode(),fmt='poscar')
        volumes[phase]=bulk[phase].volume/float(bulk[phase].composition[ANION[phase]])
        standard=SpacegroupAnalyzer(bulk[phase],symprec=.01).get_conventional_standard_structure()
        # Temporary vacuum prevents pymatgen primitive reduction in the normal
        # direction. Only the atomic slab is extracted into the final periodic box.
        gen=SlabGenerator(standard,(1,1,0),10,15,primitive=True,center_slab=False,max_normal_search=2)
        standards[phase]=standard
        normal=np.cross(*gen.oriented_unit_cell.lattice.matrix[:2]);normal/=np.linalg.norm(normal)
        unit_period[phase]=abs(float(gen.oriented_unit_cell.lattice.matrix[2]@normal))
        sources[phase]=dict(archive=row['file'],archive_sha256=row['sha256'],member=member,
            CONTCAR_sha256=hashlib.sha256(payload).hexdigest())
    def slab(phase,nz):
        key=(phase,nz)
        if key in cache:return cache[key]
        gen=SlabGenerator(standards[phase],(1,1,0),(nz-.01)*unit_period[phase],15,
            primitive=True,center_slab=False,max_normal_search=2)
        candidates=gen.get_slabs(symmetrize=False)
        if len(candidates)!=1:raise ValueError('Explicit ternary termination selection required')
        candidate=candidates[0]
        if abs(candidate.lattice.gamma-90)>1e-5:raise ValueError('Only orthogonal (110) common-lattice construction admitted')
        cache[key]=candidate;return candidate
    # Small simultaneous rational match at this orientation, fixed before any
    # property evaluation: LiF 7x7, Li2S 5x5, Li2O 6x6, all relative to LiF.
    repeats={'LiF':7,'Li2S':5,'Li2O':6}
    first=slab('LiF',2);a,b=first.lattice.abc[:2];lengths=np.array([a,b])*7
    lateral={phase:(lengths/(np.array(slab(phase,2).lattice.abc[:2])*repeats[phase])-1).tolist() for phase in phases}
    if max(abs(v) for r in lateral.values() for v in r)>.03:raise ValueError('Three-way lattice match exceeds 3% strain')
    layer_counts={phase:len(slab(phase,2))/2*repeats[phase]**2 for phase in phases}
    units={phase:layer_counts[phase]/(2 if phase=='LiF' else 3) for phase in phases}
    targets=[(1/3,1/3,1/3),(.5,.25,.25),(.25,.5,.25),(.25,.25,.5)]
    records=[]
    for ti,target in enumerate(targets):
        options=[]
        for counts in itertools.product(range(2,9),repeat=3):
            atoms=sum(layer_counts[p]*n for p,n in zip(phases,counts))
            if atoms>6000:continue
            v=np.array([units[p]*n*volumes[p] for p,n in zip(phases,counts)]);fraction=v/v.sum()
            error=float(np.abs(fraction-target).max())
            if error<=.03:options.append((atoms,error,counts))
        accepted=None
        for _,error,counts in sorted(options):
            pieces=[]
            for phase,nz in zip(phases,counts):
                piece=slab(phase,nz).copy();piece.make_supercell([repeats[phase],repeats[phase],1]);pieces.append(piece)
            if min(float(np.ptp(s.cart_coords@s.normal)) for s in pieces)<10:continue
            accepted=(pieces,counts,error);break
        if accepted is None:raise ValueError('No admissible ternary geometry for '+str(target))
        pieces,counts,error=accepted
        for registry,shifts in enumerate([[(0,0),(0,0),(0,0)],[(0,0),(.25,.25),(.25,0)],[(0,0),(.5,0),(0,.5)]]):
            species=[];positions=[];labels=[];offset=0;boundary_centers=[]
            for pi,(phase,piece,shift) in enumerate(zip(phases,pieces,shifts)):
                h=piece.cart_coords@piece.normal;h=h-h.min()
                xy=np.mod(piece.frac_coords[:,:2]+np.array(shift),1)*lengths
                for site,coord,z in zip(piece,xy,h):
                    species.append(site.specie);positions.append([float(coord[0]),float(coord[1]),float(z+offset)]);labels.append(phase)
                top=offset+float(h.max());boundary_centers.append(top+1);offset=top+2
            structure=Structure(Lattice.orthorhombic(lengths[0],lengths[1],offset),species,positions,
                coords_are_cartesian=True,to_unit_cell=True,site_properties={'phase_label':labels})
            check=audit(structure,volumes)
            case=f'target{ti:02d}_registry{registry}'
            record=save_case(dest/case,structure,dict(case=case,phases=phases,
                target_nominal_volume_fractions=dict(zip(phases,target)),achieved_fraction_max_error=error,
                phase_normal_repeats=dict(zip(phases,counts)),phase_lateral_repeats=repeats,
                source_bulk=sources,orientation_conventional_hkl={p:[1,1,0] for p in phases},
                common_lateral_lengths_A=lengths.tolist(),phase_lateral_normal_strains=lateral,
                phase_registry_shifts=dict(zip(phases,shifts)),periodic_interface_centers_z_A=boundary_centers,
                initial_interphase_plane_gap_A=2,audit=check,
                caveats=['Three coherent interfaces, one layer of each phase in a periodic sequence',
                    'LiF fixes the common lateral lattice; no model energy minimization yet',
                    'Deterministic registries are not independent random microstructures',
                    'Geometries are larger than small-cell DFT pilots; potential accuracy remains to be validated']))
            records.append(record)
        print('Ternary',target,'atoms',len(structure),'normal repeats',counts,'fraction error',error,flush=True)
    return dict(structures=records,phases=phases,source_bulk=sources,
        reference_volume_A3_per_formula=volumes,max_lateral_strain=.03,
        target_fraction_tolerance_absolute=.03,max_atoms=6000,computed_property_labels=0)


def main():
    destination=ROOT/'campaigns/periodic_multiphase_geometry_v1'
    destination.mkdir(exist_ok=True)
    if (destination/'manifest.json').exists():raise RuntimeError('Immutable geometry campaign already complete')
    if (destination/'binary_manifest.json').exists():
        bm=json.loads((destination/'binary_manifest.json').read_text())
        for record in bm['structures']:
            path=destination/'binary_LiF_Li2S'/record['case']/'structure.json'
            if sha(path)!=record['structure_sha256']:raise ValueError('Previously completed binary changed')
    else:
        bm=binary(destination/'binary_LiF_Li2S');(destination/'binary_manifest.json').write_text(json.dumps(bm,indent=2))
    tm=ternary(destination/'ternary_LiF_Li2S_Li2O');(destination/'ternary_manifest.json').write_text(json.dumps(tm,indent=2))
    (destination/'manifest.json').write_text(json.dumps(dict(binary_structures=len(bm['structures']),
        ternary_structures=len(tm['structures']),no_vacuum=True,no_property_labels_created=True,
        production_MD_admitted=False),indent=2))
    print('Saved periodic geometries:',len(bm['structures']),'binary,',len(tm['structures']),'ternary')


if __name__=='__main__':main()
