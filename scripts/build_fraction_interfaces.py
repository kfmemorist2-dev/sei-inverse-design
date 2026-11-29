"""Integer-layer binary structures, with explicit nominal volume fractions.

Only geometry is generated. No constituent property averaging or MD labels.
"""
from pathlib import Path
import hashlib
import json
import math
import numpy as np
from monty.json import MontyEncoder
from pymatgen.core import Structure
from pymatgen.symmetry.analyzer import SpacegroupAnalyzer
from pymatgen.analysis.interfaces.coherent_interfaces import CoherentInterfaceBuilder
from pymatgen.analysis.interfaces.zsl import ZSLGenerator

ROOT=Path(__file__).resolve().parents[1]
OXI={'Li':1,'F':-1,'S':-2}


def phase_audit(s,volume_per_formula):
    labels=np.array(s.site_properties['interface_label'])
    normal=np.cross(*s.lattice.matrix[:2]);area=float(np.linalg.norm(normal));normal/=area
    heights=s.cart_coords@normal
    q=np.array([OXI[site.specie.symbol] for site in s])
    phases={}
    for label,phase,anion,li in [('substrate','LiF','F',1),('film','Li2S','S',2)]:
        idx=np.flatnonzero(labels==label)
        species=[s[int(i)].specie.symbol for i in idx]
        units=species.count(anion)
        if not units or species.count('Li')!=li*units or len(idx)!=(li+1)*units:
            raise ValueError('Phase stoichiometry mismatch')
        charge=float(q[idx].sum())
        dipole=float(q[idx]@(heights[idx]-heights[idx].mean()))
        phases[phase]=dict(formula_units=units,nominal_bulk_reference_volume_A3=units*volume_per_formula[phase],
            atoms=len(idx),height_A=float(np.ptp(heights[idx])),formal_charge_e=charge,
            formal_normal_dipole_density_e_per_A=dipole/area,site_indices=idx.tolist())
    volume=sum(v['nominal_bulk_reference_volume_A3'] for v in phases.values())
    for phase,row in phases.items():row['nominal_volume_fraction']=row['nominal_bulk_reference_volume_A3']/volume
    distances=s.distance_matrix;np.fill_diagonal(distances,np.inf)
    period=abs(float(s.lattice.matrix[2]@normal))
    z=np.sort(np.mod(heights,period));gaps=np.diff(np.r_[z,z[0]+period])
    return dict(phases=phases,atoms=len(s),area_A2=area,
        minimum_periodic_distance_A=float(distances.min()),external_gap_A=float(gaps.max()),
        total_formal_charge_e=float(q.sum()))


def main():
    dest=ROOT/'campaigns/mixture_geometry_v1/LiF_Li2S_101_101';dest.mkdir(parents=True,exist_ok=True)
    if (dest/'manifest.json').exists():raise RuntimeError('Existing geometry campaign is immutable; use a new version')
    source={phase:ROOT/f'results/server_snapshots/{phase}/CONTCAR' for phase in ['LiF','Li2S']}
    bulk={phase:Structure.from_file(path) for phase,path in source.items()}
    per_formula={phase:s.volume/(s.composition['F'] if phase=='LiF' else s.composition['S']) for phase,s in bulk.items()}
    standard={phase:SpacegroupAnalyzer(s,symprec=.01).get_conventional_standard_structure() for phase,s in bulk.items()}
    builder=CoherentInterfaceBuilder(substrate_structure=standard['LiF'],film_structure=standard['Li2S'],
        substrate_miller=(1,0,1),film_miller=(1,0,1),label_index=True,
        zslgen=ZSLGenerator(max_area=200,max_length_tol=.03,max_angle_tol=.01))
    termination=builder.terminations[0]
    def build(ns,nf):
        # First ZSL match only: identical lateral supercell across all fractions.
        return next(builder.get_interfaces(termination,film_thickness=nf,substrate_thickness=ns,
            in_layers=True,gap=2,vacuum_over_film=15))
    base=phase_audit(build(4,4),per_formula)
    units_per_layer={phase:row['formula_units']/4 for phase,row in base['phases'].items()}
    records=[]
    for tenth in range(1,10):
        target=tenth/10
        pairs=[]
        for ns in range(2,65):
            for nf in range(2,65):
                na=ns*units_per_layer['LiF'];nb=nf*units_per_layer['Li2S']
                atoms=round(2*na+3*nb)
                fraction=na*per_formula['LiF']/(na*per_formula['LiF']+nb*per_formula['Li2S'])
                error=abs(fraction-target)
                if atoms<=512 and error<=.01:pairs.append((atoms,error,ns,nf))
        accepted=None
        for _,_,ns,nf in sorted(pairs):
            structure=build(ns,nf);audit=phase_audit(structure,per_formula)
            if min(row['height_A'] for row in audit['phases'].values())<10:continue
            if any(abs(row['formal_charge_e'])>1e-6 or abs(row['formal_normal_dipole_density_e_per_A'])>.05 for row in audit['phases'].values()):continue
            if audit['minimum_periodic_distance_A']<1.5 or audit['external_gap_A']<14.9:continue
            actual=audit['phases']['LiF']['nominal_volume_fraction']
            if abs(actual-target)>.01:raise ValueError('Layer prediction and actual stoichiometry disagree')
            accepted=(structure,ns,nf);break
        if accepted is None:raise ValueError(f'No admissible geometry for target {target}')
        original,ns,nf=accepted
        for registry,shift in enumerate([(0.,0.),(.25,.25),(.5,0.)]):
            s=original.copy()
            indices=[i for i,label in enumerate(s.site_properties['interface_label']) if label=='film']
            s.translate_sites(indices,[shift[0],shift[1],0],frac_coords=True,to_unit_cell=True)
            audit=phase_audit(s,per_formula)
            if audit['minimum_periodic_distance_A']<1.5:raise ValueError('Registry collision')
            case=f'LiF_{tenth:02d}0pct_registry{registry}'
            folder=dest/case;folder.mkdir(exist_ok=False)
            structure_file=folder/'structure.json'
            structure_file.write_text(json.dumps(s.as_dict(),cls=MontyEncoder,indent=2),encoding='utf-8')
            s.to(filename=str(folder/'structure.cif'))
            record=dict(case=case,target_nominal_LiF_volume_fraction=target,
                achieved_nominal_LiF_volume_fraction=audit['phases']['LiF']['nominal_volume_fraction'],
                film_Li2S_layers=nf,substrate_LiF_layers=ns,film_registry_fractional_ab=shift,
                structure_sha256=hashlib.sha256(structure_file.read_bytes()).hexdigest(),
                strain_von_mises=float(s.interface_properties['von_mises_strain']),
                strain_tensor=s.interface_properties['strain'].tolist(),audit=audit,
                status='geometry_only_requires_DFT_or_domain_validated_potential',
                electronic_charge=None,DFT_energy_eV=None,Cij_GPa=None,migration_barrier_eV=None,
                cleavage_work_J_m2=None,fracture_toughness=None)
            (folder/'metadata.json').write_text(json.dumps(record,indent=2),encoding='utf-8');records.append(record)
        print(f'{target:.1f}: actual={actual:.6f}, atoms={len(original)}, layers={ns}/{nf}, 3 registries')
    manifest=dict(phases=['LiF','Li2S'],Miller_indices_conventional=[[1,0,1],[1,0,1]],
        source_files={str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in source.values()},
        reference_volume_A3_per_formula=per_formula,termination=termination,
        constraints=dict(target_fraction_tolerance_absolute=.01,max_atoms=512,min_phase_height_A=10,
            initial_gap_A=2,vacuum_A=15,max_lattice_length_mismatch=.03,max_match_area_A2=200),
        structures=records,computed_property_labels=0,DFT_or_MD_run=False,
        fraction_definition='Phase formula-unit counts times unstrained DFT bulk formula volume, excluding vacuum; nominal, not a spatial partition of interface volume',
        limitations=['Single coherent orientation and lateral match','Li2S film strained to LiF substrate',
            'Unrelaxed geometries; not equilibrium phases or physical property predictions',
            'Three registry shifts are deterministic variants, not independent random microstructure seeds',
            'No Li electrode; no ternary structure or polycrystal yet'])
    (dest/'manifest.json').write_text(json.dumps(manifest,indent=2),encoding='utf-8')
    print('Saved',len(records),'atomistic geometries; zero property labels')


if __name__=='__main__':main()
