"""Separate reconstructed-interface candidates; never relabel original paper inputs."""
from pathlib import Path
from datetime import datetime,timezone
import hashlib
import itertools
import json
import numpy as np
from monty.serialization import loadfn,dumpfn
from pymatgen.core import Structure
from prepare_paper_Ag2S_interfaces import geometry_audit
from polar_layer_compensation import component_layers,selected_patterns,compensated_coordinates
ROOT=Path(__file__).resolve().parents[1]
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def main():
    base=ROOT/'campaigns/paper_Ag2S_interface_geometry_v3';source=json.loads((base/'manifest.json').read_text())
    out=ROOT/'campaigns/paper_compensated_interface_geometry_v2';out.mkdir(exist_ok=False);rows=[];seen={};unresolved=[]
    for pair in source['pairs']:
        if pair['pair']!='Li2S_Ag2S' or not pair['candidates']:continue
        original=pair['candidates'][0];path=base/original['file']
        if sha(path)!=original['structure_sha256']:raise ValueError('Original orientation geometry changed')
        parent=loadfn(path);baseline=geometry_audit(parent)
        components={label:component_layers(parent,label) for label in ['substrate','film']}
        options={}
        for label in components:
            for kind in ['cation','anion']:
                try:options[label,kind]=selected_patterns(parent,components[label],kind)
                except ValueError as exc:
                    if str(exc)!='No integer half-plane-charge relocation':raise
                    options[label,kind]=[]
                    unresolved.append(dict(source_candidate=original['file'],component=label,kind=kind,
                        reason='Half-plane formal charge cannot be represented by an integer number of selected ions in this lateral cell; requires a larger surface cell, not partial atoms.'))
        for sub_kind,film_kind in itertools.product(['cation','anion'],repeat=2):
            for si,sp in enumerate(options['substrate',sub_kind]):
                for fi,fp in enumerate(options['film',film_kind]):
                    schemes=dict(substrate=sub_kind,film=film_kind);patterns=dict(substrate=sp,film=fp)
                    cart,cell,moves=compensated_coordinates(parent,components,schemes,patterns)
                    candidate=Structure(cell,[site.specie for site in parent],cart,coords_are_cartesian=True,
                        site_properties={'interface_label':parent.site_properties['interface_label']},to_unit_cell=True)
                    if candidate.composition!=parent.composition or not np.allclose(cell[:2],parent.lattice.matrix[:2],atol=1e-9,rtol=0):raise ValueError('Reconstruction changed stoichiometry/in-plane matching')
                    audit=geometry_audit(candidate)
                    if abs(audit['vacuum_gap_A']-baseline['vacuum_gap_A'])>1e-6:raise ValueError('Vacuum changed during normal reconstruction')
                    labels=candidate.site_properties['interface_label'];normal=components['substrate']['normal']
                    heights={label:[site.coords@normal for i,site in enumerate(candidate) if labels[i]==label] for label in components}
                    gap=float(min(heights['film'])-max(heights['substrate']))
                    if abs(gap-source['settings']['initial_gap_A'])>1e-6:raise ValueError('Initial material gap changed')
                    identifier=pair['search_tier']['name']+'_'+sub_kind+'_'+film_kind+'_'+str(si)+'_'+str(fi)
                    target=out/(identifier+'.json');dumpfn(candidate,target)
                    # Recompute after exact serialization/readback; no loose site/property conversion.
                    readback=loadfn(target)
                    if readback.composition!=candidate.composition or geometry_audit(readback)!=audit:raise ValueError('Serialized geometry audit differs')
                    fingerprint=hashlib.sha256(json.dumps(dict(symbols=[site.specie.symbol for site in candidate],
                        cell=np.round(cell,9).tolist(),fractional=np.round(candidate.frac_coords%1,9).tolist()),sort_keys=True).encode()).hexdigest()
                    duplicate=seen.get(fingerprint);seen.setdefault(fingerprint,identifier)
                    rows.append(dict(id=identifier,file=target.name,structure_sha256=sha(target),source_structure_sha256=sha(path),
                        source_candidate=original['file'],paper_orientations=pair['paper_orientations'],
                        source_original_geometry=baseline,geometry=audit,schemes=schemes,patterns=patterns,moved_atoms=moves,
                        original_atoms_removed_or_added=0,component_stoichiometry_preserved=True,initial_gap_A=gap,
                        maximum_absolute_principal_Green_strain=original['maximum_absolute_principal_Green_strain'],
                        exact_coordinate_duplicate_of=duplicate,DFT_submitted=False,relaxed_interface_stability_verified=False,
                        electronic_polarization_verified=False,author_original_interface_recovered=False,
                        boundary='reconstructed_finite_slab_with_explicit_15A_vacuum',
                        source_parent_scope='same original independently relaxed parents as geometry_v3; later stricter parent tensors not transferred'))
    report=dict(created_utc=datetime.now(timezone.utc).isoformat(),source_manifest_sha256=sha(base/'manifest.json'),candidates=rows,unresolved_integer_reconstructions=unresolved,
        source_method='Explicit atom-conserving relocation of half the terminal-plane formal charge across each even alternating-plane component; derived algebraically, not claimed as an author method.',
        primary_background_sources=['https://github.com/materialsproject/pymatgen-core/blob/main/src/pymatgen/core/surface.py','https://arxiv.org/abs/1706.01947'],
        background_scope='Formal plane-charge geometry motivates candidate construction. Ionic/electrolyte half-charge literature is not a DFT validation of these Ag2S interfaces.',
        formal_charge_model_is_DFT_charge_density=False,property_labels_created=0,chemical_stability_or_termination_search_complete=False)
    (out/'manifest.json').write_text(json.dumps(report,indent=2,allow_nan=False));(out/'executed_preparer.py').write_bytes(Path(__file__).read_bytes())
    print(json.dumps(dict(output=str(out.relative_to(ROOT)),candidates=len(rows),geometric_passes=sum(r['geometry']['geometric_screen_passed'] for r in rows),
        largest_absolute_formal_dipole_density=max(abs(r['geometry']['formal_dipole_density_e_A']) for r in rows),DFT_labels_created=0)))

if __name__=='__main__':main()
