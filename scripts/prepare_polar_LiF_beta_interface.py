"""Search atom-conserving (111) LiF surface compensation against ideal beta-Li3N."""
import json
from itertools import islice

import numpy as np
from pymatgen.analysis.interfaces.coherent_interfaces import CoherentInterfaceBuilder
from pymatgen.analysis.interfaces.zsl import ZSLGenerator
from pymatgen.analysis.structure_matcher import StructureMatcher
from pymatgen.core import Structure

from prepare_beta_halide_interface_geometry import (
    BETA_PLANES, FORMAL, OUT as BASE, ROOT, SCREEN, geometric_checks, sha, write_matched_triplet,
)


OUT = ROOT/"results/LiF111_beta_compensated_geometry_v1"


def geometry(rebuilt, coordinates):
    cell = rebuilt.lattice.matrix.copy()
    normal = np.cross(*cell[:2])
    normal /= np.linalg.norm(normal)
    labels = np.array(rebuilt.site_properties["interface_label"])
    z = coordinates@normal
    sub = labels=="substrate"
    film = ~sub
    coordinates[sub] += (.5-z[sub].min())*normal
    coordinates[film] += (max(coordinates[sub]@normal)+2.-z[film].min())*normal
    cell[2] += (max(coordinates@normal)-.5+15.-cell[2]@normal)*normal
    candidate = Structure(cell,[s.specie for s in rebuilt],coordinates,coords_are_cartesian=True,
                          site_properties={"interface_label":labels.tolist()})
    assert candidate.composition==rebuilt.composition and np.allclose(cell[:2],rebuilt.lattice.matrix[:2])
    return candidate,normal,labels


def compensation(interface, normal, labels, charges):
    sub = np.flatnonzero(labels=="substrate")
    z = interface.cart_coords@normal
    order = sub[np.argsort(z[sub])]
    layers = np.split(order,np.flatnonzero(np.diff(z[order])>1e-4)+1)
    plane_charges = np.array([charges[p].sum() for p in layers])
    spacing = np.diff([z[p].mean() for p in layers])
    if (len(layers)<2 or len(layers)%2 or plane_charges[0]==0
        or not np.array_equal(plane_charges,plane_charges[0]*(-1)**np.arange(len(layers)))
        or not np.allclose(spacing,spacing[0],atol=1e-5,rtol=0)):
        raise ValueError("LiF(111) does not have the expected strictly alternating planes")
    distance = interface.distance_matrix
    required = abs(plane_charges[0])/2
    candidates = []
    for plane, direction in ((layers[0],1),(layers[-1],-1)):
        assert np.all(np.abs(charges[plane])==1)
        for number in sorted({int(np.floor(required)),int(np.ceil(required))}):
            selected = [int(plane[0])] if number else []
            while len(selected)<number:
                selected.append(int(max((i for i in plane if i not in selected),
                                        key=lambda i:(min(distance[i,j] for j in selected),-i))))
            movement = direction*len(layers)*spacing[0]
            coordinates = interface.cart_coords.copy()
            coordinates[selected] += movement*normal
            candidates.append((selected,float(movement),coordinates))
    return plane_charges.tolist(),candidates


def main():
    base_raw = (BASE/"manifest.json").read_bytes()
    base = json.loads(base_raw)
    structural_sources = base["phase_sources"]
    for phase in ("LiF","beta_Li3N"):
        p = structural_sources[phase]
        assert sha((ROOT/p["audit_path"]).read_bytes())==p["audit_sha256"]
    lif,beta = (Structure.from_dict(structural_sources[phase]["conventional_structure"]) for phase in ("LiF","beta_Li3N"))
    OUT.mkdir(exist_ok=False)
    attempts=[]
    retained=[]
    for plane in BETA_PLANES:
        builder = CoherentInterfaceBuilder(substrate_structure=lif,film_structure=beta,
                    substrate_miller=(1,1,1),film_miller=plane,label_index=True,
                    zslgen=ZSLGenerator(max_area=240.,max_length_tol=.04,max_angle_tol=.03))
        if not builder.zsl_matches:continue
        for h in (7.,10.):
            for end in builder.terminations:
                variants = builder.get_interfaces(end,gap=2.,vacuum_over_film=15.,film_thickness=h,
                                                substrate_thickness=h,in_layers=False)
                for index, original in enumerate(islice(variants,8),1):
                    before = geometric_checks(original)
                    if before["atoms"]>SCREEN["max_atoms"] or any(before["formal_fragment_charges_e"].values()):
                        attempts.append(dict(beta_hkl=plane,nominal_thickness_A=h,termination=end,
                            match_index=index,initial_geometry=before,stage="size_or_formal_neutrality"))
                        continue
                    normal = np.cross(*original.lattice.matrix[:2])
                    normal /= np.linalg.norm(normal)
                    labels = np.array(original.site_properties["interface_label"])
                    charges = np.array([FORMAL[s.specie.symbol] for s in original])
                    plane_charges, variants = compensation(original,normal,labels,charges)
                    for indices, move, coords in variants:
                        candidate, normal, labels = geometry(original,coords)
                        projected = candidate.cart_coords@normal
                        dipoles = {part:float(charges[labels==part]@projected[labels==part]/before["area_A2"])
                                   for part in ("substrate","film")}
                        # Diagnostic strain is inherited: the compensation never changes the in-plane lattice.
                        quality = geometric_checks(candidate,coherent_strain=original.interface_properties["strain"])
                        assert np.isclose(projected[labels=="film"].min()-projected[labels=="substrate"].max(),2.)
                        assert np.isclose(quality["vacuum_A"],15.) and quality["atoms"]==len(original)
                        reasons = quality["geometry_screen_reasons"].copy()
                        if max(map(abs,dipoles.values()))>SCREEN["max_formal_dipole_density_e_A"]:
                            reasons.append("individual_fragment_dipole")
                        row = dict(beta_hkl=plane,nominal_thickness_A=h,termination=end,match_index=index,
                                   LiF_formal_plane_charges_e=plane_charges, relocated_substrate_atoms=indices,
                                   relocation_along_normal_A=move, per_fragment_dipole_per_area_e_A=dipoles,
                                   initial_geometry=before,compensated_geometry=quality,screen_reasons=reasons)
                        attempts.append(row)
                        if not reasons:
                            retained.append((candidate,row))
    retained.sort(key=lambda p:(len(p[0]),round(abs(p[1]["compensated_geometry"]["formal_dipole_per_area_e_A"]),8)))
    matcher = StructureMatcher(primitive_cell=False,scale=False,ltol=.001,stol=.005,angle_tol=.1)
    unique=[]
    for candidate,row in retained:
        if not any(row["beta_hkl"]==old["beta_hkl"] and matcher.fit(candidate,other) for other,old in unique):
            unique.append((candidate,row))
    selected=[]
    for plane in BETA_PLANES:
        for candidate,row in [item for item in unique if item[1]["beta_hkl"]==plane][:2]:
            folder=OUT/f"candidate_{len(selected)+1:02d}"
            selected.append(dict(row,inputs=write_matched_triplet(candidate,folder,root=OUT)))
    report = dict(source_geometry_manifest_sha256=sha(base_raw), halide_hkl=[1,1,1], attempts=attempts,
                  candidates=selected, geometric_pass_count=len(retained), geometry_match_distinct_count=len(unique),
                  scope="Atom-conserving terminal LiF ion redistribution. Residual formal dipole is retained "
                        "when the nearest half-plane count is not integral. Thin slabs are capacity probes; "
                        "no quantum energies, electronic polarization or material stability calculated.")
    (OUT/"manifest.json").write_text(json.dumps(report,indent=2,allow_nan=False),encoding="utf-8")
    print(json.dumps(dict(attempts=len(attempts),geometric_pass_count=len(retained),
          candidates=[dict(beta=r["beta_hkl"],atoms=r["compensated_geometry"]["atoms"],
            dipole=r["compensated_geometry"]["formal_dipole_per_area_e_A"]) for r in selected])))


if __name__=="__main__":
    main()
