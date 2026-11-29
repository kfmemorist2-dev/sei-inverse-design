"""Construct geometry controls for Li metal against the two candidate inner phases."""

import json
import sys
from itertools import islice, product
from pathlib import Path
from zipfile import ZipFile

import numpy as np
from pymatgen.analysis.interfaces.coherent_interfaces import CoherentInterfaceBuilder
from pymatgen.analysis.interfaces.zsl import ZSLGenerator
from pymatgen.core import Structure
from pymatgen.symmetry.analyzer import SpacegroupAnalyzer

from prepare_beta_halide_interface_geometry import FORMAL, OUT as BASE, ROOT, sha, write_matched_triplet
from prepare_polar_LiF_beta_interface import compensation, geometry


OUT = ROOT / "results/Li_metal_candidate_contacts_v1"
METAL_PLANES = ((1, 0, 0), (1, 1, 0), (1, 1, 1))
SURFACES = (("LiF", (1, 1, 1)), ("beta_Li3N", (0, 0, 1)))


def metal_reference():
    path = ROOT / "results/bulk_directional_elastic_v2/analysis.json"
    audit = path.read_bytes()
    row, = [m for m in json.loads(audit)["materials"] if m["phase"] == "Li"]
    receipt = row["source_archive"]
    raw = ROOT / "results/server_bundles" / receipt["file"]
    assert raw.stat().st_size == receipt["bytes"] and sha(raw.read_bytes()) == receipt["sha256"]
    with ZipFile(raw) as archive:
        prefix = "campaigns/bulk_pilot_v1/Li/elastic/"
        proof, = [m for m in row["raw_evidence"] if m["stage"] == "elastic"]
        assert sha(archive.read(prefix + "vasprun.xml")) == proof["XML_sha256"]
        payload = archive.read(prefix + "POSCAR")
    parent = SpacegroupAnalyzer(Structure.from_str(payload.decode(), fmt="poscar"), symprec=.01)
    assert parent.get_space_group_number() == 229
    return parent.get_conventional_standard_structure(), dict(
        audit_sha256=sha(audit), archive_sha256=receipt["sha256"], relaxed_parent_POSCAR_sha256=sha(payload))


def screen(phase, plane, metal, metal_plane, film_cell, output):
    builder = CoherentInterfaceBuilder(substrate_structure=film_cell, film_structure=metal,
                substrate_miller=plane, film_miller=metal_plane, label_index=True,
                zslgen=ZSLGenerator(max_area=240., max_length_tol=.04, max_angle_tol=.03))
    attempts, retained = [], []
    for term in builder.terminations if builder.zsl_matches else ():
        found = builder.get_interfaces(term, gap=2.1, vacuum_over_film=15., film_thickness=10.,
                                       substrate_thickness=10., in_layers=False)
        for index, model in enumerate(islice(found, 8), 1):
            labels = np.asarray(model.site_properties["interface_label"])
            sub = labels == "substrate"
            charges = np.array([FORMAL[s.specie.symbol] if keep else 0 for s, keep in zip(model, sub, strict=True)])
            cell = model.lattice.matrix
            normal = np.cross(*cell[:2])
            area = float(np.linalg.norm(normal))
            normal /= area
            strain = float(np.abs(np.linalg.eigvalsh(model.interface_properties["strain"])).max())
            record = dict(termination=term, match_index=index, atoms=len(model), area_A2=area, Li_metal_strain=strain)
            reasons = []
            if charges.sum() != 0:
                reasons.append("nonneutral_inorganic_fragment")
            if strain > .05:
                reasons.append("metal_in_plane_strain")
            if len(model) > 260:
                reasons.append("atom_budget")
            if reasons:
                attempts.append(dict(record, rejections=reasons))
                continue
            if phase == "LiF":
                _, variants = compensation(model, normal, labels, charges)
            else:
                variants = [([], 0., model.cart_coords.copy())]
            for modified, _, coords in variants:
                registry = [(0., 0.)] if not modified else product((0., .125, .25, .375, .5, .625, .75, .875), repeat=2)
                closest = None
                for shift in registry:
                    trial = coords.copy()
                    if modified:
                        trial[modified] += np.asarray(shift) @ cell[:2]
                    candidate, axis, _ = geometry(model, trial)
                    d = candidate.distance_matrix.copy()
                    np.fill_diagonal(d, np.inf)
                    score = float(d.min())
                    if closest is None or score > closest[0]:
                        closest = (score, candidate, d, shift, axis)
                minimum, candidate, d, shift, axis = closest
                dipole = float(charges @ (candidate.cart_coords @ axis) / area)
                reasons = []
                if abs(dipole) > .05:
                    reasons.append("inorganic_formal_normal_dipole")
                if minimum < 1.2:
                    reasons.append("periodic_contact_distance")
                if phase == "LiF" and not modified:
                    reasons.append("uncompensated_polar_termination")
                row = dict(record, relocated_inorganic_ions=modified, formal_dipole_e_A=dipole,
                           relocated_layer_registry_fractional_xy=shift,
                           minimum_distance_A=minimum, cross_contact_distance_A=float(d[np.ix_(sub, ~sub)].min()),
                           rejections=reasons)
                attempts.append(row)
                if not reasons:
                    retained.append((candidate, row))
    retained.sort(key=lambda item: (item[1]["atoms"], item[1]["Li_metal_strain"], abs(item[1]["formal_dipole_e_A"])))
    tag = f"{phase}_{''.join(map(str, plane))}_Li_{''.join(map(str, metal_plane))}"
    selected = [dict(row, inputs=write_matched_triplet(model, output / tag / f"candidate_{i:02d}", root=output))
                for i, (model, row) in enumerate(retained[:2], 1)]
    return dict(tag=tag, phase=phase, plane=plane, Li_plane=metal_plane, match_count=len(builder.zsl_matches),
                attempts=attempts, selected=selected)


def main(output):
    metal, proof = metal_reference()
    manifest = (BASE / "manifest.json").read_bytes()
    sources = json.loads(manifest)["phase_sources"]
    output.mkdir()
    outcomes = []
    for phase, plane in SURFACES:
        source = sources[phase]
        assert sha((ROOT / source["audit_path"]).read_bytes()) == source["audit_sha256"]
        for metal_plane in METAL_PLANES:
            outcomes.append(screen(phase, plane, metal, metal_plane,
                                   Structure.from_dict(source["conventional_structure"]), output))
    report = dict(metal_reference=proof, source_inorganic_manifest_sha256=sha(manifest),
                  contact_energies_calculated=False, direct_Li_stability_verified=False,
                  scope="Initial coherent slab geometry with matched fragment references and formal ionic screening.",
                  cases=outcomes)
    (output / "manifest.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    for row in outcomes:
        print(row["tag"], row["match_count"], len(row["attempts"]), len(row["selected"]))


if __name__ == "__main__":
    main(Path(sys.argv[1]) if len(sys.argv) > 1 else OUT)
