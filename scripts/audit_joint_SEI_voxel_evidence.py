"""Join elastic and ionic scenarios only where the geometry and phase assignments match."""

import hashlib
import json
import sqlite3
from contextlib import closing
from pathlib import Path

import numpy as np
from scipy.ndimage import label

from expand_sei_composite_search import models

ROOT = Path(__file__).resolve().parents[1]
EXPANDED = ROOT / "results/sei_expanded_composite_v2"
SOURCE = EXPANDED / "expanded_candidates.sqlite"
CONTACT = ROOT / "results/sei_contact_screen_20261120/contact_flags.sqlite"
OUT = ROOT / "results/joint_SEI_voxel_evidence_v1.json"
LIF = "COD:9008667"
BETA = "project_polymorph:beta_Li3N_ideal"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_only(path):
    return closing(sqlite3.connect(path.as_uri() + "?mode=ro", uri=True))


def face_spans(mask, axis):
    components, _ = label(mask)
    first = np.take(components, 0, axis)
    last = np.take(components, -1, axis)
    return bool(np.any(np.intersect1d(first, last) > 0))


def contact_flags(db, exposed):
    results = {}
    for phase, fraction in exposed.items():
        row = db.execute(
            "SELECT evidence_json, evidence_scope FROM catalog_phase_contact WHERE phase_id = ?", (phase,),
        ).fetchone()
        hits = json.loads(row[0]) if row else []
        results[phase] = dict(area_fraction=fraction,
            flagged_witnesses=[hit for hit in hits if hit["evidence_scope"] == "matched_periodic_geometry"],
            contextual_witnesses=[hit for hit in hits if hit["evidence_scope"] != "matched_periodic_geometry"],
            status=row[1] if row and hits else "no_verified_contact_stability")
    return results


def pareto(records):
    def scores(row):
        return (-row["E_z_GPa"], row["scenario_ASR_z_ohm_cm2"], row["worst_in_plane_ionic_sheet_ohm_sq"])

    values = np.array([scores(row) for row in records])
    front = []
    for row, score in zip(records, values, strict=True):
        equal = np.isclose(values, score, rtol=1e-8, atol=0)
        better = (values < score) & ~equal
        if not np.any(np.all(better | equal, axis=1) & np.any(better, axis=1)):
            front.append(row["design_id"])
    return front


def main():
    target = json.loads((ROOT / "config/sei_inverse_targets_v1.json").read_bytes())
    budget = target["sei_polarization_budget_mV"] / target["current_density_mA_cm2"]
    records = []
    with read_only(SOURCE) as db, read_only(CONTACT) as contact:
        elastic_count, = db.execute("SELECT count(*) FROM voxel_elastic").fetchone()
        ionic = {}
        for identifier, topology, fraction, asr, evidence_json in db.execute(
            """SELECT id, topology, fraction, ASR_z, evidence_json FROM transport_scenario
               WHERE nitride = 'beta_Li3N' AND json_extract(evidence_json, '$.inner_thickness_nm') = 80"""
        ):
            evidence = json.loads(evidence_json)
            path = evidence["voxel_file"]
            if path in ionic:
                raise ValueError(f"Ambiguous transport scenario for {path}")
            ionic[path] = (identifier, topology, fraction, asr, evidence)
        for identifier, evidence_json in db.execute("SELECT id, evidence_json FROM voxel_elastic ORDER BY id"):
            elastic = json.loads(evidence_json)
            if elastic["voxel_label_map"] != [LIF, BETA]:
                continue
            voxel_file = elastic["voxel_file"]
            transport_id, topology, fraction, asr, transport = ionic[voxel_file]
            if (elastic["topology"], elastic["fraction"]) != (topology, fraction):
                raise ValueError(f"Conflicting structural descriptors: {identifier}")
            path = EXPANDED / voxel_file
            with np.load(path, allow_pickle=False) as source:
                voxels = source["phase_index_zyx"]
                assert source["labels"].tolist() == ["LiF", "Li3N_scenario"]
            assert voxels.shape == (8, 8, 8) and set(np.unique(voxels)) == {0, 1}
            width = round(fraction * 8)
            # The archived elastic solver builds the geometry with this same
            # deterministic generator. Recompute the mask to bind the matching.
            assert np.array_equal(models(8, width, 20261118)[topology], voxels)
            assert float(voxels.mean()) == fraction
            spans = {direction: face_spans(voxels, axis) for direction, axis in (("x", 2), ("y", 1), ("z", 0))}
            assert spans["z"] == transport["z_percolates"]
            tensor = np.array(elastic["Cij_GPa"])
            assert np.allclose(tensor, tensor.T, atol=1e-8, rtol=0) and np.linalg.eigvalsh(tensor).min() > 0
            modulus = 1 / np.diag(np.linalg.inv(tensor))[:3]
            assert np.allclose(modulus, elastic["E_xyz_GPa"], atol=1e-9, rtol=0)
            assert np.isclose(asr, 80e-7 / transport["sigma_Li_xyz_S_cm"]["z"], rtol=1e-10)
            inner_z = float(modulus[2])
            inner_face_beta = float(voxels[0].mean())
            exposed = {p: f for p, f in ((LIF, 1 - inner_face_beta), (BETA, inner_face_beta)) if f > 0}
            film = db.execute(
                """SELECT assumed_outer_sigma, assumed_interface_ASR, film_ASR, passes_budget
                   FROM film_sensitivity WHERE inner_id = ? ORDER BY assumed_outer_sigma, assumed_interface_ASR""",
                (transport_id,),
            ).fetchall()
            assert len(film) == 12
            for sigma, interface, total, passed in film:
                assert np.isclose(total, asr + 20e-7 / sigma + interface, rtol=1e-12)
                assert bool(passed) == bool(total <= budget)
            reference = next(row for row in film if row[:2] == (4e-7, 2.0))
            left = budget - asr - 2.0
            records.append(dict(
                design_id=identifier, transport_scenario_id=transport_id, topology=topology,
                voxel_file=voxel_file, voxel_sha256=sha(path), phase_ids=[LIF, BETA],
                beta_volume_fraction=fraction, finite_face_connectivity_xyz=spans,
                E_xyz_GPa=modulus.tolist(), E_z_GPa=inner_z, scenario_ASR_z_ohm_cm2=asr,
                worst_in_plane_ionic_sheet_ohm_sq=max(transport["in_plane_sheet_resistance_ohm_sq"].values()),
                reference_film_ASR_ohm_cm2=reference[2],
                minimum_outer_sigma_at_contact_ASR_2_S_cm=20e-7 / left if left > 0 else None,
                film_scenarios_passing=sum(row[3] for row in film),
                passes_exploratory_inner_and_reference_film=bool(
                    spans["z"] and inner_z >= target["inner_min_GPa"] and reference[3]
                ),
                Li_face_contact_witnesses=contact_flags(contact, exposed),
                fracture_toughness=None, wet_outer_elastic_properties=None, electronic_conductivity=None,
                verified_ionic_conductivity=None, qualified=False,
            ))
    assert len(records) == 21
    feasible = [row for row in records if row["passes_exploratory_inner_and_reference_film"]]
    nominal = [row for row in feasible if row["beta_volume_fraction"] == 0.125]
    result = dict(
        scope="Exact match of identical 8^3 voxel geometry. Elasticity uses perfect bonding and ideal bulk phase "
              "parameters. Ionic values are legacy scalar literature-input scenarios, including a separate bulk "
              "beta sample. Contact flags are limited selected reaction witnesses.",
        input_database_sha256=sha(SOURCE), contact_database_sha256=sha(CONTACT),
        criteria=dict(inner_thickness_nm=80, hypothetical_outer_thickness_nm=20, inner_E_z_min_GPa=target["inner_min_GPa"],
                      reference_outer_sigma_S_cm=4e-7, reference_interface_ASR_ohm_cm2=2,
                      film_budget_ohm_cm2=budget, requires_finite_beta_thickness_spanning=True),
        matched_design_count=len(records), scenario_pass_count=len(feasible),
        matched_pareto_ids=pareto(feasible) if feasible else [],
        nominal_12p5_percent_pareto_ids=pareto(nominal) if nominal else [],
        elastic_only_records_without_same_phase_transport=elastic_count - len(records),
        fully_qualified_count=sum(row["qualified"] for row in records), designs=records,
    )
    OUT.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(f"{len(records)} matched, {len(feasible)} pass the modeled gates, {len(nominal)} at 12.5 vol%")


if __name__ == "__main__":
    main()
