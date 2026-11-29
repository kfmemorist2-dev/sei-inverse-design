"""Bind dual-carrier design requirements to the same SEI and audit sampled gaps."""

import hashlib
import json
import sqlite3
import zipfile
from contextlib import closing
from pathlib import Path

import numpy as np

from compare_sei_3d import conductivity

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
SOURCE = RESULTS / "ternary_partial_channel_blockage_v1/comparison.json"
PHASES = RESULTS / "ternary_LiF_beta_Li3N_Li2O_v1/comparison.json"
ELECTRONIC = RESULTS / "sei_electron_leakage_v9/summary.json"
DB = RESULTS / "crystal_database_v1/sei_crystal_phases.sqlite"
OUT = RESULTS / "joint_SEI_ion_electron_requirements_v1"


def sha(payload):
    return hashlib.sha256(payload).hexdigest()


def sampled_gaps(phases):
    audits = {}
    records = []
    with closing(sqlite3.connect(DB.as_uri() + "?mode=ro", uri=True)) as db:
        for row in phases:
            calculation = row["calculation"] + ":parent_electronic"
            entry = db.execute(
                """SELECT c.single_phase_id,c.source_audit_path,c.source_audit_sha256,
                          p.geometry_id,p.value_json,p.unit,p.quality_scope,
                          p.multiobjective_ranking_admitted,e.raw_structure_sha256
                   FROM calculation_record c JOIN property_observation p ON p.calculation_id=c.id
                   JOIN calculation_geometry e ON e.id=p.geometry_id
                   WHERE c.id=? AND p.quantity='integer_filling_indirect_gap_eV'""",
                (calculation,),
            ).fetchone()
            phase, name, digest, geometry, value, unit, quality, admitted, structure_hash = entry
            if phase != row["phase_id"] or unit != "eV" or admitted or quality != (
                "sampled_eigenvalues_only_no_gap_convergence_or_insulation_admission"
            ):
                raise ValueError(f"Unexpected sampled-gap scope: {calculation}")
            if name not in audits:
                payload = (ROOT / name).read_bytes()
                assert sha(payload) == digest
                audits[name] = json.loads(payload)["audits"]
            raw = next(item for item in audits[name] if item["elastic_parent_calculation_id"] == row["calculation"])
            assert structure_hash == raw["actual_parent_raw_sha256"] and raw["all_SCF_steps_passed"]
            reference = raw["source_archive"]
            bundle = RESULTS / "server_bundles" / reference["file"]
            assert bundle.stat().st_size == reference["bytes"] and sha(bundle.read_bytes()) == reference["sha256"]
            with zipfile.ZipFile(bundle) as archive:
                assert sha(archive.read(raw["XML_member"])) == raw["XML_sha256"]
                assert sha(archive.read(raw["parent_member"])) == structure_hash
            gap = float(json.loads(value))
            assert gap == raw["observations"]["integer_filling_indirect_gap_eV"]
            records.append(dict(phase_id=phase, calculation_id=calculation, geometry_id=geometry,
                                sampled_indirect_gap_eV=gap, kmesh=raw["method"]["kmesh"],
                                source_audit=name, source_audit_sha256=digest, XML_sha256=raw["XML_sha256"],
                                raw_archive=reference, scope=quality, electron_sigma_S_cm=None))
    return records


def barrier_requirements(outer_ceiling, ionic_floor, divider_count):
    results = []
    masks = []
    for footprint in (1, 2):
        for depth in (0, 2, 3, 4):
            if not depth and footprint != 1:
                continue
            mask = np.zeros((4, divider_count, divider_count), dtype=bool)
            mask[:depth, :footprint, :footprint] = True
            masks.append(mask)
            contrasts = (1e2, 1e4, 1e6) if depth else (1,)
            for contrast in contrasts:
                material = np.where(mask, contrast, 1.0)
                factor = conductivity(material, axis=0)
                assert 1 / np.mean(1 / material) * (1 - 1e-7) <= factor <= material.mean() * (1 + 1e-7)
                area = (footprint / divider_count) ** 2 if depth else 0
                # Each vertical footprint path is a guaranteed subset of the
                # network. Omitting its lateral connections gives a lower bound.
                resistance_fraction = (4 - depth + depth / contrast) / 4
                parallel_lower = (1 - area) + area / resistance_fraction
                assert factor >= parallel_lower * (1 - 1e-7)
                if depth in (0, 4):
                    assert np.isclose(factor, parallel_lower, rtol=1e-9)
                sigma = outer_ceiling / factor
                results.append(dict(mask_index=len(masks)-1, penetrated_outer_voxel_layers=depth,
                                    footprint_area_fraction=area, bypass_to_outer_sigma_contrast=contrast,
                                    outer_barrier_effective_to_matrix_electronic_sigma=factor,
                                    sufficient_outer_matrix_electronic_sigma_ceiling_S_cm=sigma,
                                    ratio_implied_by_separate_ionic_floor_and_electronic_ceiling=ionic_floor / sigma))
    return results, masks


def main():
    payloads = {path.relative_to(ROOT).as_posix(): sha(path.read_bytes()) for path in (SOURCE, PHASES, DB, ELECTRONIC)}
    ionic = json.loads(SOURCE.read_bytes())
    upstream = json.loads(PHASES.read_bytes())
    assert ionic["source_model_sha256"] == payloads[PHASES.relative_to(ROOT).as_posix()]
    electro = json.loads(ELECTRONIC.read_bytes())
    gaps = sampled_gaps(upstream["phase_elastic_evidence"])
    conditions = ionic["test_conditions"]
    voltage = electro["assumed_electronic_bias_V"]
    leakage_fraction = electro["assumed_leakage_fraction"]
    allowable_current = ionic["current_mA_cm2"] * 1e-3 * leakage_fraction
    outer_ceiling = allowable_current * conditions["outer_nm"] * 1e-7 / voltage
    whole_film_ceiling = allowable_current * (conditions["inner_nm"] + conditions["outer_nm"]) * 1e-7 / voltage
    assert np.isclose(outer_ceiling, electro["sufficient_continuous_outer_electronic_sigma_ceiling_S_cm"], rtol=1e-12, atol=0)
    assert np.isclose(whole_film_ceiling, electro["max_effective_film_sigma_S_cm_for_assumed_budget"], rtol=1e-12, atol=0)
    joint = []
    for key, intact in (("0", 8), ("127", 1), ("255", 0)):
        row = ionic["fixed_geometry_16_voxel_refinements"][key]
        for local, requirement in row["explicit_outer_conductivity_requirements"].items():
            ionic_floor = requirement["required_outer_sigma_for_ASR_budget_S_cm"]
            joint.append(dict(mask_id=int(key), intact_columns=intact,
                              sum_imposed_terminal_ASR_ohm_cm2=float(local),
                              modeled_outer_ionic_sigma_at_ASR_budget_S_cm=ionic_floor,
                              outer_electronic_sigma_ceiling_S_cm_with_continuous_barrier=outer_ceiling,
                              ratio_implied_by_separate_ionic_floor_and_electronic_ceiling=ionic_floor / outer_ceiling if ionic_floor else None,
                              ionic_budget_met_somewhere_in_tested_range=requirement["ASR_budget_met_somewhere_in_tested_range"]))

    floor = next(row["modeled_outer_ionic_sigma_at_ASR_budget_S_cm"] for row in joint
                 if row["intact_columns"] == 8 and row["sum_imposed_terminal_ASR_ohm_cm2"] == 2)
    scenarios, masks = barrier_requirements(outer_ceiling, floor, 16)
    OUT.mkdir(exist_ok=True)
    model = OUT / "outer_barrier_masks_zyx.npz"
    np.savez_compressed(model, conductive_residue=np.asarray(masks), voxel_length_nm=5)
    rows = dict(
        upstream_hashes=payloads, matched_model_thickness_nm=[conditions["inner_nm"], conditions["outer_nm"]],
        ionic_budget_ohm_cm2=conditions["film_budget_ohm_cm2"],
        assumed_electronic_test_bias_V=voltage, assumed_fractional_leakage_budget=leakage_fraction,
        assumed_max_electronic_current_A_cm2=allowable_current,
        necessary_whole_film_effective_electronic_sigma_ceiling_S_cm=whole_film_ceiling,
        sufficient_electronic_sigma_ceiling_for_intact_outer_S_cm=outer_ceiling,
        joint_requirements_for_intact_outer=joint,
        optional_penetration_sensitivity=scenarios, outer_barrier_mask_archive=model.name,
        outer_barrier_mask_archive_sha256=sha(model.read_bytes()), scoped_sampled_gaps=gaps,
        electronic_bound_scope="Outer-only upper leakage bound with the entire inner domain idealized as "
                               "equipotential and electronic contacts ideal. Linear Ohmic scenario, "
                               "with no tunnelling, reduction kinetics, or defect injection.",
        penetration_scope="Separate electronic sensitivity with oxide/metal not presumed formed. Ionic thresholds "
                          "are for an intact outer layer; the modified outer masks are not recomputed ionic cases.",
        measured_outer_material=None, verified_electronic_leakage=None, qualified_candidates=0,
    )
    (OUT / "requirements.json").write_text(json.dumps(rows, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(f"{len(gaps)} phase-gap raw archives matched; {len(joint)} ionic/contact cases; {len(scenarios)} electronic barrier scenarios")


if __name__ == "__main__":
    main()
