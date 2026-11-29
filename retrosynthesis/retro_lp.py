"""Local V0 composition fixtures for the proposed LiF/β-Li3N inner layer."""

import hashlib
import json
import math
import sqlite3
from collections import Counter
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

HERE = Path(__file__).resolve().parent
PROJECT = HERE.parent / "sei_inverse_design"
PHASES = {
    "LiF_rocksalt": ("DFT:LiF:original_native:b20db892444c8dcf", {"Li": 1, "F": 1}),
    "Li3N_beta_ideal": ("DFT:L2:beta_Li3N_ideal:native:job194841", {"Li": 3, "N": 1}),
    "Li2O_antifluorite": ("DFT:Li2O:native:194891", {"Li": 2, "O": 1}),
}


def volume_evidence():
    database = PROJECT / "results/crystal_database_v1/sei_crystal_phases.sqlite"
    evidence = {}
    with sqlite3.connect(database.as_uri() + "?mode=ro", uri=True) as db:
        for phase, (record, formula) in PHASES.items():
            rows = db.execute(
                """SELECT g.structure_json, g.raw_structure_sha256,
                          r.source_audit_path, r.source_audit_sha256
                   FROM calculation_geometry g JOIN calculation_record r
                   ON g.calculation_id = r.id
                   WHERE r.id = ? AND g.role = 'undisplaced_relaxed_parent'""",
                (record,),
            ).fetchall()
            (structure_json, structure_hash, audit_path, audit_hash), = rows
            if hashlib.sha256((PROJECT / audit_path).read_bytes()).hexdigest() != audit_hash:
                raise ValueError(f"Source audit hash mismatch: {audit_path}")
            structure = json.loads(structure_json)
            counts = Counter(site["label"] for site in structure["sites"])
            formula_units = len(structure["sites"]) // sum(formula.values())
            if not formula_units or counts != Counter({e: c * formula_units for e, c in formula.items()}):
                raise ValueError(f"Unexpected ordered composition: {record}")
            volume_fu = abs(np.linalg.det(structure["lattice"]["matrix"])) / formula_units
            if not math.isfinite(volume_fu) or volume_fu <= 0:
                raise ValueError(f"Invalid cell volume: {record}")
            evidence[phase] = {
                "calculation_id": record,
                "raw_structure_sha256": structure_hash,
                "source_audit_path": audit_path,
                "source_audit_sha256": audit_hash,
                "formula_units_in_cell": formula_units,
                "volume_A3_per_formula_unit": volume_fu,
                "molar_volume_cm3_mol": volume_fu * 0.602214076,
            }
    return evidence


def checked_reactions(catalog):
    species = catalog["species"]
    vectors = {}
    for reaction in catalog["reactions"]:
        net = Counter()
        for sign, side in [(-1, "reactants"), (1, "products")]:
            for name, coefficient in reaction[side].items():
                if not isinstance(coefficient, int) or coefficient <= 0:
                    raise ValueError(f"Invalid coefficient in {reaction['id']}")
                net[name] += sign * coefficient
        balance = Counter()
        for name, coefficient in net.items():
            for element, count in species[name]["atoms"].items():
                balance[element] += coefficient * count
            balance["charge"] += coefficient * species[name]["charge"]
        if any(balance.values()):
            raise ValueError(f"Unbalanced reaction: {reaction['id']}")
        vectors[reaction["id"]] = {key: val for key, val in net.items() if val}
    sequential = Counter(vectors["nitrate_to_nitrite"])
    sequential.update(vectors["nitrite_to_unspecified_nitride"])
    if sequential != Counter(vectors["nitrate_to_unspecified_nitride_net"]):
        raise ValueError("Nitrate net does not match the two formal branches")
    return vectors


def run():
    config = json.loads((HERE / "target_LiF_Li3N.proposed.yaml").read_text(encoding="utf-8"))
    catalog = json.loads((HERE / "reaction_stoichiometry.json").read_text(encoding="utf-8"))
    stoichiometry = checked_reactions(catalog)
    net = stoichiometry["nitrate_to_unspecified_nitride_net"]
    oxide_to_nitride_moles = net["Li2O_antifluorite"] / net["Li3N_unspecified"]
    evidence = volume_evidence()
    inner = config["inner"]
    thickness = inner["thickness_nm"]
    # Variables are retained thickness-equivalent fractions; equality closes the
    # dense inner-layer volume. This fixture has just three retained solids.
    phase_ranges = [
        (v["nominal"] - v["absolute_tolerance"], v["nominal"] + v["absolute_tolerance"])
        for v in (inner["phase_fraction"][phase] for phase in list(PHASES)[:2])
    ]
    oxide_cap = min(inner["byproduct_fraction_caps"]["Li2O"], inner["total_non_target_fraction_cap"])
    oxide_to_nitride_volume = oxide_to_nitride_moles * (
        evidence["Li2O_antifluorite"]["molar_volume_cm3_mol"]
        / evidence["Li3N_beta_ideal"]["molar_volume_cm3_mol"]
    )
    nitrate = linprog(
        c=[0, 0, 1],
        A_eq=[[1, 1, 1], [0, -oxide_to_nitride_volume, 1]],
        b_eq=[1, 0],
        bounds=[*phase_ranges, (0, oxide_cap)],
        method="highs",
    )
    if nitrate.status not in (0, 2):
        raise RuntimeError(nitrate.message)
    positive = [(inner["phase_fraction"][phase]["nominal"],) * 2 for phase in list(PHASES)[:2]]
    control = linprog(
        c=[0, 0, 1], A_eq=[[1, 1, 1]], b_eq=[1],
        bounds=[*positive, (0, 0)], method="highs",
    )
    if not control.success:
        raise RuntimeError(control.message)
    loads = {}
    projected_ranges = [
        (phase_ranges[0][0], min(phase_ranges[0][1], 1 - phase_ranges[1][0])),
        (phase_ranges[1][0], min(phase_ranges[1][1], 1 - phase_ranges[0][0])),
        (0, min(oxide_cap, 1 - phase_ranges[0][0] - phase_ranges[1][0])),
    ]
    for phase, bounds in zip(PHASES, projected_ranges):
        nmol_per_fraction = thickness * 100 / evidence[phase]["molar_volume_cm3_mol"]
        nominal = inner["phase_fraction"].get(phase, {}).get("nominal", 0)
        loads[phase] = {
            "nominal": nominal * nmol_per_fraction,
            "min": bounds[0] * nmol_per_fraction,
            "max": bounds[1] * nmol_per_fraction,
        }
    sensitivity = []
    beta_nominal = inner["phase_fraction"]["Li3N_beta_ideal"]["nominal"]
    for tolerance in inner["beta_absolute_tolerance_sensitivity"]:
        beta_bounds = (beta_nominal - tolerance, beta_nominal + tolerance)
        if not 0 < beta_bounds[0] <= beta_bounds[1] <= 1:
            raise ValueError("Invalid beta tolerance sensitivity window")
        result = linprog(
            c=[0, 0, 1],
            A_eq=[[1, 1, 1], [0, -oxide_to_nitride_volume, 1]],
            b_eq=[1, 0],
            bounds=[phase_ranges[0], beta_bounds, (0, oxide_cap)],
            method="highs",
        )
        if result.status not in (0, 2):
            raise RuntimeError(result.message)
        oxide_floor = beta_bounds[0] * oxide_to_nitride_volume
        sensitivity.append({
            "beta_absolute_tolerance": tolerance,
            "beta_fraction_range": beta_bounds,
            "minimum_generated_oxide_volume_relative_to_inner_budget": oxide_floor,
            "minimum_oxide_fraction_requiring_disposition_outside_inner": max(0, 1 - oxide_cap / oxide_floor),
            "all_oxide_retained_solver_feasible": result.success,
        })
    return {
        "target_id": config["target_id"],
        "model": "V0 dense 80 nm inner-layer composition fixtures",
        "volume_evidence": evidence,
        "areal_loading_nmol_cm2": loads,
        "nitrate_beta_tolerance_sensitivity": sensitivity,
        "nitrate_only_nitride_source": {
            "assumptions": ["all nitrate-derived nitride assigned to beta as an optimistic test",
                            "all co-produced Li2O retained in the inner layer",
                            "independent LiF supply allowed"],
            "Li2O_per_Li3N_mol": oxide_to_nitride_moles,
            "Li2O_per_Li3N_volume": oxide_to_nitride_volume,
            "minimum_required_Li2O_fraction_from_beta_lower_bound": phase_ranges[1][0] * oxide_to_nitride_volume,
            "Li2O_cap": oxide_cap,
            "maximum_compatible_oxide_retention_fraction": oxide_cap / (
                phase_ranges[1][0] * oxide_to_nitride_volume
            ),
            "solver_feasible": nitrate.success,
            "solver_status": nitrate.status,
        },
        "nominal_preformed_composition_control": {
            "solver_feasible": control.success,
            "inner_fraction": dict(zip(PHASES, control.x)),
        },
        "route_A_electrochemical_deposition": "awaiting validated retention/transfer and phase-preservation evidence",
        "spatial_connectivity_evaluated": False,
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
