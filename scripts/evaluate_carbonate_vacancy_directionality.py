"""Solve a prefactor-normalized walk on the three audited carbonate hop families."""

import hashlib
import json
from pathlib import Path
from zipfile import ZipFile

import numpy as np
from pymatgen.core import Structure
from scipy.constants import Boltzmann, electron_volt


ROOT = Path(__file__).resolve().parents[1]
RESULT = ROOT / "results"
GRAPH = RESULT / "carbonate_verified_hop_graph_v2.json"
REQUESTS = RESULT / "Li_hop_symmetry_v1/requests.json"
CAMPAIGN = ROOT / "campaigns/remaining_transport_classes_v1/manifest.json"
OUT = RESULT / "carbonate_vacancy_directional_scenario_v1.json"


def sha(payload):
    return hashlib.sha256(payload).hexdigest()


def homogenize(incidence, displacement, rate, sites):
    """Minimize the equilibrium squared corrected displacement for each axis.

    Each input row represents an undirected edge and one arbitrary orientation.
    Equal site weights and equal forward/back rates give detailed balance. The
    two directed contributions cancel the diffusion definition's factor 1/2.
    """
    weights = np.sqrt(rate)[:, None]
    weighted_incidence = weights * incidence
    rhs = weights * displacement
    correction = np.linalg.lstsq(weighted_incidence, -rhs, rcond=None)[0]
    corrected = rhs + weighted_incidence @ correction
    raw = rhs.T @ rhs / sites
    effective = corrected.T @ corrected / sites
    if (np.linalg.norm(weighted_incidence.T @ corrected) > 1e-10 * np.linalg.norm(rhs)
            or np.linalg.eigvalsh(raw - effective).min() < -1e-10 * np.linalg.norm(raw)):
        raise ValueError("Local balance or minimum principle failed")
    return effective, raw


def analytic_checks():
    chain, _ = homogenize(np.array([[0.]]), np.array([[2., 0., 0.]]), np.array([.1]), 1)
    dimer, uncorrected = homogenize(np.array([[-1., 1.]]), np.array([[2., 0., 0.]]), np.array([.1]), 2)
    if not np.allclose(chain, np.diag([.4, 0., 0.])) or not np.allclose(dimer, 0) or uncorrected[0, 0] <= 0:
        raise ValueError("Failed analytic infinite-chain or bounded-dimer regression")


def class2_sensitivity(incidence, displacement, families, rates, sites, directions, target, temperature):
    """Bracket directional ratios using the monotonicity of the cell minimum."""
    thermal_eV = (Boltzmann / electron_volt) * temperature
    barrier_low_multiplier, barrier_high_multiplier = np.exp(np.array([-target, target]) / thermal_eV)
    slow = families == 2
    thermal_lower = rates * barrier_low_multiplier * np.where(slow, .1, 1.)
    thermal_upper = rates * barrier_high_multiplier * np.where(slow, 10., 1.)
    lower, _ = homogenize(incidence, displacement, thermal_lower, sites)
    upper, _ = homogenize(incidence, displacement, thermal_upper, sites)
    normal = directions["ab_plane_normal"]
    a = directions["a"]
    numerator = [float(a @ matrix @ a) for matrix in (lower, upper)]
    denominator = [float(normal @ matrix @ normal) for matrix in (lower, upper)]
    if min(*numerator, *denominator) <= 0:
        raise ValueError("Expected positive transport projections")
    # Each squared-displacement objective increases when any edge weight
    # increases, hence its minimum does too. Ratio extrema are bounded by
    # combining minima and maxima of the two projections independently.
    ratio_limits = [numerator[0] / denominator[1], numerator[1] / denominator[0]]
    rows = []
    for factor in (.1, 1., 10.):
        matrix, _ = homogenize(incidence, displacement, rates * np.where(slow, factor, 1.), sites)
        ratio = float((a @ matrix @ a) / (normal @ matrix @ normal))
        if not ratio_limits[0] <= ratio <= ratio_limits[1]:
            raise ValueError("Explicit class 2 example lies outside the proven interval")
        rows.append(dict(class2_prefactor_multiplier=factor, D_a_over_D_ab_normal=ratio))
    return dict(
        temperature_K=temperature, sampled_class2_prefactor_multipliers=rows,
        independent_barrier_perturbation_eV=[-target, target],
        class2_prefactor_multiplier_interval=[.1, 10.],
        all_other_relative_prefactors_fixed_at=1.,
        D_a_over_D_ab_normal_conservative_model_interval=ratio_limits,
        scope="Monotone rate-box bound for this three-family vacancy model. The barrier perturbation is a "
              "scenario based on the frozen-geometry numerical screen, not a physical error bar. The class 2 "
              "prefactor range is exploratory.",
    )


def main():
    analytic_checks()
    source = json.loads(GRAPH.read_bytes())
    requests = REQUESTS.read_bytes()
    if sha(requests) != source["source_requests_sha256"]:
        raise ValueError("Hop request source differs")
    request = next(row for row in json.loads(requests)["phases"] if row["phase"] == "Li2CO3")
    campaigns = [row for row in json.loads(CAMPAIGN.read_bytes())["cases"] if row["phase"] == "Li2CO3"]
    record = campaigns[0]["parent_archive"]
    archive = RESULT / "server_bundles" / record["file"]
    if (archive.stat().st_size != record["bytes"] or sha(archive.read_bytes()) != source["source_parent_archive_sha256"]
            or any(row["parent_archive"] != record for row in campaigns)):
        raise ValueError("Audited parent archive differs")
    with ZipFile(archive) as bundle:
        payload = bundle.read("campaigns/bulk_pilot_v1/Li2CO3/relax/CONTCAR")
    if sha(payload) != source["source_parent_CONTCAR_sha256"]:
        raise ValueError("Audited parent structure differs")
    parent = Structure.from_str(payload.decode(), fmt="poscar")
    cell = parent.lattice.matrix
    indices = [i for i, site in enumerate(parent) if site.specie.symbol == "Li"]
    sites = {index: slot for slot, index in enumerate(indices)}
    barriers = {}
    targets = set()
    for path in source["representatives"]:
        if (sha((ROOT / path["raw_audit_path"]).read_bytes()) != path["raw_audit_sha256"]
                or sha((ROOT / path["frozen_controls"]["audit"]).read_bytes()) != path["frozen_controls"]["audit_sha256"]):
            raise ValueError("Raw representative or convergence audit changed")
        barriers[path["class_index"]] = path["max_forward_reverse_barrier_eV"]
        control = json.loads((ROOT / path["frozen_controls"]["audit"]).read_bytes())
        if not control["frozen_geometry_energy_sensitivity_accepted"]:
            raise ValueError("Numerical screen is unresolved")
        targets.add(float(control["phase_specific_target_eV"]))
    if set(barriers) != {0, 1, 2}:
        raise ValueError("Expected three actual representative NEB paths")
    edges, shifts, classes = [], [], []
    seen = set()
    for group_index, group in enumerate(request["classes"]):
        for member in group["members"]:
            i, j = (member[key] for key in ("initial_primitive_site", "final_primitive_site"))
            image = tuple(member["image"])
            pair = min((i, j, image), (j, i, tuple(-c for c in image)))
            if pair in seen:
                raise ValueError("A periodic inverse edge has been listed twice")
            seen.add(pair)
            row = np.zeros(len(sites))
            row[sites[i]] -= 1
            row[sites[j]] += 1
            shift = (parent[j].frac_coords + image - parent[i].frac_coords) @ cell
            if not np.allclose(shift, member["displacement_A"], atol=1e-6, rtol=0):
                raise ValueError("Periodic representative displacement differs")
            edges.append(row)
            shifts.append(shift)
            classes.append(group_index)
    incidence, displacement, families = map(np.asarray, (edges, shifts, classes))
    directions = dict(zip(("a", "b", "c"), cell))
    directions["ab_plane_normal"] = np.cross(cell[0], cell[1])
    directions = {name: direction / np.linalg.norm(direction) for name, direction in directions.items()}
    target, = targets
    rows, sensitivity = [], []
    expected_ranks = {}
    for level in source["geometric_connectivity_at_barrier_cutoffs"]:
        translations = [column for part in level["graph"]["components"]
                        for column in part["translation_subgroup_HNF_columns"]]
        expected_ranks[tuple(sorted(level["classes"]))] = (
            int(np.linalg.matrix_rank(translations)) if translations else 0
        )
    for temperature in (250., 298.15, 350., 400.):
        for active in ((1,), (0, 1), (0, 1, 2)):
            mask = np.isin(families, active)
            rates = np.exp(-np.array([barriers[i] for i in families[mask]]) /
                           ((Boltzmann / electron_volt) * temperature))
            eff, raw = homogenize(incidence[mask], displacement[mask], rates, len(sites))
            eig = np.linalg.eigvalsh(eff)
            rank = int(np.count_nonzero(eig > 1e-12 * np.linalg.norm(raw, ord=2)))
            if rank != expected_ranks[active]:
                raise ValueError("The modeled diffusivity rank disagrees with periodic graph connectivity")
            rows.append(dict(
                temperature_K=temperature, modeled_classes=active, diffusion_prefactor_normalized_A2=eff.tolist(),
                independent_jump_without_site_correction_A2=raw.tolist(), principal_values_A2=eig.tolist(),
                principal_max_over_min=float(eig[-1] / eig[0]) if rank == 3 else None,
                periodic_diffusion_rank=rank, lattice_projection_A2={
                    label: float(unit @ eff @ unit) for label, unit in directions.items()},
            ))
            if rank == 3:
                sensitivity.append(class2_sensitivity(incidence, displacement, families, rates,
                                                      len(sites), directions, target, temperature))
    report = dict(
        source_graph_sha256=sha(GRAPH.read_bytes()), source_requests_sha256=sha(requests),
        source_parent_archive=record, undirected_edges=len(edges), equivalent_sites=len(sites),
        common_prefactor=None, barriers_eV=barriers, scenarios=rows,
        class2_rate_sensitivity=sensitivity,
        method_reference="https://doi.org/10.1103/PhysRevLett.121.235901",
        scope="Reversible equal-site vacancy walk with each hop rate divided by a common unknown prefactor. "
              "Uses the larger of each pair's forward and reverse DFT barriers. Multiplicities come from the "
              "periodic geometric orbit. No tracer or collective ion correlations, vacancies or conductivity are inferred.",
        independently_admitted_ionic_conductivity_S_cm=None,
        multiobjective_ranking_admitted=False,
    )
    OUT.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(json.dumps([row for row in rows if row["temperature_K"] == 298.15]))


if __name__ == "__main__":
    main()
