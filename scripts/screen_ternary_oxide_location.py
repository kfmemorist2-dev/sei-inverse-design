"""Quantify the effect of a Li2O byproduct's location at fixed phase fractions."""

import hashlib
import json
import sqlite3
from contextlib import closing
from pathlib import Path

import numpy as np
from scipy.ndimage import label
from scipy.optimize import brentq

from compare_sei_3d import conductivity
from evaluate_sei_bridge_mechanics import rotate_stiffness
from homogenize_sei_voxels import homogenize

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
OUT = RESULTS / "ternary_LiF_beta_Li3N_Li2O_v1"
DB = RESULTS / "crystal_database_v1/sei_crystal_phases.sqlite"
PHASES = {
    "COD:9008667": "DFT:LiF:original_native:b20db892444c8dcf",
    "project_polymorph:beta_Li3N_ideal": "DFT:L2:beta_Li3N_ideal:native:job194841",
    "COD:9009059": "DFT:Li2O:native:194891",
}
INNER_NM = 80
OUTER_NM = 20
OUTER_SIGMA = 4e-7
INTERFACE_ASR = 2.0
BUDGET = 10.0
OXIDE_SCENARIO = (1e-11, 1e-9, 1e-7, 1e-5)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def inputs():
    records = []
    with closing(sqlite3.connect(DB.as_uri() + "?mode=ro", uri=True)) as db:
        for phase, calculation in PHASES.items():
            row = db.execute(
                """SELECT c.single_phase_id, c.source_audit_path, c.source_audit_sha256,
                          p.value_json, p.unit, p.quality_scope, p.geometry_id
                   FROM calculation_record c JOIN property_observation p ON p.calculation_id = c.id
                   WHERE c.id = ? AND p.quantity = 'Cij'""", (calculation,),
            ).fetchone()
            phase_id, audit_path, audit_sha, tensor_json, unit, quality, geometry_id = row
            if (phase_id, unit, quality) != (phase, "GPa", "numerically_verified_elastic_only"):
                raise ValueError(f"Unexpected elastic evidence: {calculation}")
            if sha(ROOT / audit_path) != audit_sha:
                raise ValueError(f"Changed upstream elastic audit: {audit_path}")
            tensor = np.array(json.loads(tensor_json))
            if not np.allclose(tensor, tensor.T, rtol=0, atol=1e-6) or np.linalg.eigvalsh(tensor).min() <= 0:
                raise ValueError(f"Invalid stiffness tensor: {calculation}")
            records.append(dict(phase_id=phase, calculation=calculation, geometry_id=geometry_id,
                                source_audit_path=audit_path, source_audit_sha256=audit_sha,
                                Cij_GPa=tensor.tolist()))
    reference = RESULTS / "composite_3d_elastic_v1/integrated_screen.json"
    ionic = json.loads(reference.read_bytes())["literature"]
    return records, ionic, reference


def geometries(base):
    """All ternary variants retain β volume. Only near-channel placement changes."""
    isolate = np.zeros_like(base, dtype=bool)
    isolate[base.shape[0] // 2] = True
    interruption = isolate & (base == 1)
    count = int(interruption.sum())
    if count != 8:
        raise ValueError("Expected a single plane that crosses all eight straight channels")
    z, y, x = np.indices(base.shape)
    offset = (z - 3.5) ** 2 + (y - 3.5) ** 2 + (x - 3.5) ** 2
    site_rank = np.argsort(offset.ravel(), kind="stable")
    replacement_sites = np.flatnonzero((base == 0) & (z == 2) & (((x + y) % 8) == 1))
    if len(replacement_sites) != count:
        raise ValueError("Unable to conserve nitride volume outside the interrupted plane")
    matrix_sites = site_rank[((base == 0) & (z != 2)).ravel()[site_rank]]
    yield "binary_columns", base.copy()
    for index in (1, 2, 3):
        oxide_volume = index * count
        isolated = base.copy()
        isolated.ravel()[matrix_sites[:oxide_volume]] = 2
        interrupted = base.copy()
        interrupted[interruption] = 2
        interrupted.ravel()[replacement_sites] = 1
        interrupted.ravel()[matrix_sites[:oxide_volume - count]] = 2
        if not np.array_equal(np.bincount(isolated.ravel()), np.bincount(interrupted.ravel())):
            raise ValueError("Placement comparison does not conserve compositions")
        yield f"oxide_in_matrix_{index}", isolated
        yield f"oxide_interrupts_columns_{index}", interrupted


def effective_moduli(mask, tensors):
    fraction = np.bincount(mask.ravel(), minlength=len(tensors)) / mask.size
    matrix = homogenize(mask, tensors)
    voigt = np.einsum("i,ijk->jk", fraction, tensors)
    reuss = np.linalg.inv(np.einsum("i,ijk->jk", fraction, np.linalg.inv(tensors)))
    if min(np.linalg.eigvalsh(voigt - matrix).min(), np.linalg.eigvalsh(matrix - reuss).min()) < -1e-6:
        raise ValueError("Composite stiffness falls outside the tensor Voigt–Reuss limits")
    return dict(Cij_GPa=matrix.tolist(), E_xyz_GPa=(1 / np.diag(np.linalg.inv(matrix))[:3]).tolist())


def orientation_cases(tensors):
    normal = np.ones(3) / np.sqrt(3)
    x_axis = np.array([1, -1, 0]) / np.sqrt(2)
    basis = np.column_stack((x_axis, np.cross(normal, x_axis), normal))
    assert np.allclose(basis.T @ basis, np.eye(3)) and np.isclose(np.linalg.det(basis), 1)
    lif_111 = rotate_stiffness(tensors[0], basis)
    permutation = [1, 2, 0, 4, 5, 3]
    beta_c_in_plane = tensors[1][np.ix_(permutation, permutation)]
    return {
        "LiF_111_beta_c_through": np.array([lif_111, tensors[1], tensors[2]]),
        "LiF_001_beta_c_in_plane": np.array([tensors[0], beta_c_in_plane, tensors[2]]),
        "LiF_111_beta_c_in_plane": np.array([lif_111, beta_c_in_plane, tensors[2]]),
    }


def spans_thickness(mask):
    connected, _ = label(mask == 1)
    return bool(np.any(np.intersect1d(connected[0], connected[-1]) > 0))


def transport(mask, conductivities):
    outer_and_contact = OUTER_NM * 1e-7 / OUTER_SIGMA + INTERFACE_ASR
    base = np.asarray(conductivities)

    def film_asr(oxide):
        sigmas = np.r_[base, oxide]
        through = conductivity(sigmas[mask], axis=0)
        return dict(oxide_sigma_assumed_S_cm=oxide, inner_sigma_z_S_cm=through,
                    inner_ASR_ohm_cm2=INNER_NM * 1e-7 / through,
                    film_ASR_ohm_cm2=INNER_NM * 1e-7 / through + outer_and_contact)

    sampled = [film_asr(value) for value in OXIDE_SCENARIO if np.any(mask == 2) or value == OXIDE_SCENARIO[0]]
    values = [sample["film_ASR_ohm_cm2"] for sample in sampled]
    if any(a < b and not np.isclose(a, b, rtol=1e-8) for a, b in zip(values, values[1:])):
        raise ValueError("Effective conductance violates expected monotonicity")
    crossing = None
    if len(values) > 1 and values[0] > BUDGET >= values[-1]:
        low, high = np.log10([OXIDE_SCENARIO[0], OXIDE_SCENARIO[-1]])
        crossing = 10 ** brentq(lambda log: film_asr(10**log)["film_ASR_ohm_cm2"] - BUDGET, low, high, xtol=1e-6)
        assert abs(film_asr(crossing)["film_ASR_ohm_cm2"] - BUDGET) < 1e-4
    if len(sampled) == 1:
        sampled[0]["oxide_sigma_assumed_S_cm"] = None
    return dict(sampled=sampled, modeled_oxide_sigma_at_film_budget_S_cm=crossing)


def main():
    phases, ionic, reference = inputs()
    tensors = np.array([row["Cij_GPa"] for row in phases])
    if not np.allclose(homogenize(np.zeros((4, 4, 4), dtype=np.uint8), tensors), tensors[0], atol=1e-9):
        raise ValueError("Homogeneous stiffness verification failed")
    prior_path = RESULTS / "joint_SEI_voxel_evidence_v1.json"
    prior = json.loads(prior_path.read_bytes())
    binary = next(row for row in prior["designs"] if row["design_id"] == prior["nominal_12p5_percent_pareto_ids"][0])
    seed = RESULTS / "sei_expanded_composite_v2" / binary["voxel_file"]
    assert sha(seed) == binary["voxel_sha256"] and binary["topology"] == "columns"
    with np.load(seed, allow_pickle=False) as file:
        base = file["phase_index_zyx"]
    assert base.shape == (8, 8, 8) and base.mean() == .125
    OUT.mkdir(exist_ok=True)
    rows = []
    ionic_values = [ionic["LiF"]["sigma_S_cm"], ionic["beta_Li3N"]["sigma_S_cm"]]
    for name, mask in geometries(base):
        voxel_file = OUT / (name + ".npz")
        np.savez_compressed(voxel_file, phase_index_zyx=mask, phase_ids=list(PHASES))
        connectivity = spans_thickness(mask)
        assert connectivity == (not name.startswith("oxide_interrupts"))
        fractions = np.bincount(mask.ravel(), minlength=len(PHASES)) / mask.size
        assert fractions[1] == .125 and fractions[2] <= .05 and fractions.sum() == 1
        results = transport(mask, ionic_values)
        elastic = effective_moduli(mask, tensors)
        rows.append(dict(id=name, phase_fractions=fractions.tolist(), voxel_file=voxel_file.name,
                         voxel_sha256=sha(voxel_file), beta_spans_thickness=connectivity,
                         elastic_model=elastic, ionic_sensitivity=results))
        print(name, round(elastic["E_xyz_GPa"][2], 4), connectivity,
              round(results["sampled"][1 if fractions[2] else 0]["film_ASR_ohm_cm2"], 4), flush=True)

    refinements = {}
    textures = orientation_cases(tensors)
    for row in (rows[0], *rows[-2:]):
        with np.load(OUT / row["voxel_file"], allow_pickle=False) as source:
            mask = source["phase_index_zyx"]
        for axis in range(3):
            mask = np.repeat(mask, 2, axis=axis)
        refined_elastic = effective_moduli(mask, tensors)
        refined_transport = transport(mask, ionic_values)
        assert spans_thickness(mask) == row["beta_spans_thickness"]
        refinements[row["id"]] = dict(grid=[16, 16, 16], E_xyz_GPa=refined_elastic["E_xyz_GPa"],
                                      ionic_sensitivity=refined_transport,
                                      alternative_texture_E_xyz_GPa={
                                          name: effective_moduli(mask, rotated)["E_xyz_GPa"]
                                          for name, rotated in textures.items()
                                      })

    result = dict(
        phase_elastic_evidence=phases, crystal_db_sha256=sha(DB), reference_ionic_inputs=ionic,
        reference_ionic_inputs_file=reference.relative_to(ROOT).as_posix(),
        reference_ionic_inputs_sha256=sha(reference),
        baseline_voxel_sha256=sha(seed), baseline_joint_report_sha256=sha(prior_path),
        axis_order="zyx voxel indexing; bulk tensor axes aligned with the voxel axes",
        texture_scope="Baseline LiF [001] and beta c are through-thickness. Alternative cases are deterministic "
                      "single-orientation sensitivity, with the Li2O tensor axes held fixed.",
        scope="Perfectly bonded periodic linear elasticity using the three single-crystal tensors. "
              "Steady scalar-conductivity transport is a scenario. No Li2O conductivity inferred from NEB.",
        test_conditions=dict(inner_nm=INNER_NM, outer_nm=OUTER_NM, assumed_outer_sigma_S_cm=OUTER_SIGMA,
                             assumed_sum_contact_ASR_ohm_cm2=INTERFACE_ASR, film_budget_ohm_cm2=BUDGET,
                             assumed_Li2O_sigma_scenarios_S_cm=OXIDE_SCENARIO),
        designs=rows, fixed_geometry_grid_refinements=refinements,
        independent_composite_DFT=False, conductivity_measured=False, fully_qualified_candidate=None,
    )
    (OUT / "comparison.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
