"""Hold composition and placement fixed while switching carbonate texture."""

import hashlib
import json
import sqlite3
from contextlib import closing
from zipfile import ZipFile

import numpy as np
from pymatgen.core import Structure
from scipy.linalg import polar
from scipy.optimize import brentq

from compare_sei_3d import conductivity
from evaluate_sei_bridge_mechanics import rotate_stiffness
from screen_ternary_oxide_location import DB, ROOT, OUT as MASK_DIR, effective_moduli


RESULTS = ROOT / "results"
VACANCY = RESULTS / "carbonate_vacancy_directional_scenario_v1.json"
OUT = RESULTS / "ternary_LiF_beta_Li3N_carbonate_texture_v1.json"
CARBONATE_ID = "DFT:L2:Li2CO3:strict24:replacement196547"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def verify_solver():
    constants = np.array([.2, 2., 11.])
    uniform = np.broadcast_to(constants, (3, 4, 5, 3))
    for axis in range(3):
        assert np.isclose(conductivity(uniform, axis), constants[axis])
    assert np.isclose(conductivity(uniform, -1), constants[-1])
    layers = uniform.copy()
    layers[0] *= 4
    # The same layered configuration recovers series transport through the
    # interface normal and parallel transport along its tangents.
    assert np.isclose(conductivity(layers, 0), constants[0] * 3 / (2 + 1 / 4))
    assert np.isclose(conductivity(layers, 2), 2 * constants[2])
    scalar = layers[..., 0]
    isotropic = np.repeat(scalar[..., None], 3, axis=-1)
    for axis in range(3):
        assert np.isclose(conductivity(isotropic, axis), conductivity(scalar, axis), rtol=1e-12)


def load_textures():
    data = json.loads(VACANCY.read_bytes())
    sample, = [row for row in data["scenarios"] if row["temperature_K"] == 298.15
               and row["periodic_diffusion_rank"] == 3]
    tensor = np.array(sample["diffusion_prefactor_normalized_A2"])
    rates, vectors = np.linalg.eigh(tensor)
    if rates[0] <= 0:
        raise ValueError("Require a full-rank transport scenario")
    with closing(sqlite3.connect(DB.as_uri() + "?mode=ro", uri=True)) as db:
        sequence = db.execute(
            """SELECT c.source_audit_path,c.source_audit_sha256,c.single_phase_id,p.value_json,
                      p.quality_scope,g.structure_json,g.id FROM calculation_record c
               JOIN property_observation p ON p.calculation_id=c.id
               JOIN calculation_geometry g ON g.id=p.geometry_id
               WHERE c.id=? AND p.quantity='Cij'""", (CARBONATE_ID,),
        ).fetchone()
    path, digest, phase, stiffness, scope, geometry, geometry_id = sequence
    if sha(ROOT / path) != digest or phase != "COD:9008283" or scope != "numerically_verified_elastic_only":
        raise ValueError("Expected the independently audited carbonate elastic tensor")
    elastic_cell = np.array(json.loads(geometry)["lattice"]["matrix"])
    raw = data["source_parent_archive"]
    archive = RESULTS / "server_bundles" / raw["file"]
    if archive.stat().st_size != raw["bytes"] or sha(archive) != raw["sha256"]:
        raise ValueError("Carbonate migration parent archive differs")
    with ZipFile(archive) as bundle:
        payload = bundle.read("campaigns/bulk_pilot_v1/Li2CO3/relax/CONTCAR")
    migration_cell = Structure.from_str(payload.decode(), fmt="poscar").lattice.matrix
    rotation, stretch = polar(np.linalg.solve(migration_cell, elastic_cell).T)
    if np.linalg.det(rotation) <= 0 or np.linalg.norm(stretch - np.eye(3)) > .01:
        raise ValueError("Migration and elastic parent lattice frames cannot be compared by a small strain")
    raw_tensor = np.array(json.loads(stiffness))
    reciprocity_error = float(np.max(np.abs(raw_tensor - raw_tensor.T)))
    if reciprocity_error > .1:
        raise ValueError("Carbonate elastic tensor fails the parent reciprocity gate")
    elastic_tensor = (raw_tensor + raw_tensor.T) / 2
    ratios = rates / rates[-1]
    choices = {}
    frames = {}
    for name, index in (("slow_axis_through_film", [2, 1, 0]), ("fast_axis_through_film", [0, 1, 2])):
        frame = (rotation @ vectors)[:, index]
        if np.linalg.det(frame) < 0:
            frame[:, 1] *= -1
        c = rotate_stiffness(elastic_tensor, frame)
        frames[name] = frame.tolist()
        # Conductivity diagonal in z,y,x order, elastic frame in x,y,z.
        choices[name] = (ratios[index][::-1], c)
    return choices, dict(calculation=CARBONATE_ID, geometry_id=geometry_id, source_audit=path,
                         source_audit_sha256=digest, migration_to_elastic_rotation=rotation.tolist(),
                         texture_frames_in_elastic_coordinates=frames,
                         symmetrized_parent_reciprocity_error_GPa=reciprocity_error,
                         relative_cell_stretch_norm=float(np.linalg.norm(stretch - np.eye(3))),
                         principal_diffusivity_ratios_slow_to_fast=ratios.tolist())


def main():
    verify_solver()
    textures, binding = load_textures()
    spec = json.loads((MASK_DIR / "comparison.json").read_bytes())
    tensors = np.array([record["Cij_GPa"] for record in spec["phase_elastic_evidence"][:2]])
    for record in spec["phase_elastic_evidence"][:2]:
        if sha(ROOT / record["source_audit_path"]) != record["source_audit_sha256"]:
            raise ValueError("Reference phase tensor evidence changed")
    background = np.asarray([spec["reference_ionic_inputs"][phase]["sigma_S_cm"] for phase in ("LiF", "beta_Li3N")])
    conditions = spec["test_conditions"]
    inner = conditions["inner_nm"] * 1e-7
    fixed_asr = (conditions["outer_nm"] * 1e-7 / conditions["assumed_outer_sigma_S_cm"]
                 + conditions["assumed_sum_contact_ASR_ohm_cm2"])
    budget = conditions["film_budget_ohm_cm2"]
    rows = []
    for geometry in spec["designs"]:
        if geometry["id"] == "binary_columns":
            continue
        seed = MASK_DIR / geometry["voxel_file"]
        if sha(seed) != geometry["voxel_sha256"]:
            raise ValueError("Frozen voxel file differs")
        with np.load(seed, allow_pickle=False) as source:
            mask = source["phase_index_zyx"]
        fractions = np.bincount(mask.ravel(), minlength=3) / mask.size
        if not np.array_equal(fractions, geometry["phase_fractions"]):
            raise ValueError("Phase fractions differ from frozen comparison")
        for name, (ratio, carbonate_elastic) in textures.items():
            def film_asr(sigma_fast):
                phases = np.vstack((np.repeat(background[:, None], 3, axis=1), sigma_fast * ratio))
                return inner / conductivity(phases[mask], 0) + fixed_asr

            scales = (1e-11, 1e-9, 1e-7, 1e-5, 1e-3)
            asr = [film_asr(sigma) for sigma in scales]
            if any(b > a + 1e-5 for a, b in zip(asr, asr[1:])):
                raise ValueError("Current response failed scalar rate monotonicity")
            onset = None
            if asr[0] > budget >= asr[-1]:
                onset = 10 ** brentq(lambda log: film_asr(10**log) - budget, -11., -3.)
                assert abs(film_asr(onset) - budget) < 1e-4
            mechanics = effective_moduli(mask, np.vstack((tensors, carbonate_elastic[None, :, :])))
            rows.append(dict(
                placement_mask=geometry["id"], mask_sha256=sha(seed), phase_fractions=fractions.tolist(),
                texture=name, local_carbonate_sigma_ratio_zyx=ratio.tolist(),
                scenario_fast_sigma_S_cm=scales, scenario_film_ASR_ohm_cm2=asr,
                modeled_fast_sigma_needed_for_budget_S_cm=onset,
                gate_passes_at_bottom_scale=bool(asr[0] <= budget), E_z_GPa=mechanics["E_xyz_GPa"][2],
            ))
    summary = dict(
        aggregate_scope="Fixed 8^3 LiF / beta-Li3N / Li2CO3 masks, using either the slow or fast carbonate "
                        "principal direction along the film normal. The masks reuse the previous geometry with "
                        "label 2 exchanged for Li2CO3. Bonded linear elastic response and diagonal voxel "
                        "transport are modeled independently on the same mask. Carbonate texture supplies only "
                        "relative conductivity ratios from an equal-prefactor vacancy-walk scenario.",
        source_geometry_table_sha256=sha(MASK_DIR / "comparison.json"), source_vacancy_scenario_sha256=sha(VACANCY),
        constituent_elasticity_binding=binding, inherited_assumed_conditions=conditions,
        phase_order=["LiF", "beta-Li3N", "Li2CO3"], results=rows,
        fracture_toughness=None, electronic_conductivity_S_cm=None,
        independently_admitted_ionic_conductivity_S_cm=None, fully_qualified_candidate=None,
    )
    OUT.write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    for row in rows:
        print(row["placement_mask"], row["texture"], row["E_z_GPa"],
              row["scenario_film_ASR_ohm_cm2"][2], row["modeled_fast_sigma_needed_for_budget_S_cm"])


if __name__ == "__main__":
    main()
