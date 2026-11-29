"""Map elastic stress near Li2O placements and keep cleavage evidence scoped."""

import hashlib
import json
import sqlite3
from contextlib import closing

import numpy as np

from evaluate_sei_bridge_mechanics import von_mises
from homogenize_sei_voxels import homogenize
from screen_ternary_oxide_location import DB, ROOT, OUT as SOURCE, orientation_cases

OUT = ROOT / "results/ternary_SEI_local_stress_v1"
MODELS = ("binary_columns", "oxide_in_matrix_3", "oxide_interrupts_columns_3")
LOADS = {
    "through_thickness_tension": [0., 0., 1., 0., 0., 0.],
    "through_thickness_x_shear": [0., 0., 0., 0., 1., 0.],
}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def next_to(mask, phase):
    region = mask == phase
    return np.logical_or.reduce([np.roll(region, sign, axis) for axis in range(3) for sign in (-1, 1)])


def statistics(values, selection):
    selected = values[selection.ravel()]
    if not selected.size:
        return None
    return dict(voxels=int(selection.sum()), mean=float(selected.mean()), p95=float(np.quantile(selected, .95)),
                max=float(selected.max()))


def cleavage_record():
    calculation = "DFT_DERIVED:rigid_cleavage:LiF:100"
    with closing(sqlite3.connect(DB.as_uri() + "?mode=ro", uri=True)) as db:
        rows = db.execute(
            """SELECT c.single_phase_id,c.source_audit_path,c.source_audit_sha256,c.model_scope_json,
                      p.value_json,p.unit,p.quality_scope,p.multiobjective_ranking_admitted
               FROM calculation_record c JOIN property_observation p ON p.calculation_id=c.id
               WHERE c.id=? AND p.quantity='rigid_work_of_separation_J_m2'""", (calculation,),
        ).fetchall()
    assert len(rows) == 3
    phase, name, digest, scope, _, unit, quality, admitted = rows[-1]
    detail = json.loads(scope)
    assert phase == "COD:9008667" and sha(ROOT / name) == digest and not admitted
    assert detail["hkl"] == [1, 0, 0] and detail["rigid_finite_slab"] and not detail["surface_relaxation"]
    assert quality == "matched_finite_rigid_slab_energy_difference"
    separation = sorted(json.loads(row[4]) for row in rows)
    assert separation[0] == 0
    return dict(calculation=calculation, source_audit=name, source_audit_sha256=digest,
                maximum_sampled_rigid_work=separation[-1], unit=unit, record_scope=detail,
                used_as_crack_or_interface_failure_threshold=False)


def compare(mask, tensor, load):
    effective, stress = homogenize(mask, tensor, macroscopic_stress=load)
    stress = np.asarray(stress)
    assert stress.shape == (mask.size, 8, 6)
    assert np.allclose(stress.mean(axis=(0, 1)), load, atol=1e-8, rtol=0)
    compliance = np.linalg.inv(effective)
    equivalent = von_mises(stress)
    beta = mask == 1
    oxide = mask == 2
    adjacent = next_to(mask, 2)
    regions = {"LiF": mask == 0, "beta_Li3N": beta, "Li2O": oxide,
               "beta_adjacent_to_oxide": beta & adjacent, "beta_away_from_oxide": beta & ~adjacent,
               "LiF_adjacent_to_oxide": (mask == 0) & adjacent}
    result = dict(E_xyz_GPa=(1 / np.diag(compliance)[:3]).tolist(),
                  evaluated_stress_component_order=["xx", "yy", "zz", "yz", "xz", "xy"],
                  regions={key: dict(von_mises_GPa=statistics(equivalent, region),
                                     normal_zz_GPa=statistics(stress[:, :, 2], region),
                                     shear_xz_absolute_GPa=statistics(np.abs(stress[:, :, 4]), region))
                           for key, region in regions.items()})
    return result, stress


def main():
    source = SOURCE / "comparison.json"
    data = json.loads(source.read_bytes())
    assert data["crystal_db_sha256"] == sha(DB)
    base = np.asarray([phase["Cij_GPa"] for phase in data["phase_elastic_evidence"]])
    textures = {"LiF_001_beta_c_through": base,
                "LiF_111_beta_c_through": orientation_cases(base)["LiF_111_beta_c_through"]}
    results = []
    bank = {}
    for name in MODELS:
        geometry = next(row for row in data["designs"] if row["id"] == name)
        path = SOURCE / geometry["voxel_file"]
        assert sha(path) == geometry["voxel_sha256"]
        with np.load(path, allow_pickle=False) as array:
            mask = array["phase_index_zyx"]
        for axis in range(3):
            mask = np.repeat(mask, 2, axis=axis)
        bank[name + "_labels_zyx"] = mask
        upstream = data["fixed_geometry_grid_refinements"][name]
        for texture, tensor in textures.items():
            target = upstream["E_xyz_GPa"] if texture == "LiF_001_beta_c_through" else (
                upstream["alternative_texture_E_xyz_GPa"][texture]
            )
            for load_name, load in LOADS.items():
                result, stress = compare(mask, tensor, load)
                assert np.allclose(result["E_xyz_GPa"], target, rtol=1e-9)
                key = f"{name}_{texture}_{load_name}"
                bank[key] = stress.reshape((*mask.shape, 8, 6)).astype(np.float32)
                results.append(dict(geometry=name, texture=texture, load=load_name,
                                    stress_field_key=key, source_voxel_sha256=geometry["voxel_sha256"], **result))
    assert len(results) == 12
    OUT.mkdir(exist_ok=True)
    fields = OUT / "stress_fields.npz"
    np.savez_compressed(fields, **bank)
    report = dict(
        scope="Bonded periodic small-strain stress transfer at unit macroscopic loads. Stress adjacent to an "
              "interface is the neighboring voxel Gauss-point value, not the traction at a crack surface. "
              "No crack propagation, plastic flow, or wet interphase mechanics inferred.",
        ternary_source_sha256=sha(source), crystal_db_sha256=sha(DB), grid_zyx=[16, 16, 16],
        macroscopic_loads_GPa=LOADS, results=results, local_field_file=fields.name, local_field_sha256=sha(fields),
        independent_rigid_cleavage_witness=cleavage_record(),
        fracture_toughness=None, crack_path_assigned=False, fully_qualified_candidate=None,
    )
    (OUT / "local_stress.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(f"{len(results)} scenarios passed strain-energy and stress-balance checks")


if __name__ == "__main__":
    main()
