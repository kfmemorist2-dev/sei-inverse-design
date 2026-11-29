"""Select two orthogonal Li2S hop directions from the audited relaxed path."""

import io
import json
import shutil
from pathlib import Path

import numpy as np
from ase.io import read, write
from pymatgen.core import Structure
from pymatgen.io.ase import AseAtomsAdaptor
from pymatgen.symmetry.analyzer import SpacegroupAnalyzer

from audit_defect_path_symmetry import mesh_preserved, permutation_for, transform_chain
from audit_Li2S_size_periodic_graph import OUT as GRAPH, ROOT, checked, read_source, sha
from periodic_path_geometry import continuous_atom_path

CASE = "Li2S80_rotated_force_checks_GPU_v1"
PACKAGE = ROOT / "deployment" / CASE
GPU_BINARY = "78785c96373030b66fb35fb4262e8080adfe7f30b5d5e39aeb655d8f8ed12698"


def select_rotations(initial, reference, audit, graph):
    model = audit["metadata"]
    origin = model["vacancy_site_in_perfect"]
    shift = graph["path_model"]["actual_endpoint_vacancies"][0]["framework_translation_A"]
    center = reference[origin].frac_coords + reference.lattice.get_fractional_coords(shift)
    initial = AseAtomsAdaptor.get_structure(initial)
    cell = reference.lattice.matrix.T
    candidates = {"y": [], "z": []}
    for op in SpacegroupAnalyzer(initial, symprec=1e-4).get_symmetry_operations():
        if not mesh_preserved(op.rotation_matrix, model["kmesh"]):
            continue
        error = reference.lattice.get_distance_and_image(op.operate(center), center)[0]
        if error > 1e-4:
            continue
        rotation = cell @ op.rotation_matrix @ np.linalg.inv(cell)
        if not np.allclose(rotation.T @ rotation, np.eye(3), rtol=0, atol=1e-8):
            continue
        permutation, residual = permutation_for(initial, op, 1e-4)
        for index, name in ((1, "y"), (2, "z")):
            if np.allclose(rotation[:, 0], np.eye(3)[:, index], rtol=0, atol=1e-8):
                candidates[name].append((residual, dict(
                    Cartesian_rotation=rotation.tolist(), fractional_rotation=op.rotation_matrix.tolist(),
                    fractional_translation=op.translation_vector.tolist(), site_permutation=permutation,
                    initial_mapping_residual_A=residual)))
    return {name: min(options, key=lambda pair: pair[0])[1] for name, options in candidates.items()}


def main():
    audit, _, trajectory, bound = read_source()
    graph_bytes = GRAPH.read_bytes()
    graph = json.loads(graph_bytes)
    assert graph["source"] == bound
    images = read(io.BytesIO(trajectory), index="-7:", format="traj")
    i_peak = int(np.argmax(audit["energies_eV"]))
    assert len(images) == 7 and 0 < i_peak < 6
    model = audit["metadata"]
    ref = ROOT / "campaigns/diffusion_size_v1" / model["case"] / "perfect_reference_POSCAR"
    operators = select_rotations(images[0], Structure.from_file(ref), audit, graph)
    selected = [("x", [images[0], images[i_peak]])]
    moving = model["moving_atom_after_removal"]
    vector = np.asarray(graph["path_model"]["winding"]["continuous_net_displacement_A"])
    for axis, operation in operators.items():
        transformed = transform_chain(images, np.array(operation["fractional_rotation"]),
                                      np.array(operation["fractional_translation"]), operation["site_permutation"])
        rotated = continuous_atom_path(transformed, operation["site_permutation"][moving])
        assert np.allclose(rotated["continuous_net_displacement_A"],
                           np.array(operation["Cartesian_rotation"]) @ vector, atol=1e-7, rtol=0)
        selected.append((axis, [transformed[0], transformed[i_peak]]))

    template = ROOT / "deployment/Li2S_size_frozen_checks_v1"
    config = json.loads((template / "manifest.json").read_bytes())
    assert config["metadata"]["source_trajectory_sha256"] == bound["trajectory_sha256"]
    records = []
    PACKAGE.mkdir()
    for axis, pair in selected:
        for state, atoms in zip(("initial", "saddle"), pair, strict=True):
            label = f"{axis}_{state}"
            output = PACKAGE / label
            output.mkdir()
            clean = atoms.copy()
            clean.calc = None
            write(output / "POSCAR", clean, format="vasp", direct=True, sort=False)
            for name in ("INCAR", "KPOINTS"):
                source = f"reference_{state}/{name}"
                (output / name).write_bytes(checked(template / source, config["files"][source]))
            records.append(dict(folder=label, axis=axis, geometry=state))
    paw_path = ROOT / "results/crystal_catalog_PAW/job_195813/report.json"
    inventory = json.loads(paw_path.read_bytes())
    datasets = {item["species"]: item for item in inventory["PAW_metadata"]}
    paw = [datasets[name] for name in ("Li_sv", "S")]
    assert [p["TITEL"] for p in paw] == [r["pseudopotential"] for r in audit["actual_XML_PAW_signature"]]
    for src, dst in (
        ("archive_frozen_endpoint.py", "archive_endpoint.py"),
        *[(name, name) for name in ("run_Li2S80_rotated_force_checks.py", "Li2S80_rotated_force_checks_GPU_v1.sbatch",
                                   "crystal_level1_contract.py", "gamma_mesh_contract.py",
                                   "neb_raw_identity_contract.py", "vasp_runtime_precision_contract.py",
                                   "normalize_VASP_text_inputs.py")],
    ):
        shutil.copyfile(ROOT / "scripts" / src, PACKAGE / dst)
    shutil.copyfile(ROOT / "deployment/crystal_cohort_level1_GPU_wave5_v1/run_bulk_pilot.py", PACKAGE / "run_bulk_pilot.py")
    manifest = dict(
        case=CASE, materials=[dict(index=0, case="symmetry_probe", material_id="COD:9009060")],
        records=records, rotations=operators, source_audit=bound, source_graph_sha256=sha(graph_bytes),
        atoms=80, NELECT=322, charge_e=-1, ENCUT_eV=750, EDIFF_eV=1e-8, kmesh=[3, 3, 3],
        expected_PAW_sha256=audit["actual_PAW_sha256"], PAW_archive=inventory["source_archive"],
        PAW_metadata=paw, PAW_signature=audit["actual_XML_PAW_signature"], required_GPU_binary_sha256=GPU_BINARY,
        nominal_energy_limit_eV=.001, nominal_force_component_limit_eV_A=.0001,
        scope="Six new matched static calls with the main-server backend; references and both orientations. "
              "Only the tested frozen images are assessed, without reoptimizing the rotated paths.",
        files={p.relative_to(PACKAGE).as_posix(): sha(p.read_bytes()) for p in sorted(PACKAGE.rglob("*")) if p.is_file()},
    )
    (PACKAGE / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print(sha((PACKAGE / "manifest.json").read_bytes()))


if __name__ == "__main__":
    main()
