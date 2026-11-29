"""Exercise gamma vacancy symmetry maps with an actual relaxed checkpoint."""

import hashlib
import io
import json
from pathlib import Path
from zipfile import ZipFile

import numpy as np
from ase.geometry import find_mic
from ase.io import read, write
from scipy.optimize import linear_sum_assignment


ROOT = Path(__file__).resolve().parents[1]
STORE = ROOT / "results/gamma_196943_terminal_archive"
MAP = ROOT / "results/gamma_Li3PO4_endpoint_symmetry_reuse_v1.json"
SOURCE = ROOT / "deployment/polymorph_vacancy_endpoints_v1"
PKG = ROOT / "deployment/gamma_Li3PO4_endpoint_node_fail_recovery_20261118"
OUT = ROOT / "results/gamma_relaxed_geometry_symmetry_probe_v1"


def sha(payload):
    return hashlib.sha256(payload).hexdigest()


def match_pristine(atoms, pristine, limit_A):
    source = np.array(atoms.get_chemical_symbols())
    target = np.array(pristine.get_chemical_symbols())
    if not np.allclose(atoms.cell.array, pristine.cell.array, atol=1e-7, rtol=0):
        raise ValueError("Cannot map a changed supercell")
    vectors = atoms.positions[:, None, :] - pristine.positions[None, :, :]
    _, distances = find_mic(vectors.reshape((-1, 3)), pristine.cell, pbc=True)
    cost = distances.reshape((len(atoms), len(pristine)))
    cost[source[:, None] != target] = np.inf
    rows, indices = linear_sum_assignment(cost**2)
    if (not np.array_equal(rows, np.arange(len(atoms))) or float(cost[rows, indices].max()) > limit_A):
        raise ValueError("Atoms leave the valid assignment neighborhood")
    missing, = set(range(len(pristine))) - set(indices)
    if target[missing] != "Li":
        raise ValueError("Expected exactly a single Li vacancy")
    return indices, missing


def transform(source, ideal_target, pristine, operation):
    """Invert the target-to-canonical map and retain the NEB target atom order."""
    source_slots, vacancy = match_pristine(source, pristine, .5)
    target_slots, target_vacancy = match_pristine(ideal_target, pristine, 1e-6)
    permutation = np.array(operation["pristine_atom_permutation"])
    if permutation[target_vacancy] != vacancy:
        raise ValueError("Operation maps a different vacancy")
    inverted = np.argsort(permutation)
    by_target_slot = {inverted[slot]: i for i, slot in enumerate(source_slots)}
    reorder = [by_target_slot[slot] for slot in target_slots]
    rotation = np.array(operation["fractional_rotation"])
    shift = np.array(operation["fractional_shift"])
    frac = (source.get_scaled_positions(wrap=False) - shift) @ np.linalg.inv(rotation).T
    unfolded = frac[reorder] @ pristine.cell.array
    move, _ = find_mic(unfolded - ideal_target.positions, pristine.cell, pbc=True)
    output = ideal_target.copy()
    output.set_positions(ideal_target.positions + move)
    _, assigned = match_pristine(output, pristine, .5)
    if assigned != target_vacancy or output.get_chemical_symbols() != ideal_target.get_chemical_symbols():
        raise ValueError("Transformed structure differs from the target atom labels")
    cart_rotation = np.array(operation["cartesian_rotation"])
    # Executing the forward operation plus inverse permutation must recover
    # the geometry prior to the mapping, modulo periodic translations.
    restored = (output.get_scaled_positions(wrap=False) @ rotation.T + shift) @ pristine.cell.array
    recovered = restored[np.argsort(reorder)]
    _, error = find_mic(recovered - source.positions, pristine.cell, pbc=True)
    if error.max() > 1e-8:
        raise ValueError("Geometry round trip failed")
    return output, reorder, cart_rotation, float(error.max())


def main():
    mapping = json.loads(MAP.read_bytes())
    audited = json.loads((STORE / "closed_relaxation_audit.json").read_bytes())
    cfg = json.loads((PKG / "manifest.json").read_bytes())
    if sha((PKG / "manifest.json").read_bytes()) != mapping["recovery_manifest_sha256"]:
        raise ValueError("Gamma endpoint recovery package changed")
    original = (SOURCE / "manifest.json").read_bytes()
    if sha(original) != mapping["endpoint_preparation_manifest_sha256"]:
        raise ValueError("Prepared initial-final NEB atom order differs")
    pristine_bytes = (PKG / "perfect_reference_POSCAR").read_bytes()
    if sha(pristine_bytes) != mapping["pristine_SHA256"]:
        raise ValueError("Symmetry map uses a different pristine supercell")
    pristine = read(io.StringIO(pristine_bytes.decode()), format="vasp")
    archive = STORE / "archive200047.zip"
    if sha(archive.read_bytes()) != audited["archive_sha256"]:
        raise ValueError("Gamma source archive changed")
    source_cfg = cfg["previous_node_failure"]
    with ZipFile(archive) as raw:
        payload = raw.read(f"{source_cfg['source_work']}/{source_cfg['restart_stage']}/vasprun.xml")
    if sha(payload) != audited["steps"][-1]["XML_sha256"]:
        raise ValueError("The force-vectors must be bound to the evaluated XML geometry")
    checkpoint = read(io.BytesIO(payload), format="vasp-xml")
    source_forces = checkpoint.get_forces()
    _, checkpoint_vacancy = match_pristine(checkpoint, pristine, .5)
    if checkpoint_vacancy != 0:
        raise ValueError("This force check requires the first vacancy family")
    by_class = {case["class_index"]: case for case in json.loads(original)["cases"] if case["phase"] == "gamma_Li3PO4"}
    rows = []
    OUT.mkdir(exist_ok=True)
    for index in (0, 1, 3):
        case = by_class[index]
        target_name = "final/POSCAR"
        frozen = (SOURCE / case["case"] / target_name).read_bytes()
        if sha(frozen) != case["files"][target_name]:
            raise ValueError("Target path atom order changed")
        ideal = read(io.StringIO(frozen.decode()), format="vasp")
        site = str(case["final_vacancy_index"])
        if index in (0, 1):
            original_structure, forces = checkpoint, source_forces
        else:
            other = by_class[2]
            ideal40 = (SOURCE / other["case"] / target_name).read_bytes()
            if sha(ideal40) != other["files"][target_name]:
                raise ValueError("Unrelaxed second-orbit reference changed")
            original_structure, forces = read(io.StringIO(ideal40.decode()), format="vasp"), None
        mapped, order, rotation, error = transform(
            original_structure, ideal, pristine, mapping["geometry_certificates_to_representative"][site],
        )
        target = OUT / f"class{index}_mapped_POSCAR"
        write(target, mapped, format="vasp", direct=True, sort=False)
        rec = dict(
            class_index=index, expected_vacancy_site=int(site), file=target.name, file_sha256=sha(target.read_bytes()),
            from_canonical_vacancy_site=int(mapping["canonical_vacancy_sites_zero_based"][site]),
            all_127_atoms_mapped=True, source_indices_in_target_order=order,
            roundtrip_max_displacement_A=error, DFT_parity_static_completed=False,
        )
        if forces is not None:
            mapped_forces = forces[order] @ rotation
            if not np.allclose(np.linalg.norm(mapped_forces, axis=1), np.linalg.norm(forces[order], axis=1), atol=1e-9):
                raise ValueError("Cartesian force rotation did not preserve norms")
            jumps, lengths = find_mic(mapped.positions - checkpoint.positions, pristine.cell, pbc=True)
            moving = case["moving_Li_index_after_vacancy"]
            declared = np.array(case["moving_Li_displacement_A"])
            if np.argmax(lengths) != moving or np.dot(jumps[moving], declared) <= 0:
                raise ValueError("Checkpoint transform reversed or replaced the declared NEB hop")
            rec.update(
                source_checkpoint_XML_sha256=sha(payload), modeled_rotated_force_eV_A=mapped_forces.tolist(),
                source_max_force_eV_A=float(np.linalg.norm(forces, axis=1).max()),
                actual_mapped_endpoint_Li_displacement_A=jumps[moving].tolist(),
                difference_from_pristine_hop_A=float(np.linalg.norm(jumps[moving] - declared)),
            )
        rows.append(rec)
    report = dict(
        source_map_sha256=sha(MAP.read_bytes()), source_raw_checkpoint_audit_sha256=sha((STORE / "closed_relaxation_audit.json").read_bytes()),
        geometries=rows, new_endpoint_calculation_performed=False, endpoint_admitted=False,
        scope="First-orbit geometries 4 and 26 are transforms of an actual, still unconverged GPU force geometry. "
              "Second-orbit geometry 44 is a transform of the pristine site-40 vacancy. The force predictions "
              "are rotated reference vectors for a future exact DFT static check.",
    )
    (OUT / "analysis.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print([(r["class_index"], r["expected_vacancy_site"], r["roundtrip_max_displacement_A"],
            r.get("difference_from_pristine_hop_A")) for r in rows])


if __name__ == "__main__":
    main()
