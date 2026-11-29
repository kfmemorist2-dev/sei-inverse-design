"""Embed the same Li2O vacancy-neighborhood displacements in two periodic cells."""

import hashlib
import io
import json
from pathlib import Path

import numpy as np
from ase.geometry import find_mic, minkowski_reduce
from ase.io import read, write
from scipy.optimize import linear_sum_assignment


ROOT = Path(__file__).resolve().parents[1]
DEPLOY = ROOT / "deployment"
SOURCE = DEPLOY / "Li2O_matched_k_size_controls_GPU_v1"
CASE = "Li2O_common_core_size_GPU_v1"
DEST = DEPLOY / CASE
REFS = {23: "Li2O_strict_parent_endpoints_v1", 80: "Li2O_3x3x3_strict_endpoints_GPU_v1"}
RADIUS_A = 3.0


def sha(data):
    return hashlib.sha256(data).hexdigest()


def pristine(size, cfg):
    source = DEPLOY / REFS[size]
    raw = (source / "perfect_reference_POSCAR").read_bytes()
    manifest = json.loads((source / "manifest.json").read_bytes())
    if sha(raw) != manifest["files"]["perfect_reference_POSCAR"]:
        raise ValueError("Pristine structure hash mismatch")
    structure = read(io.StringIO(raw.decode()), format="vasp")
    path = f"size{size}/initial/POSCAR"
    raw_initial = (SOURCE / path).read_bytes()
    if sha(raw_initial) != cfg["files"][path]:
        raise ValueError("Relaxed initial snapshot differs")
    initial = read(io.StringIO(raw_initial.decode()), format="vasp")
    assert np.allclose(structure.cell, initial.cell, atol=1e-8, rtol=0)
    reduced, _ = minkowski_reduce(structure.cell)
    assert RADIUS_A < np.linalg.norm(reduced, axis=1).min() / 2
    _, distances = find_mic((initial.positions[:, None] - structure.positions).reshape(-1, 3), structure.cell, pbc=True)
    cost = distances.reshape(len(initial), len(structure))
    cost[initial.numbers[:, None] != structure.numbers] = np.inf
    atoms, sites = linear_sum_assignment(cost**2)
    assert np.array_equal(atoms, np.arange(size)) and cost[atoms, sites].max() < .5
    vacancy, = set(range(len(structure))) - set(sites)
    assert structure[vacancy].symbol == "Li"
    vectors, radius = find_mic(structure.positions - structure.positions[vacancy], structure.cell, pbc=True)
    core = np.flatnonzero((radius < RADIUS_A) & (np.arange(len(radius)) != vacancy))
    return structure, sites, vectors, core, raw


def main():
    src = (SOURCE / "manifest.json").read_bytes()
    cfg = json.loads(src)
    source = pristine(23, cfg)
    ref, slots, vectors, core, _ = source
    offsets = {}
    for label in ("initial", "saddle"):
        path = f"size23/{label}/POSCAR"
        raw = (SOURCE / path).read_bytes()
        assert sha(raw) == cfg["files"][path]
        frame = read(io.StringIO(raw.decode()), format="vasp")
        assert np.array_equal(frame.numbers, ref.numbers[slots])
        move, _ = find_mic(frame.positions - ref.positions[slots], ref.cell, pbc=True)
        offsets[label] = {int(slot): vector for slot, vector in zip(slots, move) if slot in core}
    assert len(core) == 10
    payload = {name: (SOURCE / name).read_bytes() for name in cfg["files"] if not name.endswith("/POSCAR")}
    mapping = {}
    for size, entry in zip((23, 80), cfg["materials"], strict=True):
        crystal, sites, neighbors, core_ids, raw = pristine(size, cfg)
        distance = np.linalg.norm(vectors[core, None] - neighbors[None, core_ids], axis=2)
        distance[ref.numbers[core, None] != crystal.numbers[None, core_ids]] = np.inf
        a, b = linear_sum_assignment(distance)
        assert len(a) == len(core_ids) == len(core) and distance[a, b].max() < 1e-7
        target_to_source = dict(zip(core_ids[b], core[a], strict=True))
        mapping[str(size)] = {int(site): int(original) for site, original in target_to_source.items()}
        payload[f"pristine_size{size}_POSCAR"] = raw
        for record in entry["model"]["records"]:
            label = record["folder"]
            frame = crystal[sites]
            for index, site in enumerate(sites):
                if site in target_to_source:
                    frame.positions[index] += offsets[label][target_to_source[site]]
            _, displacements = find_mic(frame.positions - crystal.positions[sites], frame.cell, pbc=True)
            assert np.count_nonzero(displacements > 1e-6) <= len(core)
            buffer = io.StringIO()
            write(buffer, frame, format="vasp", direct=True, vasp5=True)
            data = buffer.getvalue().encode()
            replay = read(io.StringIO(data.decode()), format="vasp")
            assert np.array_equal(replay.numbers, frame.numbers) and np.allclose(replay.positions, frame.positions, atol=1e-9)
            payload[f"size{size}/{label}/POSCAR"] = data
            record["source_POSCAR_sha256"] = sha(data)
    payload["run.sbatch"] = payload["run.sbatch"].replace(SOURCE.name.encode(), CASE.encode()).replace(
        b"sei_Li2O_size_k", b"sei_Li2O_core").replace(b"Li2O_size_k_", b"Li2O_core_")
    cfg.update(case=CASE, predecessor_manifest_sha256=sha(src), radius_A=RADIUS_A, matched_pristine_slots=mapping,
               scope="Two common-core frozen energy differences with identical local displacements and ideal exterior; no new saddle relaxation.",
               files={name: sha(data) for name, data in payload.items()})
    manifest = (json.dumps(cfg, indent=2) + "\n").encode()
    payload["manifest.json"] = manifest
    DEST.mkdir()
    for name, data in payload.items():
        destination = DEST / name
        destination.parent.mkdir(exist_ok=True, parents=True)
        destination.write_bytes(data)
    print(sha(manifest))


if __name__ == "__main__":
    main()
