"""Materialize SG31 NEB image seeds only from independently accepted endpoint pairs."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from ase.geometry import find_mic
from ase.io import read, write
from ase.mep import NEB

from audit_SG31_strict_endpoint_results import PACKAGE, ROOT, audit_endpoints, paired_results

GRAPH = ROOT / "results/phosphate_polymorph_hop_coverage_v1.json"
JOB = 200038


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def interpolate(initial, final, path):
    if (len(initial) != 127 or len(final) != 127
            or not np.allclose(initial.cell.array, final.cell.array, atol=1e-7, rtol=0)
            or initial.get_chemical_symbols() != final.get_chemical_symbols()):
        raise ValueError("A path must start and end in the identical cell and atom index ordering")
    partner, mass = find_mic(final.positions - initial.positions, initial.cell, pbc=True)
    atom = path["moving_atom_index"]
    hop = -np.asarray(path["class_representative"]["displacement_A"])
    if np.argmax(mass) != atom or np.linalg.norm(partner[atom] - hop) > .5:
        raise ValueError("Prepared geometry folds a different periodic hop")
    images = [initial.copy(), *(initial.copy() for _ in range(5)), final.copy()]
    # ASE's IDPP may attach a temporary calculator, which must be removed from
    # the writeable image seed. The endpoints retain their exact geometries.
    NEB(images, method="improvedtangent").interpolate(method="idpp", mic=True)
    for img in images:
        img.calc = None
    minimum_gap = min(float(np.min(im.get_all_distances(mic=True) + 1000 * np.eye(127))) for im in images)
    if minimum_gap <= .90:
        raise ValueError("The geometry-only interpolation has an atom pair closer than 0.90 Å")
    sequence = np.array([im.positions[atom] for im in images])
    increments, lengths = find_mic(np.diff(sequence, axis=0), initial.cell, pbc=True)
    actual = increments.sum(axis=0)
    if not np.allclose(actual, partner[atom], atol=1e-6, rtol=0):
        raise ValueError("Continuous image path differs from the requested periodic branch")
    progress = increments @ (actual / np.linalg.norm(actual))
    if min(progress) <= 0:
        raise ValueError("The interpolated moving ion reverses its projected progress")
    return images, dict(
        moving_atom=atom, continuous_Li_displacement_A=actual.tolist(),
        maximum_adjacent_Li_increment_A=float(max(lengths)),
        minimum_separation_in_seed_images_A=minimum_gap,
        projected_progress_monotone=True, images=len(images),
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--preflight", action="store_true", help="Exercise interpolation on unconverged archived seeds.")
    parser.add_argument("--receipts", type=Path)
    parser.add_argument("--accounting", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if not args.preflight and not (args.receipts and args.accounting):
        parser.error("Final preparation requires the archive directory and verified Slurm accounting")
    path = PACKAGE / "manifest.json"
    config = json.loads(path.read_bytes())
    hashes = config["files"]
    topology = json.loads(GRAPH.read_bytes())["phases"]["SG31"]["periodic_geometry"]
    options = [set(row) for row in topology["smallest_connected_class_sets"]]
    if not options or any(not option <= {1, 2, 3, 4} for option in options):
        raise ValueError("The archived minimum connectivity policies changed")
    geometries, endpoint_records = {}, {}
    if args.preflight:
        for row in config["materials"]:
            name = row["case"] + "/POSCAR"
            if sha(PACKAGE / name) != hashes[name]:
                raise ValueError("Screening seed changed")
            geometries[row["case"]] = read(PACKAGE / name, format="vasp")
            endpoint_records[row["case"]] = dict(last_screening_force_eV_A=row["source"]["max_force_eV_A"])
        selected = min(options, key=lambda subset: tuple(sorted(subset)))
    else:
        accounting = args.accounting.read_text(encoding="utf-8-sig").splitlines()
        if not accounting or any(not line.startswith(f"{JOB}_") for line in accounting if line.strip()):
            raise ValueError("Require only independently verified accounting for array 200038")
        cfg, digest, perfect, completed = audit_endpoints(args.receipts, accounting)
        if digest != sha(path):
            raise ValueError("The strict source endpoint audit uses a different frozen package")
        ready = {row["class_index"] for row in paired_results(cfg, perfect, completed) if row["ready_for_pilot_NEB"]}
        available = [option for option in options if option <= ready]
        if not available:
            raise ValueError("No fully accepted spanning route set is available")
        selected = min(available, key=lambda subset: tuple(sorted(subset)))
        for name, (geometry, record) in completed.items():
            geometries[name], endpoint_records[name] = geometry, record
    rows, generated = [], {}
    for item in config["paired_NEB_candidates"]:
        index = item["class_index"]
        if index not in selected:
            continue
        start, finish = item["initial"], item["final"]
        images, check = interpolate(geometries[start], geometries[finish], item)
        rows.append(dict(class_index=index, source_endpoints=[endpoint_records[name] for name in (start, finish)],
                         geometry_check=check, migration_barrier_eV=None))
        if not args.preflight:
            generated[index] = images
    output = args.output.resolve()
    output.mkdir(parents=True, exist_ok=False)
    for row in rows:
        index = row["class_index"]
        if index in generated:
            traj = output / f"class{index}_initial_images.traj"
            write(traj, generated[index])
            row.update(trajectory=traj.name, trajectory_sha256=sha(traj))
    report = dict(
        source_endpoint_manifest_sha256=sha(path), source_connectivity_sha256=sha(GRAPH),
        connectivity_class_options=[sorted(item) for item in options], selected_classes=sorted(selected),
        used_unconverged_screening_seeds=args.preflight, actual_endpoint_pair_accepted=not args.preflight,
        ready_for_pilot_NEB=not args.preflight, DFT_NEB_jobs_submitted=False,
        n_intermediate_images=5, paths=rows,
    )
    (output / "analysis.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(json.dumps([dict(class_index=row["class_index"], **row["geometry_check"]) for row in rows]))


if __name__ == "__main__":
    main()
