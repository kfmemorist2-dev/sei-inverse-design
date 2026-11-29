"""Admit SG31 endpoint pairs by independently replaying their Slurm raw archives."""

import argparse
import json
import zipfile
from pathlib import Path, PurePosixPath

import numpy as np
from ase.geometry import find_mic
from ase.io import read
from pymatgen.io.ase import AseAtomsAdaptor
from pymatgen.io.vasp import Incar, Poscar
from pymatgen.symmetry.analyzer import SpacegroupAnalyzer

from audit_Li2O_80atom_endpoints_20261120 import ROOT, replay, sha
from audit_vacancy_endpoints import identify_vacancy

CASE = "SG31_phosphate_strict_endpoints_GPU_v1"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def audit_endpoints(source, accounting, case_name=CASE):
    package = ROOT / "deployment" / case_name
    manifest = (package / "manifest.json").read_bytes()
    config = json.loads(manifest)
    entries = {row["material_id"]: row for row in config["materials"]}
    perfect = Poscar.from_file(package / "perfect_reference_POSCAR").structure
    signature = [
        dict(atomspertype=size, element=element, valence=paw["ZVAL"], pseudopotential=paw["TITEL"])
        for (element, size), paw in zip(config["species_counts"], config["PAW_metadata"], strict=True)
    ]
    completed = {}
    for path in sorted(source.glob("job*.json")):
        receipt = json.loads(path.read_bytes())
        entry = entries[receipt["material_id"]]
        job, array, index = (receipt[key] for key in ("source_job", "array_job", "index"))
        case = entry["case"]
        require(index == entry["index"] and case not in completed, f"Wrong or repeated endpoint index for {path}")
        require(receipt["worker_exit_code"] == 0, f"Worker unsuccessful for {case}")
        scheduler = next(
            (line for line in accounting if line.startswith(f"{array}_{index}|{job}|COMPLETED|0:0|")), None
        )
        require(scheduler is not None, f"Missing Slurm completion evidence for {case}")
        bundle = path.with_suffix(".zip")
        require(bundle.stat().st_size == receipt["bytes"] and sha(bundle.read_bytes()) == receipt["sha256"],
                f"Archive receipt mismatch for {case}")
        prefix = f"campaigns/{case_name}/{case}/job_{job}/"
        base = f"deployment/{case_name}/"
        with zipfile.ZipFile(bundle) as raw:
            names = raw.namelist()
            require(len(names) == len(set(names)) and not any(
                PurePosixPath(name).is_absolute() or ".." in PurePosixPath(name).parts
                or PurePosixPath(name).name in {"POTCAR", "WAVECAR", "CHGCAR", "CHG", "WAVEDER"}
                for name in names
            ), f"Unexpected member in {bundle.name}")
            require(raw.read(base + "manifest.json") == manifest, f"Wrong frozen package for {case}")
            for name, digest in config["files"].items():
                require(sha(raw.read(base + name)) == digest == sha((package / name).read_bytes()),
                        f"Frozen file differs: {name}")
            require(raw.read(prefix + "executed_driver.py") == raw.read(base + "run_endpoint.py"),
                    f"Wrong executed driver for {case}")
            state = json.loads(raw.read(prefix + "status.json"))
            require(state["entry"] == entry and state["job"] == str(job)
                    and state["package_manifest_sha256"] == sha(manifest)
                    and state["stage"] == "closed_requires_independent_raw_audit",
                    f"Endpoint did not reach its terminal gate: {case}")
            rows = json.loads(raw.read(prefix + "partial_result.json"))
            require(3 <= len(rows) <= config["maximum_chunks"] + 1 and
                    [row["label"] for row in rows] == [
                        *(f"relax_chunk_{i:02d}" for i in range(1, len(rows))), "final_static"
                    ], f"Unexpected sequence of calls for {case}")
            geometry = read(package / case / "POSCAR", format="vasp")
            template = Incar.from_file(package / case / "INCAR")
            proofs = []
            consecutive = 0
            for row in rows:
                label = row["label"]
                require((consecutive == 2) == (label == "final_static"), f"Wrong force gate ordering: {case}")
                proof, geometry, _ = replay(raw, prefix, label, geometry, config, signature, template, job, row)
                consecutive = consecutive + 1 if proof["force_eV_A"] <= config["force_limit_eV_A"] else 0
                proofs.append(proof)
            require(proofs[-1]["force_eV_A"] <= config["force_limit_eV_A"], f"Final force gate failed: {case}")
        vacancy = identify_vacancy(perfect, AseAtomsAdaptor.get_structure(geometry))
        require(vacancy["vacancy_site_in_pristine"] == entry["expected_vacancy_site"],
                f"Final vacancy identity changed: {case}")
        completed[case] = (geometry, dict(job=job, scheduler=scheduler,
            archive_sha256=receipt["sha256"], vacancy=vacancy, stages=proofs))
    return config, sha(manifest), perfect, completed


def paired_results(config, perfect, completed):
    site_orbit = SpacegroupAnalyzer(perfect, symprec=1e-5).get_symmetry_dataset().equivalent_atoms
    pairs = []
    for path in config["paired_NEB_candidates"]:
        index = path["class_index"]
        start, finish = path["initial"], path["final"]
        if start not in completed or finish not in completed:
            pairs.append(dict(class_index=index, ready_for_pilot_NEB=False,
                              missing_endpoints=[name for name in (start, finish) if name not in completed]))
            continue
        (initial, initial_audit), (final, final_audit) = completed[start], completed[finish]
        delta, distances = find_mic(final.positions - initial.positions, initial.cell, pbc=True)
        moving = path["moving_atom_index"]
        error = float(np.linalg.norm(delta[moving] + path["class_representative"]["displacement_A"]))
        left, right = (a["vacancy"]["vacancy_site_in_pristine"] for a in (initial_audit, final_audit))
        equivalent = bool(site_orbit[left] == site_orbit[right])
        signed_energy = final_audit["stages"][-1]["energy_eV"] - initial_audit["stages"][-1]["energy_eV"]
        same_orbit_gate_eV = 0.0005
        ready = bool(error <= 0.5 and np.argmax(distances) == moving
                     and (not equivalent or abs(signed_energy) <= same_orbit_gate_eV))
        pairs.append(dict(class_index=index, ready_for_pilot_NEB=ready, moving_atom_index=moving,
                          relaxed_Li_displacement_A=delta[moving].tolist(), branch_deviation_A=error,
                          symmetry_equivalent_sites=equivalent, signed_endpoint_difference_eV=signed_energy,
                          equivalent_site_tolerance_eV=same_orbit_gate_eV if equivalent else None))
    return pairs


def main():
    if not __debug__:
        raise RuntimeError("Raw audit requires Python assertions enabled")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("receipts", type=Path)
    cli.add_argument("accounting", type=Path, help="sacct -X -n -P -o JobID,JobIDRaw,State,ExitCode,NodeList")
    cli.add_argument("output", type=Path)
    cli.add_argument("--package", choices=(CASE, CASE + "_py39"), default=CASE)
    args = cli.parse_args()
    if not args.receipts.is_dir():
        cli.error("receipts directory does not exist")
    config, digest, perfect, endpoints = audit_endpoints(
        args.receipts, args.accounting.read_text(encoding="utf-8-sig").splitlines(), args.package
    )
    result = dict(package_manifest_sha256=digest, endpoints={key: row for key, (_, row) in endpoints.items()},
                  pairs=paired_results(config, perfect, endpoints), migration_barriers_eV=None,
                  ionic_conductivity_S_cm=None)
    with args.output.open("x", encoding="utf-8") as handle:
        json.dump(result, handle, indent=2, allow_nan=False)
        handle.write("\n")


if __name__ == "__main__":
    main()
