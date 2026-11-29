"""Replay β-Li3N escape or class-1 outputs against their frozen inputs."""

import argparse
import json
import re
from pathlib import Path, PurePosixPath
from zipfile import ZipFile

import numpy as np
from ase.geometry import find_mic
from ase.io import read
from pymatgen.io.ase import AseAtomsAdaptor
from pymatgen.io.vasp import Incar, Poscar

from audit_Li2O_80atom_endpoints_20261120 import ROOT, replay, sha
from audit_vacancy_endpoints import identify_vacancy


PACKAGES = {
    "P40_escape": ("beta_Li3N_negative_direction_escape_GPU_v1_P40", "beta_escape_P40_submission.json", "p40_job"),
    "main_class1": ("beta_Li3N_class1_strict_endpoints_GPU_v1", "beta_Li3N_class1_strict_endpoints_GPU_v1_submission.json", "job"),
    "main_escape": ("beta_Li3N_negative_direction_escape_GPU_v1", "beta_Li3N_negative_direction_escape_GPU_v1_submission.json", "job"),
}


def parse_accounting(path, mode):
    rows = {}
    for line in path.read_text(encoding="utf-8-sig").splitlines():
        if mode == "P40_escape":
            values = dict(part.split("=", 1) for part in line.split() if "=" in part)
            if not {"JobId", "ArrayJobId", "ArrayTaskId", "JobState"} <= values.keys():
                continue
            job = int(values["JobId"])
            rows[job] = dict(array=int(values["ArrayJobId"]), index=int(values["ArrayTaskId"]),
                             state=values["JobState"], exit=values["ExitCode"],
                             expected_GRES=values["TresPerNode"] == "gres/gpu:p40:1", source="scontrol")
        else:
            match = re.fullmatch(r"(\d+)_(\d+)\|(\d+)\|([^|]+)\|([^|]+)\|([^|]+)", line)
            if match:
                array, index, job, state, code, _ = match.groups()
                rows[int(job)] = dict(array=int(array), index=int(index), state=state, exit=code,
                                      expected_GRES=True, source="sacct")
    return rows


def branch(raw_path, receipt, package, conf, manifest, entry, proof, mode):
    job = receipt["source_job"]
    if not proof or (proof["array"], proof["index"]) != (receipt["array_job"], entry["index"]) or not proof["expected_GRES"]:
        raise ValueError(f"Missing or mismatched scheduler evidence for job {job}")
    if proof["state"] in {"FAILED", "CANCELLED", "NODE_FAIL", "TIMEOUT", "OUT_OF_MEMORY"}:
        raise ValueError(f"Scheduler reports unsuccessful job {job}")
    if (mode != "P40_escape" and proof["state"] != "COMPLETED") or (
        proof["state"] == "COMPLETED" and proof["exit"] != "0:0"
    ):
        raise ValueError("Scheduler does not verify successful completion")
    if raw_path.stat().st_size != receipt["bytes"] or sha(raw_path.read_bytes()) != receipt["sha256"]:
        raise ValueError(f"Archive does not match receipt for job {job}")
    case = entry["case"]
    prefix = f"campaigns/{conf['case']}/{case}/job_{job}/"
    base = f"deployment/{conf['case']}/"
    with ZipFile(raw_path) as raw:
        names = raw.namelist()
        if len(names) != len(set(names)) or any(
            PurePosixPath(name).is_absolute() or ".." in PurePosixPath(name).parts
            or PurePosixPath(name).name in {"POTCAR", "WAVECAR", "CHGCAR", "CHG", "WAVEDER"}
            for name in names
        ):
            raise ValueError("Unexpected archive members")
        if raw.read(base + "manifest.json") != manifest:
            raise ValueError("Archived manifest differs")
        for name, digest in conf["files"].items():
            if sha((package / name).read_bytes()) != digest or sha(raw.read(base + name)) != digest:
                raise ValueError(f"Changed frozen file: {name}")
        if raw.read(prefix + "executed_driver.py") != raw.read(base + "run_endpoint.py"):
            raise ValueError("Archive does not include the executed driver")
        status = json.loads(raw.read(prefix + "status.json"))
        if (status["entry"] != entry or status["job"] != str(job) or status["endpoint_admitted"]
                or status["package_manifest_sha256"] != sha(manifest)):
            raise ValueError("Worker identity differs")
        partial = prefix + "partial_result.json"
        stages = json.loads(raw.read(partial)) if partial in names else []
        limit = conf["force_limit_eV_A"]
        geometry = read(package / case / "POSCAR", format="vasp")
        template = Incar.from_file(package / case / "INCAR")
        signature = [dict(atomspertype=count, element=symbol, valence=component["ZVAL"],
                          pseudopotential=component["TITEL"])
                     for (symbol, count), component in zip(conf["species_counts"], conf["PAW_metadata"], strict=True)]
        consecutive, checks = 0, []
        for index, saved in enumerate(stages, 1):
            label = saved["label"]
            static = label == "final_static"
            if static != (consecutive == 2) or (static and index != len(stages)) or (
                not static and (label != f"relax_chunk_{index:02d}" or index > conf["maximum_chunks"])
            ):
                raise ValueError("Unexpected relaxation or final-static ordering")
            if mode == "P40_escape":
                backend = json.loads(raw.read(prefix + label + "/GPU_backend.json"))
                if "GPU_KERNEL_EXECUTED" not in backend["openacc_probe"]:
                    raise ValueError("No actual P40 GPU kernel proof")
            audited, geometry, _ = replay(raw, prefix, label, geometry, dict(conf, charge_e=-1),
                                           signature, template, job, saved)
            consecutive = consecutive + 1 if audited["force_eV_A"] <= limit else 0
            checks.append(audited)
        vacancy = None
        reference = package / "perfect_reference_POSCAR"
        if not reference.exists():
            reference = ROOT / "deployment/polymorph_vacancy_endpoints_v1/beta_Li3N_ideal_class0/perfect_reference_POSCAR"
        if checks:
            vacancy = identify_vacancy(Poscar.from_file(reference).structure, AseAtomsAdaptor.get_structure(geometry))
        closed = bool(checks and checks[-1]["label"] == "final_static" and checks[-1]["force_eV_A"] <= limit)
        target = entry.get("expected_vacancy_site")
        if target is not None and vacancy and vacancy["vacancy_site_in_pristine"] != target:
            closed = False
        worker_closed = status["stage"] == "closed_requires_independent_raw_audit"
        if closed != worker_closed or receipt["worker_exit_code"] != 0 and worker_closed:
            raise ValueError("Terminal force or vacancy gate disagrees with the worker record")
        center = package / "center_POSCAR"
        motion = None
        if checks and center.exists():
            start = read(center, format="vasp")
            displacement, distances = find_mic(geometry.positions - start.positions, start.cell, pbc=True)
            direction = np.array(json.loads((package / "direction.json").read_bytes()))
            motion = dict(projection_A=float(np.sum(displacement * direction)), max_atom_shift_A=float(max(distances)))
    return dict(branch=case, worker_job=job, recorded_scheduler=proof, terminal_worker_exit_code=receipt["worker_exit_code"],
                terminal_scheduler_success_confirmed=proof["state"] == "COMPLETED" and proof["exit"] == "0:0",
                raw_checks=checks, force_and_expected_vacancy_gate_passed=closed,
                vacancy_assignment=vacancy, motion_from_probe_center=motion, endpoint_local_minimum_proven=False)


def main():
    if not __debug__:
        raise RuntimeError("The raw replay requires Python assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=PACKAGES)
    parser.add_argument("receipts", type=Path)
    parser.add_argument("scheduler", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    case, submission, key = PACKAGES[args.mode]
    sub = json.loads((ROOT / "results" / submission).read_bytes())
    package = ROOT / "deployment" / case
    manifest = (package / "manifest.json").read_bytes()
    if sha(manifest) != sub["manifest_sha256"]:
        raise ValueError("Unexpected package for submission")
    cfg = json.loads(manifest)
    scheduler = parse_accounting(args.scheduler, args.mode)
    audited = {}
    for path in args.receipts.glob("job*.json"):
        receipt = json.loads(path.read_bytes())
        index = receipt["index"]
        entry = cfg["materials"][index]
        if (receipt["array_job"] != sub[key] or entry["index"] != index
                or entry["material_id"] != receipt["material_id"] or receipt["scientific_admission"] or index in audited):
            raise ValueError("Receipt identity differs or is duplicated")
        audited[index] = branch(path.with_suffix(".zip"), receipt, package, cfg, manifest, entry,
                                scheduler.get(receipt["source_job"]), args.mode)
    output = dict(mode=args.mode, source_array=sub[key], audited=audited,
                  outstanding=[r["case"] for r in cfg["materials"] if r["index"] not in audited],
                  absolute_transport_admitted=False, migration_barriers_eV=None)
    with args.output.open("x", encoding="utf-8") as handle:
        json.dump(output, handle, indent=2, allow_nan=False)
        handle.write("\n")
    print(json.dumps(output))


if __name__ == "__main__":
    main()
