"""Replay gamma Li3PO4's closed GPU relaxations before its terminal NODE_FAIL."""

import hashlib
import io
import json
import xml.etree.ElementTree as ET
from pathlib import Path
from zipfile import ZipFile

import numpy as np
from ase.geometry import find_mic
from ase.io import read
from scipy.optimize import linear_sum_assignment

from audit_closed_level1_GPU_case_v1 import same_geometry
from neb_raw_identity_contract import paw_signature, require_normal_gpu_termination, require_same_paw
from vasp_runtime_precision_contract import require_actual_ediff

ROOT = Path(__file__).resolve().parents[1]
CASE = ROOT / "results/gamma_196943_terminal_archive"
PACKAGE = ROOT / "deployment/gamma_Li3PO4_endpoint_node_fail_recovery_20261118"


def digest(payload):
    return hashlib.sha256(payload).hexdigest()


def poscar(payload):
    return read(io.StringIO(payload.decode()), format="vasp")


def vacancy_assignment(atoms, perfect):
    li_sites = [i for i, symbol in enumerate(perfect.get_chemical_symbols()) if symbol == "Li"]
    occupied = atoms.positions[np.array(atoms.get_chemical_symbols()) == "Li"]
    distances = occupied[:, None, :] - perfect.positions[li_sites][None, :, :]
    _, distances = find_mic(distances.reshape(-1, 3), perfect.cell, pbc=True)
    scores = distances.reshape(len(occupied), len(li_sites))
    row, col = linear_sum_assignment(scores**2)
    void, = sorted(set(range(len(li_sites))) - set(col))
    return li_sites[void], float(scores[row, col].max())


def audit():
    receipt = json.loads((CASE / "receipt200047.json").read_bytes())
    archive = CASE / "archive200047.zip"
    config = json.loads((PACKAGE / "manifest.json").read_bytes())
    source = config["previous_node_failure"]
    if digest(archive.read_bytes()) != receipt["sha256"] or archive.stat().st_size != receipt["bytes"]:
        raise ValueError("Original terminal archive does not match its receipt")
    perfect_raw = (PACKAGE / "perfect_reference_POSCAR").read_bytes()
    parent_raw = (PACKAGE / "source_parent_vasprun.xml").read_bytes()
    for name, payload in (("perfect_reference_POSCAR", perfect_raw), ("source_parent_vasprun.xml", parent_raw)):
        if digest(payload) != config["files"][name]:
            raise ValueError("Pristine parent reference changed")
    perfect = poscar(perfect_raw)
    pristine_signature = paw_signature(parent_raw)
    counts = (47, 16, 64)
    signature = [dict(row, atomspertype=count) for row, count in zip(pristine_signature, counts, strict=True)]
    available = (PACKAGE / "initial_static/POSCAR").read_bytes()
    if digest(available) != config["files"]["initial_static/POSCAR"]:
        raise ValueError("Declared initiation structure differs")
    vacancy_site, _ = vacancy_assignment(poscar(available), perfect)
    steps = []
    with ZipFile(archive) as raw:
        expected_source = f"{source['source_job']}|NODE_FAIL|0:0"
        if raw.read("source_scontrol.txt").decode().strip() != expected_source:
            raise ValueError("Archive does not prove the source terminal state")
        prefix = source["source_work"] + "/"
        partial = json.loads(raw.read(prefix + "partial_result.json"))
        provenance = json.loads(raw.read(prefix + "provenance.json"))
        assert provenance["actual_PAW_signature"] == signature
        assert provenance["PAW_sha256"] == config["expected_PAW_sha256"]
        labels = [f"relax_chunk_{i:02d}" for i in range(1, source["closed_relaxation_stages"] + 1)]
        if list(partial) != labels:
            raise ValueError("Archived closed relaxation sequence is incomplete")
        for label in labels:
            leaf = prefix + label + "/"
            xml = raw.read(leaf + "vasprun.xml")
            tree = ET.fromstring(xml)
            outcar = raw.read(leaf + "OUTCAR")
            require_normal_gpu_termination(outcar, raw.read(leaf + "vasp.stdout"))
            require_same_paw(xml, signature)
            backend = json.loads(raw.read(leaf + "GPU_backend.json"))
            if (backend["binary_sha256"] != config["required_GPU_binary_sha256"]
                    or backend["Slurm_job_id"] != str(source["source_job"]) or backend["CPU_fallback_allowed"]
                    or len(backend["CUDA_VISIBLE_DEVICES"].split(",")) != config["allocation"]["gpus"]):
                raise ValueError("Unexpected source GPU allocation or backend")

            def actual(name):
                return tree.find(f"parameters//i[@name='{name}']").text.strip()

            require_actual_ediff(outcar, 1e-8, actual("EDIFF"))
            for key, value in dict(ENMAX=1050, NELECT=606, NELM=220, IBRION=2, ISIF=2, ISYM=0,
                                   ISPIN=1, NSW=8, ISMEAR=0, SIGMA=.05).items():
                if float(actual(key)) != value:
                    raise ValueError(f"Actual DFT setting differs: {key}")
            if actual("GGA") != "PE" or any(actual(tag) != "F" for tag in (
                "LHFCALC", "LDAU", "LSORBIT", "LNONCOLLINEAR",
            )):
                raise ValueError("Wrong PBE or scalar Hamiltonian")
            if list(map(int, tree.find("kpoints/generation/v[@name='divisions']").text.split())) != [4, 4, 4]:
                raise ValueError("Wrong actual k-point mesh")
            ionic = tree.findall("calculation")
            frames = read(io.BytesIO(xml), format="vasp-xml", index=":")
            if len(ionic) != len(frames) or not 1 <= len(frames) <= 8:
                raise ValueError("Wrong count of closed ionic records")
            if any(not 0 < len(record.findall("scstep")) < int(actual("NELM")) for record in ionic):
                raise ValueError("Archived SCF sequence did not converge")
            pos = poscar(raw.read(leaf + "POSCAR"))
            same_geometry(pos, poscar(available))
            same_geometry(frames[0], pos)
            if len(pos) != 127 or sum(row["atomspertype"] * row["valence"] for row in signature) - float(actual("NELECT")) != -1:
                raise ValueError("Wrong charged-vacancy model")
            for frame in frames:
                if (frame.get_chemical_symbols() != pos.get_chemical_symbols()
                        or not np.allclose(frame.cell.array, perfect.cell.array, rtol=0, atol=1e-7)):
                    raise ValueError("Atom or fixed-cell identity changed within the archive")
            force = [float(np.linalg.norm(frame.get_forces(), axis=1).max()) for frame in frames]
            if not np.isfinite(force).all():
                raise ValueError("Nonfinite raw force")
            energy = float(ionic[-1].find("energy/i[@name='e_0_energy']").text)
            reported = json.loads(raw.read(leaf + "completed.json"))
            prediction = partial[label]
            if not (digest(xml) == prediction["XML_sha256"]
                    and np.isclose(energy, prediction["energy_eV"], atol=1e-8, rtol=0)
                    and np.isclose(force[-1], reported["max_force_eV_A"], atol=1e-8, rtol=0)):
                raise ValueError("Raw energy, forces or digest differs from the source driver")
            available = raw.read(leaf + "CONTCAR")
            restart = poscar(available)
            _, checkpoint_offset = find_mic(restart.positions - frames[-1].positions, perfect.cell, pbc=True)
            assigned_site, displacement = vacancy_assignment(restart, perfect)
            if assigned_site != vacancy_site:
                raise ValueError("Closest periodic site assignment changed the vacant site")
            steps.append(dict(
                label=label, actual_ionic_steps=len(frames), force_sequence_eV_A=force,
                last_evaluated_energy_eV=energy, last_evaluated_force_gate_pass=bool(force[-1] <= config["force_limit_eV_A"]),
                XML_sha256=digest(xml), restart_CONTCAR_sha256=digest(available),
                maximum_restart_to_last_evaluated_displacement_A=float(max(checkpoint_offset)),
                vacancy_assignment_zero_based=assigned_site,
                maximum_assigned_Li_displacement_from_perfect_A=displacement,
            ))
        incomplete_label = f"relax_chunk_{len(steps)+1:02d}"
        if prefix + incomplete_label + "/completed.json" in raw.namelist():
            raise ValueError("Check if an additional source displacement can be admitted")
    if (steps[-1]["XML_sha256"] != source["XML_sha256"] or digest(available) != source["seed_sha256"]
            or available != (PACKAGE / "restart_POSCAR").read_bytes()):
        raise ValueError("Verified last closed checkpoint differs from pending continuation")
    static_start = config["source_raw_static_audit"]
    if not static_start["static_raw_replay_passed"]:
        raise ValueError("Before/after energy comparison requires the archived static reference")
    return dict(
        archive_sha256=receipt["sha256"], source_terminal_proof=expected_source,
        recovery_manifest_sha256=digest((PACKAGE / "manifest.json").read_bytes()), steps=steps,
        next_incomplete_stage_excluded=incomplete_label,
        initial_static_energy_eV=static_start["static_energy_eV"],
        last_minus_initial_evaluated_energy_eV=steps[-1]["last_evaluated_energy_eV"] - static_start["static_energy_eV"],
        endpoint_force_gate_eV_A=config["force_limit_eV_A"], stable_endpoint_admitted=False,
        raw_site_check_scope="Closest periodic Li-site assignment of archived restart geometries only. "
                             "The assignment retains the intended vacant site; dynamical stability is unresolved.",
    )


if __name__ == "__main__":
    report = audit()
    (CASE / "closed_relaxation_audit.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n",
                                                      encoding="utf-8")
    for step in report["steps"]:
        print(step["label"], step["force_sequence_eV_A"][-1], step["maximum_assigned_Li_displacement_from_perfect_A"])
