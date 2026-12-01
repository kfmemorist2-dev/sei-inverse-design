"""Verify the closed, pre-timeout beta-Li3N path and track its vacancy."""

import hashlib
import io
import json
import sys
import xml.etree.ElementTree as ET
from pathlib import Path
from zipfile import ZipFile

import numpy as np
from ase.geometry import find_mic
from ase.io import read
from scipy.optimize import linear_sum_assignment


ROOT = Path.home() / "sei_inverse_design"
CASE = "beta_Li3N_negative_direction_escape_GPU_v1_P40"


def sha(data):
    return hashlib.sha256(data).hexdigest()


def atoms(data):
    return read(io.StringIO(data.decode()), format="vasp")


def track(job, index, case, pristine):
    src = ROOT / "bundles" / CASE / f"job{job}"
    path = src.with_suffix(".zip")
    receipt = json.loads(src.with_suffix(".json").read_bytes())
    assert (path.stat().st_size, sha(path.read_bytes())) == (receipt["bytes"], receipt["sha256"])
    log = ROOT / "logs" / f"beta_escape_P40_498_{index}.log"
    stop = next(line for line in log.read_text(errors="replace").splitlines()
                if f"JOB {job} " in line and "DUE TO TIME LIMIT" in line)
    pkg = ROOT / "deployment" / CASE
    center = read(pkg / "center_POSCAR", format="vasp")
    direction = np.asarray(json.loads((pkg / "direction.json").read_bytes()))
    cfg_bytes = (pkg / "manifest.json").read_bytes()
    cfg = json.loads(cfg_bytes)
    current = (pkg / case / "POSCAR").read_bytes()
    prefix = f"campaigns/{CASE}/{case}/job_{job}/"
    closed = []
    with ZipFile(path) as archive:
        state = json.loads(archive.read(prefix + "status.json"))
        assert state["package_manifest_sha256"] == sha(cfg_bytes) and state["current_call"] == "relax_chunk_07"
        summary = json.loads(archive.read(prefix + "partial_result.json"))
        assert len(summary) == 6
        for step, point in enumerate(summary, 1):
            label = f"relax_chunk_{step:02d}"
            assert point["label"] == label and point["electronic_converged"]
            base = prefix + label + "/"
            get = lambda name: archive.read(base + name)
            assert atoms(get("POSCAR")) == atoms(current)
            xml, current = get("vasprun.xml"), get("CONTCAR")
            assert (sha(xml), sha(current)) == (point["XML_sha256"], point["CONTCAR_sha256"])
            gpu = json.loads(get("GPU_backend.json"))
            assert int(gpu["Slurm_job_id"]) == job and "GPU_KERNEL_EXECUTED" in gpu["openacc_probe"]
            tree = ET.fromstring(xml)
            assert float(tree.findtext("parameters//i[@name='NELECT']")) == cfg["NELECT"]
            assert float(tree.findtext("parameters//i[@name='ENMAX']")) == cfg["ENCUT_eV"]
            assert [int(x) for x in tree.findtext("kpoints/generation/v[@name='divisions']").split()] == cfg["kmesh"]
            record = tree.findall("calculation")[-1]
            f = np.array([list(map(float, v.text.split())) for v in record.findall("varray[@name='forces']/v")])
            force = float(np.linalg.norm(f, axis=1).max())
            assert np.isclose(force, point["max_force_eV_A"], rtol=0, atol=1e-10)
            final = atoms(current)
            assert np.allclose(final.cell, pristine.cell, rtol=0, atol=1e-7)
            vectors = final.positions[:, None, :] - pristine.positions[None, :, :]
            _, lengths = find_mic(vectors.reshape(-1, 3), pristine.cell, pbc=True)
            cost = lengths.reshape(len(final), len(pristine))
            cost[final.numbers[:, None] != pristine.numbers[None, :]] = np.inf
            a, b = linear_sum_assignment(cost**2)
            missing, = set(range(len(pristine))) - set(b)
            assert pristine[missing].symbol == "Li"
            motion, dist = find_mic(final.positions - center.positions, center.cell, pbc=True)
            closed.append(dict(chunk=step, max_force_eV_A=force, assigned_vacancy_zero_based=missing,
                               assignment_max_A=float(cost[a, b].max()), max_shift_A=float(dist.max()),
                               signed_projection_A=float(np.sum(motion * direction)),
                               geometry_sha256=sha(current), XML_sha256=sha(xml)))
    return dict(job=job, branch=case, scheduler_proof=stop, archive_sha256=receipt["sha256"], closed=closed)


def track_resumed(prior, job, pristine):
    """Bind each closed continuation geometry to its verified predecessor."""
    import subprocess

    node = subprocess.check_output(["scontrol", "show", "job", "-o", str(job)], text=True)
    assert " JobState=RUNNING " in node and "ArrayJobId=504" in node
    campaign = CASE + "_timeout_resume"
    case = prior["branch"]
    pkg = ROOT / "deployment" / campaign
    manifest = (pkg / "manifest.json").read_bytes()
    cfg = json.loads(manifest)
    work = ROOT / "campaigns" / campaign / case / f"job_{job}"
    state = json.loads((work / "status.json").read_bytes())
    assert state["package_manifest_sha256"] == sha(manifest)
    rows = json.loads((work / "partial_result.json").read_bytes())
    current = (pkg / case / "restart_POSCAR").read_bytes()
    assert sha(current) == prior["closed"][-1]["geometry_sha256"]
    source = ROOT / "deployment" / CASE
    center = read(source / "center_POSCAR", format="vasp")
    direction = np.asarray(json.loads((source / "direction.json").read_bytes()))
    closed = []
    for index, point in enumerate(rows, 7):
        label = f"relax_chunk_{index:02d}"
        assert point["label"] == label and point["electronic_converged"]
        folder = work / label
        assert atoms((folder / "POSCAR").read_bytes()) == atoms(current)
        current = (folder / "CONTCAR").read_bytes()
        xml = (folder / "vasprun.xml").read_bytes()
        assert sha(current) == point["CONTCAR_sha256"] and sha(xml) == point["XML_sha256"]
        probe = json.loads((folder / "GPU_backend.json").read_bytes())
        assert "GPU_KERNEL_EXECUTED" in probe["openacc_probe"] and int(probe["Slurm_job_id"]) == job
        tree = ET.fromstring(xml)
        assert float(tree.findtext("parameters//i[@name='NELECT']")) == cfg["NELECT"]
        assert float(tree.findtext("parameters//i[@name='ENMAX']")) == cfg["ENCUT_eV"]
        assert [int(x) for x in tree.findtext("kpoints/generation/v[@name='divisions']").split()] == cfg["kmesh"]
        record = tree.findall("calculation")[-1]
        vectors = np.array([list(map(float, v.text.split())) for v in record.findall("varray[@name='forces']/v")])
        force = float(np.linalg.norm(vectors, axis=1).max())
        assert np.isclose(force, point["max_force_eV_A"], rtol=0, atol=1e-10)
        final = atoms(current)
        assert np.allclose(final.cell, pristine.cell, rtol=0, atol=1e-7)
        offset = final.positions[:, None, :] - pristine.positions[None, :, :]
        _, lengths = find_mic(offset.reshape(-1, 3), pristine.cell, pbc=True)
        cost = lengths.reshape(len(final), len(pristine))
        cost[final.numbers[:, None] != pristine.numbers[None, :]] = np.inf
        a, b = linear_sum_assignment(cost**2)
        missing, = set(range(len(pristine))) - set(b)
        assert pristine[missing].symbol == "Li"
        motion, distances = find_mic(final.positions - center.positions, center.cell, pbc=True)
        species = np.asarray(final.get_chemical_symbols())
        movement = {}
        for element in sorted(set(species)):
            indices = np.flatnonzero(species == element)
            most_moved = indices[np.argmax(distances[indices])]
            most_forced = indices[np.argmax(np.linalg.norm(vectors[indices], axis=1))]
            movement[element] = dict(
                max_shift_A=float(distances[most_moved]),
                most_moved_atom_zero_based=int(most_moved),
                max_force_eV_A=float(np.linalg.norm(vectors[most_forced])),
                most_forced_atom_zero_based=int(most_forced),
                signed_projection_A=float(np.sum(motion[indices] * direction[indices])),
            )
        closed.append(dict(chunk=index, max_force_eV_A=force,
                           assigned_vacancy_zero_based=missing, assignment_max_A=float(cost[a, b].max()),
                           signed_projection_A=float(np.sum(motion * direction)),
                           displacement_and_force_by_species=movement,
                           geometry_sha256=sha(current), XML_sha256=sha(xml)))
    return dict(job=job, active_at_snapshot=state["current_call"], resumed_closed=closed,
                manifest_sha256=sha(manifest))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    reference = bytes.fromhex(sys.argv[1])
    if sha(reference) != "a22cc4fa980595bd6c2a250487285063be727925b906f12bc915fec6b177f806":
        raise ValueError("Unexpected pristine geometry")
    pristine = atoms(reference)
    rows = [track(499, 0, "negative_escape", pristine), track(498, 1, "positive_escape", pristine)]
    for row, job in zip(rows, (505, 504)):
        row["continuation"] = track_resumed(row, job, pristine)
    print(json.dumps(rows, allow_nan=False))
