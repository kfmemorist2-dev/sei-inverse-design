"""Audit closed VASP records from the interrupted Li2C2O4 native elastic scan."""

import hashlib
import json
import re
import xml.etree.ElementTree as ET
from pathlib import Path
from zipfile import ZipFile

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
CASE = ROOT / "results/Li2C2O4_GPU_exit137_raw_20261121"
VOIGT = ((0, 0), (1, 1), (2, 2), (1, 2), (0, 2), (0, 1))


def array(record, xpath, shape):
    result = np.array([[float(x) for x in row.text.split()] for row in record.find(xpath)])
    if result.shape != shape or not np.all(np.isfinite(result)):
        raise ValueError(f"Invalid array {xpath}")
    return result


def audit():
    archive = CASE / "public_raw.zip"
    status = json.loads((CASE / "status.json").read_bytes())
    digest = hashlib.sha256(archive.read_bytes()).hexdigest()
    if digest != status["raw_archive"]["sha256"] or archive.stat().st_size != status["raw_archive"]["bytes"]:
        raise ValueError("Raw archive differs from worker receipt")
    with ZipFile(archive) as raw:
        def read(suffix):
            member, = [name for name in raw.namelist() if name.endswith(suffix)]
            return raw.read(member)

        stdout = read("/base015/vasp.stdout").decode()
        if "exited on signal 9" not in stdout or "exit status 137" not in status["scientific_worker_status"]["error"]:
            raise ValueError("Expected interrupted MPI run")
        resources = read("/driver_resources.txt").decode()
        rss_kib = int(re.search(r"Maximum resident set size \(kbytes\):\s+(\d+)", resources)[1])
        count_before_kill, total = map(int, re.findall(r"Total:\s+(\d+)/\s*(\d+)", stdout)[-1])
        incar = read(f"/job_{status['worker_job']}/base015/INCAR").decode()
        ediff = float(re.search(r"(?m)^EDIFF\s*=\s*(\S+)", incar)[1])
        xml = read("/base015/vasprun.xml")
        records = [ET.fromstring(block) for block in re.findall(rb"<calculation>.*?</calculation>", xml, re.S)]
        iterations = read("/base015/OSZICAR").decode()
        closed_scf = re.findall(
            r"(?m)^DAV:\s+\d+\s+\S+\s+(\S+)\s+(\S+)[^\r\n]*\r?\n\s*\d+\s+F=", iterations
        )
    if len(records) != count_before_kill + 1 or len(closed_scf) != len(records):
        raise ValueError("Displacement progress, XML blocks and OSZICAR closures disagree")
    if any(abs(float(value)) >= ediff for pair in closed_scf for value in pair):
        raise ValueError("An archived block fails the EDIFF criterion")

    lattice_path = "structure/crystal/varray[@name='basis']"
    positions_path = "structure/varray[@name='positions']"
    parent_lattice = array(records[0], lattice_path, (3, 3))
    parent_positions = array(records[0], positions_path, (16, 3))
    pair_rows = []
    strain_rows, stress_rows = [], []
    for index in range(1, len(records), 2):
        geometries, stresses, forces = [], [], []
        for record in records[index:index + 2]:
            lattice = array(record, lattice_path, (3, 3))
            deformation = np.linalg.solve(parent_lattice, lattice) - np.eye(3)
            fractional = array(record, positions_path, (16, 3)) - parent_positions
            displacement = (fractional - np.rint(fractional)) @ parent_lattice
            geometries.append((deformation, displacement))
            stresses.append(-0.1 * array(record, "varray[@name='stress']", (3, 3)))
            forces.append(array(record, "varray[@name='forces']", (16, 3)))
        (plus_deformation, plus_displacement), (minus_deformation, minus_displacement) = geometries
        if not np.allclose(plus_deformation, -minus_deformation, atol=1e-7) or not np.allclose(
            plus_displacement, -minus_displacement, atol=1e-7
        ):
            raise ValueError("Pair lacks opposite perturbations")
        row = {"xml_blocks_one_based": [index + 1, index + 2]}
        if np.linalg.norm(plus_deformation) > 1e-6 and np.linalg.norm(plus_displacement) < 1e-7:
            symmetric = (plus_deformation + plus_deformation.T) / 2
            strain = [symmetric[i, j] * (1 if i == j else 2) for i, j in VOIGT]
            stress = [(stresses[0][i, j] - stresses[1][i, j]) / 2 for i, j in VOIGT]
            strain_rows.append(strain)
            stress_rows.append(stress)
            row.update(kind="clamped_fractional_cell_strain", engineering_strain=strain, central_stress_GPa=stress)
        elif np.linalg.norm(plus_deformation) < 1e-7 and np.linalg.norm(plus_displacement) > 1e-6:
            atoms = np.flatnonzero(np.linalg.norm(plus_displacement, axis=1) > 1e-7)
            row.update(kind="internal_cartesian_displacement", atom_indices_one_based=(atoms + 1).tolist(),
                       displacement_A=plus_displacement[atoms].tolist(),
                       central_force_norm_eV_A=float(np.linalg.norm((forces[0] - forces[1]) / 2)))
        else:
            raise ValueError("Unexpected mixed or zero perturbation")
        pair_rows.append(row)
    rank = int(np.linalg.matrix_rank(strain_rows))
    if rank != 6 or len(strain_rows) != 6:
        raise ValueError("Expected six independent closed cell-strain pairs")
    clamped = np.linalg.solve(strain_rows, stress_rows).T
    return {
        "source_case": status["scientific_worker_status"]["source_case"],
        "worker_job_identifier": status["worker_job"],
        "archive_sha256": digest,
        "native_run_outcome": "SIGKILL during next perturbation",
        "confirmed_host_or_cgroup_oom_event": False,
        "maximum_resident_set_GiB": rss_kib / 1024**2,
        "evidence_assessment": "High host-memory pressure is consistent with the observed RSS and SIGKILL. Kernel or cgroup logs are needed to identify the killer.",
        "closed_perturbations": count_before_kill,
        "total_expected_perturbations": total,
        "closed_parent_records": 1,
        "complete_clamped_pairs": len(strain_rows),
        "complete_internal_pairs": len(pair_rows) - len(strain_rows),
        "missing_internal_pairs": total // 2 - len(pair_rows),
        "pairs": pair_rows,
        "clamped_strain_basis_rank": rank,
        "voigt_order": ["xx", "yy", "zz", "yz", "xz", "xy"],
        "clamped_central_cauchy_stress_derivative_diagnostic_GPa": clamped.tolist(),
        "native_relaxed_tensor_admitted": False,
        "recovery_scope": "Qualify isolated GPU strain/relaxation against a completed native control before using an alternate implementation. Preserve PAW, ENCUT, k mesh, and SCF criteria. Do not restart the 36-perturbation run without resource isolation.",
    }


if __name__ == "__main__":
    report = json.dumps(audit(), indent=2, allow_nan=False)
    (CASE / "analysis.json").write_text(report + "\n", encoding="utf-8")
    print(report)
