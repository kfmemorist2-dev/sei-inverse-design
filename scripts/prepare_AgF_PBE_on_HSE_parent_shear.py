"""Freeze the three-point PBE shear comparison with only the parent changed."""

import hashlib
import json
import xml.etree.ElementTree as ET
from pathlib import Path
from zipfile import ZipFile

import numpy as np
from pymatgen.core import Structure
from pymatgen.io.vasp import Poscar

from neb_raw_identity_contract import paw_signature


ROOT = Path(__file__).resolve().parents[1]
REFERENCE = ROOT / "deployment/AgF_PBE_shear_controls_GPU_v1"
CASE = "AgF_PBE_on_HSE_parent_shear_GPU_v1"
TARGET = ROOT / "deployment" / CASE
HSE_AUDIT = ROOT / "results/AgF_HSE_closed_raw_audit_v1/analysis.json"
PBE_AUDIT = ROOT / "results/AgF_PBE_shear_raw_20261115/energy_stress_crosscheck.json"
REMOTE = "<HPC_ROOT>/sei_inverse_design"


def sha(payload):
    return hashlib.sha256(payload).hexdigest()


def build():
    original = json.loads((REFERENCE / "manifest.json").read_bytes())
    audit = json.loads(HSE_AUDIT.read_bytes())
    pbe = json.loads(PBE_AUDIT.read_bytes())
    if not pbe["both_observables_negative_at_all_tested_settings"]:
        raise ValueError("No closed negative PBE reference")
    source = audit["source_archive_receipt"]
    archive = ROOT / source["local_file"]
    if archive.stat().st_size != source["bytes"] or sha(archive.read_bytes()) != source["sha256"]:
        raise ValueError("Raw HSE archive identity differs")
    with ZipFile(archive) as raw:
        base = "campaigns/hybrid_mechanics_v1/AgF/"
        parent = raw.read(base + "relax/CONTCAR")
        xml = raw.read(base + "relax/vasprun.xml")
        if parent != raw.read(base + "elastic/POSCAR") or parent != raw.read(base + "elastic_halfstep/POSCAR"):
            raise ValueError("HSE elastic source does not use the archived relaxed parent")
    relax, = [row for row in audit["closed_stages"] if row["stage"] == "relax"]
    if sha(xml) != relax["XML_sha256"] or not relax["all_SCF_steps_verified"]:
        raise ValueError("HSE parent XML differs from the raw audit")
    if paw_signature(xml) != original["expected_PAW_signature"]:
        raise ValueError("Relocated parent PAW titles and atom order differ")
    hse = Structure.from_str(parent.decode(), fmt="poscar")
    pbe_bytes = (REFERENCE / "parent_CONTCAR").read_bytes()
    if sha(pbe_bytes) != original["parent_CONTCAR_sha256"]:
        raise ValueError("Frozen PBE comparison geometry differs")
    pbe_parent = Structure.from_str(pbe_bytes.decode(), fmt="poscar")
    delta = hse.frac_coords - pbe_parent.frac_coords
    if [site.specie.symbol for site in hse] != ["Ag", "F"] or not np.allclose(
            delta - np.rint(delta), 0, atol=1e-7, rtol=0):
        raise ValueError("The comparison requires the same sites and atom ordering")
    last = ET.fromstring(xml).findall("calculation")[-1]
    basis = last.findall("structure/crystal/varray[@name='basis']/v")
    raw_cell = np.array([list(map(float, row.text.split())) for row in basis])
    if not np.allclose(raw_cell, hse.lattice.matrix, atol=1e-7, rtol=0):
        raise ValueError("Archived CONTCAR differs from the final HSE XML cell")
    files = {"parent_CONTCAR": parent, "parent_vasprun.xml": xml}
    rows = []
    for row in original["materials"]:
        if row["group"] != "cutoff":
            continue
        reference_name = row["case"]
        name = reference_name.replace("cutoff", "HSE_parent")
        f = np.array(row["deformation_gradient"])
        strained = Structure(hse.lattice.matrix @ f.T, hse.species, hse.frac_coords)
        poscar = Poscar(strained).get_str().encode()
        checked = Structure.from_str(poscar.decode(), fmt="poscar")
        if not np.allclose(checked.lattice.matrix, hse.lattice.matrix @ f.T, atol=1e-10, rtol=0):
            raise ValueError("Written POSCAR changes the cell deformation")
        files[f"{name}/POSCAR"] = poscar
        for tag in ("INCAR", "KPOINTS"):
            before = f"{reference_name}/{tag}"
            payload = (REFERENCE / before).read_bytes()
            if sha(payload) != original["files"][before]:
                raise ValueError("Archived PBE matched numerical parameters changed")
            files[f"{name}/{tag}"] = payload
        rows.append(dict(row, case=name, POSCAR=f"{name}/POSCAR", comparison_case=reference_name))
    if {row["amplitude"] for row in rows} != {-.01, 0., .01}:
        raise ValueError("Expected a centered 1% triplet")
    for name in ("run_bulk_pilot.py", "normalize_VASP_text_inputs.py", "crystal_level1_contract.py",
                 "neb_raw_identity_contract.py", "run_AgF_PBE_shear_controls_GPU_v1.py"):
        payload = (REFERENCE / name).read_bytes()
        if sha(payload) != original["files"][name]:
            raise ValueError(f"Frozen helper changed: {name}")
        files[name] = payload
    archiver = (ROOT / "scripts/archive_AgF_PBE_shear_controls_GPU_v1.py").read_text(encoding="utf-8")
    archiver = archiver.replace("AgF_PBE_shear_controls_GPU_v1", CASE)
    compile(archiver, "archive.py", "exec")
    files["archive.py"] = archiver.encode("utf-8")
    config = {
        **{key: original[key] for key in ("expected_PAW_signature", "PAW_metadata", "PAW_archive",
                                          "required_GPU_binary_sha256")},
        "case": CASE, "materials": rows, "source_HSE_archive": source,
        "source_HSE_audit_sha256": sha(HSE_AUDIT.read_bytes()),
        "source_PBE_audit_sha256": sha(PBE_AUDIT.read_bytes()),
        "HSE_parent_volume_A3": hse.volume, "PBE_parent_volume_A3": pbe_parent.volume,
        "relative_parent_volume_difference": hse.volume / pbe_parent.volume - 1,
        "parent_CONTCAR_sha256": sha(parent), "parent_vasprun_sha256": sha(xml),
        "scope": "Experimental PBE frozen shear on an HSE-relaxed parent. The direct comparison uses the "
                 "previous PBE triplet with the same PAWs, cutoff, k grid, smearing and Green strain.",
        "elastic_properties_admitted": False,
        "files": {name: sha(payload) for name, payload in files.items()},
    }
    files["manifest.json"] = (json.dumps(config, indent=2, allow_nan=False) + "\n").encode()
    remote_pkg = f"{REMOTE}/deployment/{CASE}"
    batch = f"""#!/bin/bash
#SBATCH --job-name=sei_AgF_geom
#SBATCH --partition=gpu
#SBATCH --gres=gpu:1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --array=0-2%1
#SBATCH --time=06:00:00
#SBATCH --no-requeue
#SBATCH --output={REMOTE}/logs/AgF_parent_shear_%A_%a.log
set -euo pipefail
export SEI_VASP_GPU_APPROVAL={REMOTE}/runtime/VASP_GPU_approved.json
python={REMOTE}/runtime/chunked_recovery_env_v3/bin/python
printf '%s  %s\n' '{sha(files["manifest.json"])}' '{remote_pkg}/manifest.json' | sha256sum -c -
rc=0
"$python" {remote_pkg}/run_AgF_PBE_shear_controls_GPU_v1.py || rc=$?
"$python" {remote_pkg}/archive.py "$rc"
exit "$rc"
"""
    files["run.sbatch"] = batch.encode()
    if TARGET.exists():
        if any((TARGET / name).read_bytes() != contents for name, contents in files.items()):
            raise ValueError("Existing package differs from reconstructed inputs")
    else:
        for name, contents in files.items():
            path = TARGET / name
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes(contents)
    print(json.dumps({"case": CASE, "points": len(rows), "manifest_sha256": sha(files["manifest.json"]),
                      "parent_volume_difference_fraction": config["relative_parent_volume_difference"]}))


if __name__ == "__main__":
    build()
