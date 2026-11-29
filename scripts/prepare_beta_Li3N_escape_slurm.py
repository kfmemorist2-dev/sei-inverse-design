"""Build two fixed-cell relaxations from the audited negative beta-Li3N direction."""

import hashlib
import io
import json
from pathlib import Path
from zipfile import ZipFile

import numpy as np
from ase.geometry import find_mic
from ase.io import read, write
from pymatgen.io.vasp import Incar

from neb_raw_identity_contract import paw_signature


ROOT = Path(__file__).resolve().parents[1]
CASE = "beta_Li3N_negative_direction_escape_GPU_v1"
OUT = ROOT / "deployment" / CASE


def sha(data):
    return hashlib.sha256(data).hexdigest()


def checked(data, digest):
    if sha(data) != digest:
        raise ValueError("Source audit digest differs")
    return data


def main():
    probe = ROOT / "deployment/beta_Li3N_initial_direction_probe_GPU_v1"
    receipt = json.loads((ROOT / "results/beta_initial_direction_probe_GPU_v1_submission.json").read_bytes())
    manifest = json.loads(checked((probe / "manifest.json").read_bytes(), receipt["package_manifest_sha256"]))
    folder = ROOT / "results/beta_direction_probe_raw_20261117"
    report = (folder / "raw_directional_audit.json").read_bytes()
    audited = json.loads(report)
    if (len(audited["raw_calls"]) != 5 or len(audited["derivatives"]) != 2 or any(
        max(r["energy_curvature_eV_A2"], r["force_curvature_eV_A2"]) >= 0 for r in audited["derivatives"]
    )):
        raise ValueError("Expected two negative curvature measurements")
    center, = (r for r in audited["raw_calls"] if r["amplitude_A"] == 0)
    outer = checked((folder / f"job{center['source_job']}.zip").read_bytes(), center["archive_sha256"])
    with ZipFile(io.BytesIO(outer)) as raw:
        prefix, = (name.removesuffix("vasprun.xml") for name in raw.namelist() if name.endswith("/static/vasprun.xml"))
        xml = checked(raw.read(prefix + "vasprun.xml"), center["XML_sha256"])
        actual = read(io.BytesIO(xml), format="vasp-xml")
    if len(actual) != 31 or actual.get_chemical_symbols() != ["Li"] * 23 + ["N"] * 8:
        raise ValueError("Audited charged beta geometry differs")
    initial = checked((probe / "point_00/POSCAR").read_bytes(), manifest["files"]["point_00/POSCAR"])
    base = read(io.StringIO(initial.decode()), format="vasp")
    direction = np.array(json.loads(checked((probe / "direction.json").read_bytes(), manifest["files"]["direction.json"])))
    if direction.shape != actual.positions.shape or not np.isclose(np.linalg.norm(direction), 1, atol=1e-12, rtol=0):
        raise ValueError("Invalid normalized displacement")
    for index, h in ((3, -.002), (4, .002)):
        name = f"point_{index:02d}/POSCAR"
        old = read(io.StringIO(checked((probe / name).read_bytes(), manifest["files"][name]).decode()), format="vasp")
        delta, _ = find_mic(old.positions - base.positions, base.cell, pbc=True)
        if not np.allclose(delta, h * direction, atol=1e-7, rtol=0):
            raise ValueError("Archived geometry does not support the signed direction")
    worker = ROOT / "deployment/SG31_phosphate_strict_endpoints_GPU_v1_py39"
    frozen = json.loads((worker / "manifest.json").read_bytes())
    names = ("run_endpoint.py", "archive_endpoint.py", "crystal_level1_contract.py", "neb_raw_identity_contract.py",
             "normalize_VASP_text_inputs.py", "run_bulk_pilot.py")
    files = {name: checked((worker / name).read_bytes(), frozen["files"][name]) for name in names}
    driver = files["run_endpoint.py"].decode()
    if driver.count('EDIFF=config["EDIFF_eV"],') != 1:
        raise ValueError("Unexpected electronic precision hook")
    driver = driver.replace('EDIFF=config["EDIFF_eV"],', '').replace(
        "from run_bulk_pilot import run",
        "from run_bulk_pilot import run\nfrom vasp_runtime_precision_contract import require_actual_ediff",
    ).replace(
        '        mesh = list(map(int, tree.find',
        '        require_actual_ediff((target / "OUTCAR").read_bytes(), config["EDIFF_eV"],\n'
        '                             tree.findtext("parameters//i[@name=\'EDIFF\']"))\n'
        '        mesh = list(map(int, tree.find',
    )
    compile(driver, "run_endpoint.py", "exec")
    files["run_endpoint.py"] = driver.encode()
    files["vasp_runtime_precision_contract.py"] = (ROOT / "scripts/vasp_runtime_precision_contract.py").read_bytes()
    inc_name, k_name = "point_00/INCAR", "point_00/KPOINTS"
    incar = Incar.from_str(checked((probe / inc_name).read_bytes(), manifest["files"][inc_name]).decode())
    kpoints = checked((probe / k_name).read_bytes(), manifest["files"][k_name])
    files.update({"center_POSCAR": initial, "direction.json": (probe / "direction.json").read_bytes()})
    materials = []
    for index, (name, amplitude) in enumerate((("negative_escape", -.03), ("positive_escape", .03))):
        atoms = actual.copy()
        atoms.positions = actual.positions + amplitude * direction
        data = io.StringIO()
        write(data, atoms, format="vasp", direct=True, sort=False)
        files[name + "/POSCAR"] = data.getvalue().encode()
        files[name + "/INCAR"] = (str(incar) + "\n").encode()
        files[name + "/KPOINTS"] = kpoints
        materials.append(dict(index=index, case=name, material_id=f"beta_Li3N:{name}", amplitude_A=amplitude))
    pa = ROOT / "deployment/alpha_Li3N_softmode_GPU_v1/manifest.json"
    metadata = json.loads(pa.read_bytes())["expected_PAW_metadata"]
    signature = paw_signature(xml)
    paw = [dict(source, TITEL=item["pseudopotential"], ZVAL=item["valence"]) for source, item in zip(metadata, signature, strict=True)]
    if any(item["TITEL"] != item["titel"] for item in paw):
        raise ValueError("PAW order differs from the audited force calls")
    batch = (worker / "SG31_phosphate_strict_endpoints_GPU_v1.sbatch").read_text()
    batch = (batch.replace(worker.name, CASE).replace("SG31_endpoints", "beta_escape").replace("0-4%1", "0-1%1")
             .replace("#SBATCH --mem=110G", "#SBATCH --mem=56G\n#SBATCH --time=24:00:00"))
    files["run.sbatch"] = batch.encode()
    cfg = dict(case=CASE, materials=materials, ENCUT_eV=1050, EDIFF_eV=1e-9, NELECT=110, kmesh=[7, 7, 7],
               species_counts=[["Li", 23], ["N", 8]], steps_per_chunk=8, maximum_chunks=50, force_limit_eV_A=.0005,
               required_GPU_binary_sha256=manifest["binary_sha256"], PAW_archive=frozen["PAW_archive"],
               PAW_metadata=paw, expected_PAW_sha256=manifest["PAW_sha256"], center_XML_sha256=center["XML_sha256"],
               direction_audit_sha256=sha(report), vacancy_site_after_relaxation_unassigned=True,
               scope="Escape relaxations from opposite signed seeds. Endpoint stability and a NEB pair remain unverified.",
               files={name: sha(data) for name, data in files.items()})
    files["manifest.json"] = (json.dumps(cfg, indent=2, allow_nan=False) + "\n").encode()
    OUT.mkdir()
    for name, payload in files.items():
        path = OUT / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(payload)
    print(sha(files["manifest.json"]))


if __name__ == "__main__":
    main()
