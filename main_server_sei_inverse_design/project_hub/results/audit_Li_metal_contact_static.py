"""Verify the frozen Li-metal contacts and replay their Slurm results from raw archives."""

import argparse
import io
import json
import math
import subprocess
import xml.etree.ElementTree as ET
from zipfile import ZipFile

import numpy as np
from ase.io import read
from scipy.constants import electron_volt

from audit_AgF_PBE_on_HSE_parent_shear import slurm_rows
from audit_closed_level1_GPU_case_v1 import same_geometry
from neb_raw_identity_contract import require_normal_gpu_termination, require_same_paw
from prepare_Li_metal_contact_static import CASE, DEST, ROOT, SOURCE, sha
from vasp_runtime_precision_contract import require_actual_ediff


ROLES = ("combined", "substrate", "film")
OUT = ROOT / "results" / CASE


def load_geometry(raw):
    return read(io.StringIO(raw.decode()), format="vasp")


def preflight():
    manifest = (DEST / "manifest.json").read_bytes()
    config = json.loads(manifest)
    receipt = json.loads((ROOT / "results/Li_metal_candidate_static_GPU_submission.json").read_bytes())
    if sha(manifest) != receipt["manifest_sha256"] or config["case"] != CASE:
        raise ValueError("Frozen inputs do not match the submitted Slurm package")
    for name, digest in config["files"].items():
        if sha((DEST / name).read_bytes()) != digest:
            raise ValueError(f"Frozen file changed: {name}")
    source = (SOURCE / "manifest.json").read_bytes()
    if sha(source) != config["source_geometry_manifest_sha256"]:
        raise ValueError("Original slab geometry manifest changed")
    source_cases = {r["tag"]: r for r in json.loads(source)["cases"]}
    reports = []
    for entry in config["materials"]:
        case = entry["case"]
        selection = source_cases[case]["selected"][0]["inputs"]
        models = {}
        ids = {}
        for part in entry["points"]:
            role = part["role"]
            origin = selection[role]
            raw = (DEST / case / role / "POSCAR").read_bytes()
            if sha(raw) != part["input_SHA256"] or sha(raw) != origin["sha256"] or raw != (SOURCE / origin["geometry_path"]).read_bytes():
                raise ValueError(f"Unverified source geometry: {case}/{role}")
            models[role] = load_geometry(raw)
            ids[role] = origin["source_atom_indices"]
        if set(models) != set(ROLES) or len(set(ids["combined"])) != len(models["combined"]):
            raise ValueError("Combined and separated reference geometry inventory differs")
        partition = ids["substrate"] + ids["film"]
        if sorted(partition) != sorted(ids["combined"]):
            raise ValueError("Fragments do not partition the interface")
        atom_indices = {original: i for i, original in enumerate(ids["combined"])}
        for role in ("substrate", "film"):
            same_geometry(models[role], models["combined"][[atom_indices[i] for i in ids[role]]])
        area = float(np.linalg.norm(np.cross(*models["combined"].cell.array[:2])))
        electrons = {p["role"]: p["NELECT"] for p in entry["points"]}
        if abs(area - entry["area_A2"]) > 1e-7 or electrons["combined"] != electrons["substrate"] + electrons["film"]:
            raise ValueError("Area or neutral electron counts do not close")
        reports.append(dict(case=case, area_A2=area, atoms={k: len(v) for k, v in models.items()}, neutral_electrons=electrons))
    return config, receipt, reports


def read_point(bundle, prefix, frozen, point, entry, config, job):
    for name in ("POSCAR", "INCAR", "KPOINTS"):
        raw = (frozen / name).read_bytes()
        if bundle.read(prefix + name) != raw.replace(b"\r\n", b"\n"):
            raise ValueError(f"Executed input differs: {prefix}{name}")
    xml = bundle.read(prefix + "vasprun.xml")
    outcar = bundle.read(prefix + "OUTCAR")
    require_normal_gpu_termination(outcar, bundle.read(prefix + "vasp.stdout"))
    require_same_paw(xml, point["signature"])
    tree = ET.fromstring(xml)
    parameter = lambda name: tree.findtext(f"parameters//i[@name='{name}']").strip()
    expected = dict(NELECT=point["NELECT"], ENMAX=config["ENCUT_eV"], NSW=0, IBRION=-1, IDIPOL=3,
                    ISIF=2, ISPIN=1, ISMEAR=0, SIGMA=.05)
    false = {"F", "FALSE", ".FALSE."}
    if (any(float(parameter(k)) != v for k, v in expected.items()) or parameter("GGA").upper() != "PE"
            or parameter("LDIPOL").upper() not in {"T", "TRUE", ".TRUE."}
            or any(parameter(k).upper() not in false for k in ("LHFCALC", "LSORBIT", "LNONCOLLINEAR", "LDAU"))):
        raise ValueError("Executed scalar PBE slab method differs")
    require_actual_ediff(outcar, config["EDIFF_eV"], parameter("EDIFF"))
    mesh = list(map(int, tree.findtext("kpoints/generation/v[@name='divisions']").split()))
    steps = tree.findall("calculation")
    if mesh != entry["kmesh"] or len(steps) != 1 or not 0 < len(steps[0].findall("scstep")) < int(parameter("NELM")):
        raise ValueError("Static mesh or electronic closure differs")
    actual = read(io.BytesIO(xml), format="vasp-xml")
    same_geometry(actual, load_geometry((frozen / "POSCAR").read_bytes()))
    same_geometry(actual, load_geometry(bundle.read(prefix + "CONTCAR")))
    backend = json.loads(bundle.read(prefix + "GPU_backend.json"))
    if (backend["binary_sha256"] != config["required_GPU_binary_sha256"] or int(backend["Slurm_job_id"]) != job
            or not backend["CUDA_VISIBLE_DEVICES"] or backend["CPU_fallback_allowed"]):
        raise ValueError("Actual GPU execution differs")
    forces = np.array([np.fromstring(v.text, sep=" ") for v in steps[0].findall("varray[@name='forces']/v")])
    e0 = float(steps[0].findtext("energy/i[@name='e_0_energy']"))
    if forces.shape != (len(actual), 3) or not np.isfinite(forces).all() or not math.isfinite(e0):
        raise ValueError("Incomplete forces or energy")
    return dict(energy_eV=e0, XML_sha256=sha(xml), force_max_eV_A=float(np.linalg.norm(forces, axis=1).max()))


def verify_archive(config, parent, index, job, collect):
    entry = config["materials"][index]
    OUT.mkdir(exist_ok=True)
    import_receipt, archive = (OUT / f"job{job}.{suffix}" for suffix in ("json", "zip"))
    for path in (import_receipt, archive):
        if collect and not path.exists():
            subprocess.run(["scp", "-q", "-o", "BatchMode=yes", "-o", "ConnectTimeout=8",
                            f"battery-server:sei_inverse_design/bundles/{CASE}/{path.name}", str(path)], check=True)
    proof = json.loads(import_receipt.read_bytes())
    if (proof["source_job"], proof["array_job"], proof["index"], proof["worker_exit_code"], proof["material_id"]) != (job, parent, index, 0, entry["material_id"]):
        raise ValueError("Unexpected terminal receipt")
    if archive.stat().st_size != proof["bytes"] or sha(archive.read_bytes()) != proof["sha256"]:
        raise ValueError("Raw archive differs from the server receipt")
    with ZipFile(archive) as bundle:
        package = f"deployment/{CASE}/"
        manifest = (DEST / "manifest.json").read_bytes()
        if bundle.read(package + "manifest.json") != manifest or any(sha(bundle.read(package + k)) != v for k, v in config["files"].items()):
            raise ValueError("Archived Slurm package differs")
        case = entry["case"]
        base = f"campaigns/{CASE}/{case}/job_{job}/"
        state = json.loads(bundle.read(base + "status.json"))
        driver = "run_Li_metal_contact_static.py"
        if (state["stage"] != "closed_requires_independent_raw_audit" or state["job"] != job
                or state["manifest_sha256"] != sha(manifest) or sha(bundle.read(base + "executed_driver.py")) != config["files"][driver]):
            raise ValueError("Driver identity or terminal scientific stage differs")
        points = {p["role"]: read_point(bundle, f"{base}{p['role']}/", DEST / case / p["role"], p, entry, config, job)
                  for p in entry["points"]}
        reported = json.loads(bundle.read(base + "result.json"))
        for role, point in points.items():
            old = reported["points"][role]
            if old["XML_sha256"] != point["XML_sha256"] or abs(old["energy_eV"] - point["energy_eV"]) > 1e-8 or abs(old["force_max_eV_A"] - point["force_max_eV_A"]) > 1e-8:
                raise ValueError(f"Reported quantities differ from raw XML: {role}")
        e = points["substrate"]["energy_eV"] + points["film"]["energy_eV"] - points["combined"]["energy_eV"]
        w = e * electron_volt * 1e20 / entry["area_A2"]
        if abs(e - reported["work_of_rigid_separation_eV"]) > 1e-8 or abs(w - reported["work_of_rigid_separation_J_m2"]) > 1e-8:
            raise ValueError("Reported separation work differs")
    return dict(case=entry["case"], source_job=job, archive_sha256=proof["sha256"], points=points,
                area_A2=entry["area_A2"], rigid_fixed_geometry_work_J_m2=w, contact_stability_admitted=False)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--collect", action="store_true")
    parser.add_argument("--preflight", action="store_true")
    args = parser.parse_args()
    config, receipt, geometry = preflight()
    if args.preflight:
        print(json.dumps(geometry, indent=2))
        return
    parent = int(receipt["job"])
    accounting = slurm_rows(parent)
    children = accounting["parsed_children"]
    if set(children) != set(range(len(geometry))) or any(r["state"] != "COMPLETED" or r["exit_code"] != "0:0" for r in children.values()):
        print(json.dumps(dict(closed=False, **accounting)))
        return
    data = [verify_archive(config, parent, i, children[i]["job_id"], args.collect) for i in range(len(geometry))]
    result = dict(job=parent, geometry=geometry, results=data, accounting=accounting, properties_admitted=False,
                  scope="Rigid matched frozen slabs. Vacuum, layer thickness, numerical convergence, dipole-center sensitivity, and relaxation remain unvalidated.")
    (OUT / "analysis.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(json.dumps(data))


if __name__ == "__main__":
    main()
