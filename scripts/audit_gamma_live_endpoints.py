"""Independently recover force and vacancy evidence from gamma endpoint checkpoints."""

import io
import json
import sys
import xml.etree.ElementTree as ET
from pathlib import Path
from zipfile import ZipFile

import numpy as np
from ase.io import read

from neb_raw_identity_contract import require_normal_gpu_termination
from verify_gamma_relaxed_endpoint_mapping import match_pristine, sha


def audit(folder, entry):
    path = folder / entry["archive"]
    if sha(path.read_bytes()) != entry["sha256"]:
        raise ValueError("Archive hash mismatch")
    job = entry["job"]
    with ZipFile(path) as z:
        cfg = json.loads(z.read("manifest.json"))
        points = json.loads(z.read("partial_result.json"))
        pristine = read(io.StringIO(z.read("perfect_reference_POSCAR").decode()), format="vasp")
        seed = z.read(entry["seed"])
        _, expected_site = match_pristine(read(io.StringIO(seed.decode()), format="vasp"), pristine, .5)
        if expected_site != cfg.get("expected_vacancy_site_zero_based", expected_site):
            raise ValueError("Wrong vacancy in frozen seed")
        result = []
        for index, (label, point) in enumerate(points.items(), start=1):
            if label != f"relax_chunk_{index:02d}":
                raise ValueError("Gap in the captured trajectory")
            get = lambda name: z.read(f"{label}/{name}")
            xml = get("vasprun.xml")
            if sha(xml) != point["XML_sha256"] or get("POSCAR") != seed:
                raise ValueError(f"Broken raw trajectory link {job}/{label}")
            require_normal_gpu_termination(get("OUTCAR"), get("vasp.stdout"))
            backend = json.loads(get("GPU_backend.json"))
            if (backend["binary_sha256"] != cfg["required_GPU_binary_sha256"]
                    or int(backend["Slurm_job_id"]) != job or backend["CPU_fallback_allowed"]):
                raise ValueError("GPU runtime does not match the frozen allocation")
            ranks = [json.loads(get(f"rank_gpu_binding_{n}.json")) for n in range(2)]
            assert [row["rank"] for row in ranks] == [0, 1]
            assert {row["device"] for row in ranks} == set(backend["CUDA_VISIBLE_DEVICES"].split(","))
            tree = ET.fromstring(xml)
            nelect = float(tree.findtext("parameters//i[@name='NELECT']"))
            encut = float(tree.findtext("parameters//i[@name='ENMAX']"))
            mesh = list(map(int, tree.findtext("kpoints/generation/v[@name='divisions']").split()))
            assert nelect == cfg["metadata"]["NELECT"] == point["actual_NELECT"]
            assert encut == cfg["metadata"]["ENCUT_eV"] and mesh == cfg["metadata"]["kmesh"]
            assert point["actual_charge_e"] == -1
            record = tree.findall("calculation")[-1]
            force = np.array([list(map(float, v.text.split())) for v in record.findall("varray[@name='forces']/v")])
            assert force.shape == (127, 3)
            max_force = float(np.linalg.norm(force, axis=1).max())
            completed = json.loads(get("completed.json"))
            assert completed["electronic_converged"] and abs(max_force - completed["max_force_eV_A"]) < 1e-10
            seed = get("CONTCAR")
            _, site = match_pristine(read(io.StringIO(seed.decode()), format="vasp"), pristine, .5)
            assert site == expected_site
            result.append(dict(chunk=label, max_force_eV_A=max_force, vacancy_site_zero_based=site,
                               xml_sha256=sha(xml), latest_geometry_sha256=sha(seed)))
    return dict(**entry, force_limit_eV_A=cfg["force_limit_eV_A"],
                endpoint_admitted=False, points=result)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run the audit with assertions enabled")
    folder = Path(sys.argv[1])
    inventory = json.loads((folder / "gamma_live_inventory.json").read_bytes())
    payload = json.dumps([audit(folder, entry) for entry in inventory], indent=2, allow_nan=False) + "\n"
    (folder / "gamma_live_endpoint_raw_audit_20261124.json").write_text(payload, encoding="utf-8")
    print(payload)
