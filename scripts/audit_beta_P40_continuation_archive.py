"""Replay all closed P40 continuation stages and bind them to the pre-timeout archive."""

import io
import json
import sys
from pathlib import Path
from zipfile import ZipFile

from ase.io import read
from pymatgen.io.ase import AseAtomsAdaptor
from pymatgen.io.vasp import Incar, Poscar

from audit_Li2O_80atom_endpoints_20261120 import ROOT, replay, sha
from audit_vacancy_endpoints import identify_vacancy


def signature_for(cfg):
    return [dict(atomspertype=count, element=symbol, valence=p["ZVAL"], pseudopotential=p["TITEL"])
            for (symbol, count), p in zip(cfg["species_counts"], cfg["PAW_metadata"], strict=True)]


def predecessor(job, branch):
    folder = ROOT / "results/beta_P40_timeout_raw_20261124"
    receipt = json.loads((folder / f"job{job}.json").read_bytes())
    path = folder / f"job{job}.zip"
    assert sha(path.read_bytes()) == receipt["sha256"] and path.stat().st_size == receipt["bytes"]
    case = "beta_Li3N_negative_direction_escape_GPU_v1_P40"
    pkg = f"deployment/{case}/"
    work = f"campaigns/{case}/{branch}/job_{job}/"
    with ZipFile(path) as archive:
        manifest = archive.read(pkg + "manifest.json")
        cfg = json.loads(manifest)
        for name, digest in cfg["files"].items():
            assert sha(archive.read(pkg + name)) == digest
        assert archive.read(work + "executed_driver.py") == archive.read(pkg + "run_endpoint.py")
        state = json.loads(archive.read(work + "status.json"))
        assert state["package_manifest_sha256"] == sha(manifest) and state["current_call"] == "relax_chunk_07"
        rows = json.loads(archive.read(work + "partial_result.json"))
        assert len(rows) == 6
        seed = archive.read(pkg + branch + "/POSCAR")
        geometry = read(io.StringIO(seed.decode()), format="vasp")
        settings = Incar.from_str(archive.read(pkg + branch + "/INCAR").decode())
        checks = []
        for i, point in enumerate(rows, 1):
            label = f"relax_chunk_{i:02d}"
            assert label == point["label"]
            backend = json.loads(archive.read(work + label + "/GPU_backend.json"))
            assert "GPU_KERNEL_EXECUTED" in backend["openacc_probe"]
            row, geometry, _ = replay(archive, work, label, geometry, dict(cfg, charge_e=-1),
                                      signature_for(cfg), settings, job, point)
            checks.append(row)
    return dict(job=job, branch=branch, archive_sha256=receipt["sha256"], closed=checks,
                local_minimum_admitted=False)


def audit(folder, item):
    path = folder / item["archive"]
    assert path.stat().st_size == item["bytes"] and sha(path.read_bytes()) == item["sha256"]
    previous = 499 if item["job"] == 505 else 498
    prior_folder = ROOT / "results/beta_P40_timeout_raw_20261124"
    prior = prior_folder / f"job{previous}.zip"
    old_receipt = json.loads((prior_folder / f"job{previous}.json").read_bytes())
    assert sha(prior.read_bytes()) == old_receipt["sha256"]
    with ZipFile(prior) as old:
        key, = [n for n in old.namelist() if n.endswith("/relax_chunk_06/CONTCAR")]
        old_geometry = old.read(key)
    with ZipFile(path) as archive:
        manifest = archive.read("manifest.json")
        cfg = json.loads(manifest)
        branch = item["branch"]
        entry, = [m for m in cfg["materials"] if m["case"] == branch]
        assert entry["restart"]["source_job"] == previous
        proof = archive.read("Slurm.txt").decode()
        assert f"JobId={item['job']} " in proof and "JobState=RUNNING" in proof and "ArrayJobId=504 " in proof
        assert sha(archive.read("executed_driver.py")) == cfg["files"]["run_endpoint.py"]
        for name, digest in cfg["files"].items():
            assert sha(archive.read("inputs/" + name)) == digest
        start = archive.read(f"inputs/{branch}/restart_POSCAR")
        assert sha(start) == sha(old_geometry) == entry["restart"]["geometry_sha256"]
        state = json.loads(archive.read("status.json"))
        assert state["package_manifest_sha256"] == sha(manifest)
        geometry = read(io.StringIO(start.decode()), format="vasp")
        template = Incar.from_str(archive.read(f"inputs/{branch}/INCAR").decode())
        signature = signature_for(cfg)
        stages = json.loads(archive.read("partial_result.json"))
        assert [x["label"] for x in stages] == item["chunks"]
        results = []
        for index, point in enumerate(stages, 7):
            label = point["label"]
            assert label == f"relax_chunk_{index:02d}"
            backend = json.loads(archive.read(label + "/GPU_backend.json"))
            assert "GPU_KERNEL_EXECUTED" in backend["openacc_probe"]
            result, geometry, _ = replay(archive, "", label, geometry, dict(cfg, charge_e=-1), signature,
                                         template, item["job"], point)
            results.append(result)
        reference = ROOT / "deployment/polymorph_vacancy_endpoints_v1/beta_Li3N_ideal_class0/perfect_reference_POSCAR"
        vacancy = identify_vacancy(Poscar.from_file(reference).structure, AseAtomsAdaptor.get_structure(geometry))
    return dict(**item, prior_archive_sha256=old_receipt["sha256"], raw_checks=results,
                last_vacancy_assignment=vacancy, local_minimum_admitted=False)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    folder = Path(sys.argv[1])
    if "--predecessors" in sys.argv:
        output = [predecessor(498, "positive_escape"), predecessor(499, "negative_escape")]
        (folder / "beta_P40_predecessor_raw_replay_20261126.json").write_text(
            json.dumps(output, indent=2, allow_nan=False) + "\n", encoding="utf-8")
        print([(row["job"], len(row["closed"]), row["closed"][-1]["force_eV_A"]) for row in output])
        sys.exit(0)
    inventory = json.loads((folder / "beta_P40_continue_inventory.json").read_bytes())
    output = [audit(folder, item) for item in inventory]
    (folder / "beta_P40_continue_raw_audit_20261126.json").write_text(
        json.dumps(output, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print([(row["job"], len(row["raw_checks"]), row["raw_checks"][-1]["force_eV_A"]) for row in output])
