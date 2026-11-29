"""Recover only interrupted SEI cases after checking their published closed stages."""
import hashlib
import json
import shutil
import subprocess
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np
from ase.io import read
from neb_raw_identity_contract import require_normal_gpu_termination

ROOT = Path(__file__).resolve().parents[1]
REMOTE = "<HPC_ROOT>/sei_inverse_design"
APPROVED = "78785c96373030b66fb35fb4262e8080adfe7f30b5d5e39aeb655d8f8ed12698"
DEST = ROOT / "results/node_fail_recovery_20261118"
QUEUE = "deployment/sei_continuous_GPU_20261116/tasks.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def remote(command):
    return subprocess.check_output(["ssh", "battery-server", command], text=True)


def save(path, data):
    path.write_text(json.dumps(data, indent=2), encoding="utf-8")


def fetch(path, target):
    subprocess.run(["scp", "battery-server:" + REMOTE + "/" + path, str(target)], check=True)


def package_copy(old, new):
    source = ROOT / "deployment" / old
    target = ROOT / "deployment" / new
    shutil.copytree(source, target, ignore=shutil.ignore_patterns("__pycache__"))
    return target, json.loads((source / "manifest.json").read_bytes())


def freeze(package, cfg):
    cfg["files"] = {
        p.relative_to(package).as_posix(): sha(p) for p in package.rglob("*")
        if p.is_file() and p.name != "manifest.json"
    }
    save(package / "manifest.json", cfg)


def prove_checkpoint(work, job, original, expected_electrons, fixed_cell, gamma=False):
    out = DEST / str(job) / Path(work).parent.name
    out.mkdir(parents=True, exist_ok=True)
    paths = remote(f"ls -1 {REMOTE}/{work}").splitlines()
    if "partial_result.json" not in paths:
        return original, {"source_job": job, "source_work": work, "closed_stages": 0}
    fetch(work + "/partial_result.json", out / "partial_result.json")
    partial = json.loads((out / "partial_result.json").read_bytes())
    pairs = list(partial.items()) if gamma else [(row["label"], row) for row in partial["points"]]
    relax = [(label, row) for label, row in pairs if label.startswith("relax_chunk_")]
    if not relax:
        return original, {"source_job": job, "source_work": work, "closed_relaxation_stages": 0}
    label, row = relax[-1]
    assert label.endswith(str(len(relax)).zfill(2))
    leaf = work + "/" + label + "/"
    for name in ("CONTCAR", "vasprun.xml", "OUTCAR", "vasp.stdout", "GPU_backend.json", "completed.json"):
        fetch(leaf + name, out / name)
    backend = json.loads((out / "GPU_backend.json").read_bytes())
    assert str(backend["Slurm_job_id"]) == str(job) and backend["binary_sha256"] == APPROVED
    assert backend["CPU_fallback_allowed"] is False
    assert sha(out / "vasprun.xml") == row["XML_sha256"]
    if "CONTCAR_sha256" in row:
        assert sha(out / "CONTCAR") == row["CONTCAR_sha256"]
    require_normal_gpu_termination((out / "OUTCAR").read_bytes(), (out / "vasp.stdout").read_bytes())
    tree = ET.parse(out / "vasprun.xml")
    nelm = int(tree.findtext(".//parameters//i[@name='NELM']"))
    electrons = float(tree.findtext(".//parameters//i[@name='NELECT']"))
    steps = tree.findall("calculation")
    assert steps and all(0 < len(step.findall("scstep")) < nelm for step in steps)
    assert electrons == expected_electrons
    seed = read(out / "CONTCAR", format="vasp")
    initial = read(original, format="vasp")
    assert seed.get_chemical_symbols() == initial.get_chemical_symbols()
    assert np.isfinite(seed.positions).all() and seed.get_volume() > 0
    if fixed_cell:
        assert np.allclose(seed.cell.array, initial.cell.array, atol=1e-7, rtol=0)
    return out / "CONTCAR", {
        "source_job": job, "source_work": work, "closed_relaxation_stages": len(relax),
        "restart_stage": label, "XML_sha256": sha(out / "vasprun.xml"),
        "seed_sha256": sha(out / "CONTCAR"), "geometry_only_restart": True,
    }


def submit_gamma(job_state, report):
    name = "gamma_Li3PO4_endpoint_node_fail_recovery_20261118"
    package, cfg = package_copy("gamma_Li3PO4_initial_endpoint_relax_GPU_v1", name)
    work = "campaigns/gamma_Li3PO4_initial_endpoint_relax_GPU_v1/job_196943"
    seed, proof = prove_checkpoint(work, 196943, package / "initial_static/POSCAR", 606, True, gamma=True)
    assert proof["closed_relaxation_stages"] == 3
    shutil.copy2(seed, package / "restart_POSCAR")
    cfg.update(case=name, previous_node_failure=proof)
    driver = package / "run_endpoint.py"
    code = driver.read_text().replace("position=package/'initial_static/POSCAR'", "position=package/'restart_POSCAR'")
    compile(code, str(driver), "exec")
    driver.write_text(code, encoding="utf-8", newline="\n")
    batch = (ROOT / "deployment/gamma_environment_recovery_20261117/run.sbatch").read_text().replace(
        "gamma_Li3PO4_initial_endpoint_relax_GPU_v1", name
    ).replace("sei_gamma_env_repair", "sei_gamma_checkpoint").replace("gamma_environment_recovery_", "gamma_checkpoint_")
    (package / "run.sbatch").write_text(batch, encoding="utf-8", newline="\n")
    freeze(package, cfg)
    subprocess.run(["scp", "-r", str(package), "battery-server:" + REMOTE + "/deployment/"], check=True)
    script = REMOTE + "/deployment/" + name + "/run.sbatch"
    remote("bash -n " + script)
    job = int(remote("sbatch --parsable " + script).strip().split(";")[0])
    report["gamma"] = {"job": job, "checkpoint": proof, "manifest_sha256": sha(package / "manifest.json")}
    save(DEST / "receipt.json", report)
    archive = (ROOT / "scripts/archive_gamma_endpoint_relax_v1.py").read_text()
    archive = archive.replace("JOB=int(sys.argv[1])", "JOB=int(sys.argv[1]);CASE=sys.argv[2]")
    start = archive.index(" report=subprocess.check_output")
    end = archive.index(" work=ROOT", start)
    archive = archive[:start] + ''' report=subprocess.check_output(['sacct','-X','-n','-P','-j',str(JOB),'-o','JobIDRaw,State,ExitCode'],universal_newlines=True)
 valid={'COMPLETED','FAILED','CANCELLED','TIMEOUT','NODE_FAIL','OUT_OF_MEMORY','PREEMPTED'}
 if not any(fields[0]==str(JOB) and fields[1].split()[0] in valid for fields in (line.split('|') for line in report.splitlines()) if len(fields)>=3):raise ValueError('Source not terminal')
 out=ROOT/'bundles'/CASE;out.mkdir(parents=True,exist_ok=True);target=out/('archive'+os.environ['SLURM_JOB_ID']+'.zip')
''' + archive[end:]
    archiver = DEST / "archive_gamma_with_accounting.py"
    archiver.write_text(archive, encoding="utf-8", newline="\n")
    compile(archive, str(archiver), "exec")
    subprocess.run(["scp", str(archiver), "battery-server:" + REMOTE + "/scripts/"], check=True)
    for source_job, case in ((196943, "gamma_Li3PO4_initial_endpoint_relax_GPU_v1"), (job, name)):
        cmd = f"/usr/bin/python3 {REMOTE}/scripts/{archiver.name} {source_job} {case}"
        archived = remote(f'sbatch --parsable -p gpu --gres=gpu:1 -n1 --dependency=afterany:{source_job} -J sei_gamma_archive --output={REMOTE}/logs/sei_gamma_archive_%j.log --wrap="{cmd}"')
        report.setdefault("gamma_archives", {})[str(source_job)] = int(archived.strip().split(";")[0])
        save(DEST / "receipt.json", report)


def main():
    DEST.mkdir(exist_ok=True)
    if (DEST / "receipt.json").exists():
        raise FileExistsError("Inspect previous submission before retry")
    report = {"scientific_results_admitted": False}
    accounting = remote("sacct -X -n -P -j 196895,196896,196901,196902,196945,196943 -o JobIDRaw,State,ExitCode")
    states = {int(line.split("|")[0]): line.split("|")[1] for line in accounting.splitlines()}
    assert len(states) == 6 and set(states.values()) == {"NODE_FAIL"}
    report["scheduler_accounting"] = accounting
    submit_gamma(states, report)
    before = remote(f"cat {REMOTE}/{QUEUE}")
    cfg = json.loads(before)
    additions = []
    groups = [
        ("sei_cause_repair_wave4_20261116", [(2, 196901), (3, 196902)], False),
        ("sei_missing_parent_and_Cu_relax_20261117", [(0, 196945), (1, 196896), (2, 196895)], False),
    ]
    for old, indices, fixed in groups:
        package, metadata = package_copy(old, old + "_node_fail_20261118")
        driver_name = "run_crystal_cohort_level1_GPU_v1.py"
        driver = package / driver_name
        code = driver.read_text().replace(f"/{old}'", f"/{package.name}'")
        assert f"/{package.name}'" in code
        code = code.replace("        position=source", "        position=package/entry['restart_POSCAR'] if entry.get('restart_POSCAR') else source")
        compile(code, str(driver), "exec")
        driver.write_text(code, encoding="utf-8", newline="\n")
        selected = []
        for index, job in indices:
            original_id = old + "_" + str(index)
            claim = json.loads(remote(f"cat {REMOTE}/campaigns/sei_continuous_GPU_20261116/{original_id}/status.json"))
            assert int(claim["worker_job"]) == job and not claim.get("raw_archive")
            entry = metadata["materials"][index]
            work = f"campaigns/{old}/{entry['case']}/job_{job}"
            seed, proof = prove_checkpoint(work, job, package / entry["POSCAR"], entry["NELECT"], fixed)
            entry["node_fail_source"] = proof
            if proof.get("geometry_only_restart"):
                entry["restart_POSCAR"] = entry["case"] + "/node_fail_restart_POSCAR"
                shutil.copy2(seed, package / entry["restart_POSCAR"])
            selected.append(entry)
        metadata["materials"] = selected
        freeze(package, metadata)
        subprocess.run(["scp", "-r", str(package), "battery-server:" + REMOTE + "/deployment/"], check=True)
        assert remote(f"sha256sum {REMOTE}/deployment/{package.name}/manifest.json").split()[0] == sha(package / "manifest.json")
        for index, entry in enumerate(selected):
            additions.append(dict(id=package.name+"_"+str(index), package=package.name, index=index,
                driver=driver_name, material=entry["case"], manifest_sha256=sha(package / "manifest.json"),
                property="node_fail_parent_checkpoint_recovery", source=entry["node_fail_source"], scientific_admission=False))
    assert remote(f"cat {REMOTE}/{QUEUE}") == before
    # All surviving original array members are running. None is left to restore the old snapshot.
    live = remote("squeue -j 196927 -h -o '%i|%T'")
    assert len(live.splitlines()) == 5 and all(line.endswith("|RUNNING") for line in live.splitlines())
    cfg["tasks"] = additions + cfg["tasks"]
    path = DEST / "active_tasks.json"
    save(path, cfg)
    staged = REMOTE + "/" + QUEUE + ".recovery_20261118"
    subprocess.run(["scp", str(path), "battery-server:" + staged], check=True)
    remote(f"mv {staged} {REMOTE}/{QUEUE}")
    assert remote(f"sha256sum {REMOTE}/{QUEUE}").split()[0] == sha(path)
    canonical = ROOT / QUEUE
    local = json.loads(canonical.read_bytes())
    existing = {entry["id"] for entry in local["tasks"]}
    remaining = [entry for entry in cfg["tasks"] if entry["id"] not in existing]
    save(canonical, dict(local, tasks=remaining + local["tasks"]))
    report.update(single_GPU_tasks=additions, active_queue_tasks=len(cfg["tasks"]), active_queue_sha256=sha(path))
    save(DEST / "receipt.json", report)
    print(json.dumps(report))


if __name__ == "__main__":
    main()
