"""Freeze a GPU continuation package from six interrupted CuF2 branches."""

import hashlib
import json
import re
import shutil
import subprocess
from pathlib import Path


ROOT = Path.home() / "sei_inverse_design"
OLD = "sei_missing_parent_and_Cu_relax_20261117"
NEW = "CuF2_power_recovery_20261124"
JOBS = (197052, 199921, 200129, 200130, 200186, 200051)
DRIVER = "run_crystal_cohort_level1_GPU_v1.py"


def sha(payload):
    return hashlib.sha256(payload).hexdigest()


def freeze(source, target):
    accounting = subprocess.check_output(
        ["sacct", "-X", "-n", "-P", "-j", ",".join(map(str, JOBS)),
         "-o", "JobIDRaw,State,ExitCode,End,NodeList"], text=True,
    )
    rows = {int(row[0]): row[1:] for line in accounting.splitlines()
            if len(row := line.split("|")) == 5 and row[0].isdigit()}
    if set(rows) != set(JOBS) or any(row[0] != "NODE_FAIL" for row in rows.values()):
        raise ValueError("Expected six terminal NODE_FAIL scheduler records")
    manifest_bytes = (source / "manifest.json").read_bytes()
    old = json.loads(manifest_bytes)
    entries = {x["case"]: x for x in old["materials"]}
    target.mkdir()
    files = {}

    def copy_verified(path, name, expected=None):
        payload = path.read_bytes()
        digest = sha(payload)
        if expected is not None and digest != expected:
            raise ValueError(f"Source hash differs: {path}")
        destination = target / name
        destination.parent.mkdir(parents=True, exist_ok=True)
        destination.write_bytes(payload)
        files[name] = digest

    materials = []
    for worker in JOBS:
        work, = (ROOT / "campaigns" / OLD).glob(f"CuF2_*/job_{worker}")
        original = entries[work.parent.name]
        state = json.loads((work / "status.json").read_bytes())
        if (state["package_manifest_sha256"] != sha(manifest_bytes)
                or state["source"] != original
                or state["Slurm_job"] != str(worker)):
            raise ValueError(f"Checkpoint lineage mismatch: {worker}")
        prefix = f"checkpoint/{worker}"
        summary_path = work / "partial_result.json"
        points = json.loads(summary_path.read_bytes())["points"]
        last = points[-1]
        match = re.fullmatch(r"relax_chunk_(\d+)", last["label"])
        if not match or not last["electronic_converged"]:
            raise ValueError(f"Last closed point is not an electronic-converged relaxation: {worker}")
        number = int(match.group(1))
        if state["stage"] != f"actual_GPU_relax_chunk_{number + 1:03d}":
            raise ValueError(f"No identified interrupted next chunk: {worker}")
        final = work / last["label"]
        copy_verified(final / "CONTCAR", f"{prefix}/start.POSCAR", last["CONTCAR_sha256"])
        copy_verified(final / "vasprun.xml", f"{prefix}/vasprun.xml", last["XML_sha256"])
        for name in ("INCAR", "POSCAR", "KPOINTS", "OUTCAR", "OSZICAR", "GPU_backend.json", "completed.json"):
            copy_verified(final / name, f"{prefix}/{name}")
        backend = json.loads((final / "GPU_backend.json").read_bytes())
        if (int(backend["Slurm_job_id"]) != worker or not backend["CUDA_VISIBLE_DEVICES"]
                or backend["CPU_fallback_allowed"]
                or backend["binary_sha256"] != old["required_GPU_binary_sha256"]):
            raise ValueError(f"Checkpoint GPU identity failed: {worker}")
        copy_verified(summary_path, f"{prefix}/partial_result.json")
        copy_verified(work / "status.json", f"{prefix}/status.json")
        copy_verified(source / original["POSCAR"], original["POSCAR"], old["files"][original["POSCAR"]])
        materials.append(dict(original, recovery=dict(source_job=worker, terminal=rows[worker],
            prefix=prefix, last_closed=last["label"], next_chunk=number+1)))
    for name in old["files"]:
        if "/" not in name and name != DRIVER:
            copy_verified(source / name, name, old["files"][name])
    driver_path = source / DRIVER
    driver = driver_path.read_text()
    if sha(driver_path.read_bytes()) != old["files"][DRIVER]:
        raise ValueError("Source driver differs from frozen manifest")
    (target / "source_manifest.json").write_bytes(manifest_bytes)
    files["source_manifest.json"] = sha(manifest_bytes)
    (target / "source_accounting.txt").write_text(accounting)
    files["source_accounting.txt"] = sha((target / "source_accounting.txt").read_bytes())
    start = driver.index("        mesh=gamma_mesh(structure.cell.array,.20)")
    stop = driver.index("            result,position=point(f'relax_chunk_", start)
    driver = driver[:start] + RESTART + driver[stop:]
    driver = driver.replace(f"'campaigns/{OLD}'", f"'campaigns/{NEW}'", 1)
    # The next chunk keeps the exact old cutoff, reciprocal mesh and spin inputs.
    compile(driver, DRIVER, "exec")
    (target / DRIVER).write_text(driver)
    files[DRIVER] = sha((target / DRIVER).read_bytes())
    config = dict(old, materials=materials, files=files, recovery_source_manifest_sha256=sha(manifest_bytes))
    (target / "manifest.json").write_text(json.dumps(config, indent=2) + "\n")
    print(json.dumps(dict(package=str(target), manifest_sha256=sha((target/"manifest.json").read_bytes()),
                          jobs={r["recovery"]["source_job"]:r["recovery"]["next_chunk"] for r in materials})))


RESTART = """        recovery=entry['recovery']
        seed=package/recovery['prefix']
        prior=json.loads((seed/'partial_result.json').read_bytes())['points']
        last=prior[-1]
        if last['label']!=recovery['last_closed']:
            raise ValueError('Wrong recovery checkpoint')
        cut,mesh=last['ENCUT_eV'],last['kmesh']
        position=seed/'start.POSCAR'
        cutoff_points=[p for p in prior if p['label'].startswith('cut')]
        reciprocal_points=[p for p in prior if p['label'].startswith('kspacing_')]
        cutoff_control=static_difference(*cutoff_points[-2:],entry['atoms'])
        kpoint_control=static_difference(([cutoff_points[-1]]+reciprocal_points)[-2],
                                         reciprocal_points[-1],entry['atoms'])
        if (not cutoff_control['accepted'] or not kpoint_control['accepted']
                or cut != reciprocal_points[-1]['ENCUT_eV'] or mesh != reciprocal_points[-1]['kmesh']):
            raise ValueError('Frozen predecessor precision gate failed replay')
        consecutive=1 if last['max_force_eV_A']<=.005 and float(abs(np.array(last['stress_GPa'])).max())<=.05 else 0
        for index in range(recovery['next_chunk'],161):
"""


if __name__ == "__main__":
    freeze(ROOT / "deployment" / OLD, ROOT / "deployment" / NEW)
