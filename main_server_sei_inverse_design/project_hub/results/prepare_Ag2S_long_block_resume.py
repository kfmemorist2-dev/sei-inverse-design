"""Freeze Ag2S longer continuous relaxations from audited eight-step endpoints."""

import hashlib
import json
from pathlib import Path
from zipfile import ZipFile


ROOT = Path(__file__).resolve().parents[1]
BASE = ROOT / "deployment/Ag2S_restart_comparison_GPU_v1_py39"
NEW = "Ag2S_long_block_resume_GPU_v1"
DEST = ROOT / "deployment" / NEW
EVIDENCE = ROOT / "results/Ag2S_restart_py39_raw_20261124"
DRIVER = "run_Ag2S_restart_comparison.py"


def sha(data):
    return hashlib.sha256(data).hexdigest()


def main():
    manifest = (BASE / "manifest.json").read_bytes()
    cfg = json.loads(manifest)
    source = (EVIDENCE / "Ag2S_restart_py39_raw_audit_20261124.json").read_bytes()
    audit = json.loads(source)
    assert audit["manifest_sha256"] == sha(manifest) and not audit["pending_cases"]
    receipts = {r["material_id"]: r for p in EVIDENCE.glob("job*.json") if
                (r := json.loads(p.read_bytes()))["array_job"] == 200172}
    payload = {name: (BASE / name).read_bytes() for name in cfg["files"]}
    assert all(sha(payload[name]) == digest for name, digest in cfg["files"].items())
    for entry in cfg["materials"]:
        case = entry["case"]
        row = audit["audited_cases"][case]
        point = row["calls"]["continuous_static"]
        receipt = receipts[entry["material_id"]]
        archive = EVIDENCE / f"job{receipt['source_job']}.zip"
        assert sha(archive.read_bytes()) == row["archive_sha256"] == receipt["sha256"]
        with ZipFile(archive) as raw:
            base = f"campaigns/{cfg['case']}/{case}/job_{receipt['source_job']}/continuous_static/"
            seed = raw.read(base + "CONTCAR")
            assert sha(seed) == point["CONTCAR_sha256"]
            assert sha(raw.read(base + "vasprun.xml")) == point["XML_sha256"]
        payload[f"{case}/POSCAR"] = seed
        entry["restart_from"] = dict(scheduler=row["scheduler"], source_archive_sha256=receipt["sha256"],
                                     source_point=point, seed_sha256=sha(seed))
    driver = payload[DRIVER].decode()
    begin = driver.index('        point("baseline_static", seed, 0)')
    end = driver.index("        save(work / \"status.json\", state)", begin)
    driver = driver[:begin] + BLOCK + driver[end:]
    compile(driver, DRIVER, "exec")
    payload[DRIVER] = driver.encode()
    payload["source_raw_audit.json"] = source
    batch = (ROOT / "deployment/Li2O_common_core_size_GPU_v1/run.sbatch").read_text()
    batch = batch.replace("Li2O_common_core_size_GPU_v1", NEW).replace("0-1%1", "0-2%1")
    batch = batch.replace("sei_Li2O_core", "sei_Ag2S_long").replace("Li2O_core_", "Ag2S_long_")
    payload["run.sbatch"] = batch.replace("run_Li2S80_rotated_force_checks.py", DRIVER).encode()
    cfg.update(case=NEW, source_case_manifest_sha256=sha(manifest), source_independent_raw_audit_sha256=sha(source),
               files={name: sha(data) for name, data in payload.items()})
    payload["manifest.json"] = (json.dumps(cfg, indent=2) + "\n").encode()
    DEST.mkdir()
    for name, data in payload.items():
        out = DEST / name
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_bytes(data)
    print(sha(payload["manifest.json"]))


BLOCK = '''        assert sha(seed) == entry["restart_from"]["seed_sha256"]
        position = seed
        consecutive = 0
        for step in (1, 2):
            label = f"continuous_{step:02d}"
            position = point(label, position, 16)
            row = records[label]
            passed = row["max_force_eV_A"] <= .005 and row["max_stress_component_GPa"] <= .05
            consecutive = consecutive + 1 if passed else 0
        point("final_static", position, 0)
        final = records["final_static"]
        force_stress_gate = (consecutive == 2 and final["max_force_eV_A"] <= .005
                             and final["max_stress_component_GPa"] <= .05)
        save(work / "result.json", dict(records=records, restart_from=entry["restart_from"],
             force_stress_gate=force_stress_gate, requires_independent_raw_audit=True, property_admitted=False))
        state.update(stage="closed_long_block_requires_independent_raw_audit")
'''


if __name__ == "__main__":
    main()
