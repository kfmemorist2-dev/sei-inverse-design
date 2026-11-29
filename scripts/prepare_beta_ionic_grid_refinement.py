"""Freeze a higher-resolution replay of the two most relevant beta-conductivity treatments."""

import copy
import json
from pathlib import Path

from prepare_beta_ionic_requirement_cpu import CASE, ROOT, sha


TARGET = "beta_ionic_requirement_cpu_grid_v2"


def main():
    package = ROOT / "deployment" / CASE
    raw = (package / "manifest.json").read_bytes()
    source = ROOT / "results" / CASE / "analysis.json"
    baseline = json.loads(source.read_bytes())
    if baseline["frozen_manifest_sha256"] != sha(raw):
        raise ValueError("Baseline does not match the frozen initial solve")
    original = json.loads(raw)
    files = {name: (package / name).read_bytes() for name in original["files"]}
    if any(sha(files[name]) != digest for name, digest in original["files"].items()):
        raise ValueError("Baseline input changed")
    driver = ROOT / "scripts/run_beta_ionic_requirement_cpu.py"
    files[driver.name] = driver.read_bytes()
    files["run.sbatch"] = (files["run.sbatch"].decode().replace(CASE, TARGET)
        .replace("sei_beta_sigma_cpu", "sei_beta_sigma_grid").replace("SEI_beta_sigma_", "SEI_beta_sigma_grid_")
        .replace("0-4%2", "0-4%4").replace("--mem=3G", "--mem=4G")).encode()
    cfg = copy.deepcopy(original)
    cfg.update(inner_grids=[48, 64], outer_values=[1e-6, 2e-6], contact_values=[.1],
               source_initial_grid_audit_sha256=sha(source.read_bytes()),
               files={name: sha(data) for name, data in files.items()})
    files["manifest.json"] = (json.dumps(cfg, indent=2, allow_nan=False) + "\n").encode()
    destination = ROOT / "deployment" / TARGET
    destination.mkdir()
    for name, payload in files.items():
        (destination / name).write_bytes(payload)
    print(sha(files["manifest.json"]))


if __name__ == "__main__":
    main()
