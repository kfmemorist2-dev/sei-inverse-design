"""Freeze the same candidate masks and resistor-network solver for CPU Slurm."""

import ast
import hashlib
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
CASE = "beta_ionic_requirement_cpu_v1"
RESULTS = ROOT / "results"


def sha(data):
    return hashlib.sha256(data).hexdigest()


def function(path, name):
    source = path.read_text()
    node, = (f for f in ast.parse(source).body if isinstance(f, ast.FunctionDef) and f.name == name)
    return ast.get_source_segment(source, node)


def main():
    out = ROOT / "deployment" / CASE
    joint = RESULTS / "ternary_carbonate_joint_screen_v1.json"
    source = json.loads(joint.read_bytes())
    for name, digest in source["source_hashes"].items():
        if sha((ROOT / name).read_bytes()) != digest:
            raise ValueError("Authoritative joint-screen input changed")
    geometry = RESULTS / "ternary_LiF_beta_Li3N_Li2O_v1"
    designs = {row["id"]: row for row in json.loads((geometry / "comparison.json").read_bytes())["designs"]}
    texture = json.loads((RESULTS / "ternary_LiF_beta_Li3N_carbonate_texture_v1.json").read_bytes())
    ratios = {(r["placement_mask"], r["texture"]): r["local_carbonate_sigma_ratio_zyx"] for r in texture["results"]}
    driver = ROOT / "scripts/run_beta_ionic_requirement_cpu.py"
    solver, iterative = [ROOT / "scripts" / n for n in ("compare_sei_3d.py", "screen_SEI_junction_ASR_limits.py")]
    code = "\n".join(("import numpy as np", "from scipy.sparse import coo_matrix, diags",
                      "from scipy.sparse.linalg import cg, spsolve", "", function(solver, "conductivity"), "",
                      function(iterative, "solve_voltage"), ""))
    files = {driver.name: driver.read_bytes(), "network_solver.py": code.encode()}
    cases = []
    min_carbonate = min(source["carbonate_fast_sigma_S_cm"])
    lif, beta = source["assumed_LiF_beta_sigma_S_cm"]
    for identifier in source["scenario_pareto_ids"]:
        name, frame = identifier.split("/")
        entry = designs[name]
        mask = entry["voxel_file"]
        data = (geometry / mask).read_bytes()
        if sha(data) != entry["voxel_sha256"]:
            raise ValueError("Candidate mask changed")
        files[mask] = data
        cases.append(dict(id=identifier, mask=mask, phase_fractions=entry["phase_fractions"],
                          carbonate_sigma_zyx=[r * min_carbonate for r in ratios.get((name, frame), [1.] * 3)],
                          LiF_ionic_sigma_S_cm=lif, beta_baseline_ionic_sigma_S_cm=beta))
    path = "<HPC_ROOT>/sei_inverse_design"
    files["run.sbatch"] = f"""#!/bin/bash
#SBATCH --job-name=sei_beta_sigma_cpu
#SBATCH --partition=node1,node3
#SBATCH --array=0-4%2
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=3G
#SBATCH --time=00:45:00
#SBATCH --no-requeue
#SBATCH --output={path}/logs/SEI_beta_sigma_%A_%a.log
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
exec {path}/runtime/chunked_recovery_env_v3/bin/python {path}/deployment/{CASE}/{driver.name} \
    {path}/campaigns/{CASE}/array_"$SLURM_ARRAY_JOB_ID"
""".encode()
    config = dict(cases=cases, conditions=source["scenario_conditions"], source_joint_sha256=sha(joint.read_bytes()),
                  source_solver_sha256={path.name: sha(path.read_bytes()) for path in (solver, iterative)},
                  scope="Modeled conductivity requirements on fixed candidate masks, without new DFT.",
                  files={name: sha(data) for name, data in files.items()})
    files["manifest.json"] = (json.dumps(config, indent=2, allow_nan=False) + "\n").encode()
    out.mkdir()
    for name, data in files.items():
        (out / name).write_bytes(data)
    print(sha(files["manifest.json"]))


if __name__ == "__main__":
    main()
