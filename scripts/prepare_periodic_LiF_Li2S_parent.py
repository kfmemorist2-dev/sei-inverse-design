"""Materialize the main-server Slurm continuation of the 50-atom periodic pilot."""

import hashlib
import json
from pathlib import Path
from zipfile import ZipFile

from neb_raw_identity_contract import paw_signature


ROOT = Path(__file__).resolve().parents[1]
CASE = "periodic_LiF050_Li2S_parent_Slurm_v1"
OUT = ROOT / "deployment" / CASE


def sha(data):
    return hashlib.sha256(data).hexdigest()


def main():
    old = ROOT / "deployment/periodic_DFT_elastic_LiF050_reg0_v1"
    source = ROOT / "results/periodic_dense_k_recovery_raw_audit_v1/analysis.json"
    witness = json.loads(source.read_bytes())
    contract = json.loads((old / "manifest.json").read_bytes())
    raw = ROOT / "results/periodic_DFT_validation_V100_v1/LiF_050pct_registry0_raw.zip"
    if not witness["frozen_geometry_convergence_passed"] or sha(raw.read_bytes()) != contract["source_raw_archive_sha256"]:
        raise ValueError("Frozen baseline audit or raw archive changed")
    with ZipFile(raw) as bundle:
        original = bundle.read("POSCAR").replace(b"\r\n", b"\n")
        xml = bundle.read("vasprun.xml")
        if sha(xml) != contract["source_XML_sha256"] or original != (old / "POSCAR").read_bytes():
            raise ValueError("Starting structure provenance changed")
    runtime = ROOT / "deployment/Li2C2O4_isolated_static_GPU_v1"
    approved = json.loads((runtime / "manifest.json").read_bytes())
    setting = contract["static_settings"][0]
    files = {name: (runtime / name).read_bytes() for name in (
        "neb_raw_identity_contract.py", "normalize_VASP_text_inputs.py", "queue_dedicated_DFT_parity.py", "run_bulk_pilot.py",
    )}
    files.update({name: (ROOT / "scripts" / name).read_bytes()
                  for name in ("run_periodic_LiF_Li2S_parent.py", "periodic_DFT_contract.py")})
    files["POSCAR"] = original
    files["INCAR"] = (old / "INCAR").read_bytes()
    if any(sha(files[name]) != contract["files"][name] for name in ("POSCAR", "INCAR")):
        raise ValueError("Original 50-atom package changed")
    mesh = " ".join(map(str, setting["kmesh"]))
    files["KPOINTS"] = f"Explicit Gamma convergence mesh\n0\nGamma\n{mesh}\n0 0 0\n".encode()
    relaxation = dict(contract["variable_cell_relaxation"], NSW=8)
    cfg = dict(case=CASE, source_geometry_contract=contract, source_frozen_audit_sha256=sha(source.read_bytes()),
               required_GPU_binary_sha256=approved["required_GPU_binary_sha256"], PAW_archive=approved["PAW_archive"],
               PAW_order=["Li_sv", "S", "F"], PAW_signature=paw_signature(xml), PAW_sha256=witness["PAW_sha256"],
               maximum_chunks=25, thresholds=contract["thresholds"], relaxation_settings=relaxation,
               files={name: sha(data) for name, data in files.items()})
    files["manifest.json"] = (json.dumps(cfg, indent=2, allow_nan=False) + "\n").encode()
    digest = sha(files["manifest.json"])
    home = "<HPC_ROOT>/sei_inverse_design"
    files["run.sbatch"] = f"""#!/bin/bash
#SBATCH --job-name=sei_LiF_Li2S_parent
#SBATCH --partition=gpu
#SBATCH --gres=gpu:1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=56G
#SBATCH --time=48:00:00
#SBATCH --no-requeue
#SBATCH --output={home}/logs/periodic_LiF_Li2S_parent_%j.log
set -euo pipefail
export SEI_VASP_GPU_APPROVAL={home}/runtime/VASP_GPU_approved.json
export SEI_PERIODIC_PARENT_MANIFEST_SHA256={digest}
exec /usr/bin/time -v {home}/runtime/chunked_recovery_env_v3/bin/python {home}/deployment/{CASE}/run_periodic_LiF_Li2S_parent.py
""".encode()
    OUT.mkdir()
    for name, data in files.items():
        (OUT / name).write_bytes(data)
    print(digest)


if __name__ == "__main__":
    main()
