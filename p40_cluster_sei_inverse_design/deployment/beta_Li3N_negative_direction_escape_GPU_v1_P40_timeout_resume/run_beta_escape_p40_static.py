"""Run a single GPU VASP call from the P40 Slurm allocation."""

import hashlib
import json
import os
import shutil
import subprocess
from pathlib import Path

from normalize_VASP_text_inputs import normalize_vasp_text_inputs
from run_bulk_pilot import parse_static


def run(folder, position, paw):
    approved = json.loads(Path(os.environ["SEI_VASP_GPU_APPROVAL"]).read_bytes())
    binary = Path(approved["binary"])
    device = os.environ["CUDA_VISIBLE_DEVICES"]
    allocation = os.environ["SLURM_JOB_ID"]
    if len(device.split(",")) != 1 or not device or not allocation:
        raise ValueError("Expected one Slurm-allocated GPU")
    if (not approved["accepted"] or approved["host_kind"] != "p40"
            or hashlib.sha256(binary.read_bytes()).hexdigest() != approved["binary_sha256"]):
        raise ValueError("Unapproved P40 executable")
    env = os.environ.copy()
    env.update(approved["runtime_environment"], CUDA_VISIBLE_DEVICES=device,
               OPENBLAS_NUM_THREADS="1", NVCOMPILER_ACC_TIME="1")
    runtime = Path(approved["runtime"])
    env["PATH"] = str(runtime / "mpi/bin") + ":" + env["PATH"]
    proof = subprocess.check_output([str(runtime / "bin/openacc_probe")], env=env, text=True)
    if "GPU_KERNEL_EXECUTED" not in proof:
        raise ValueError("Allocated device did not execute the OpenACC probe")
    shutil.copy2(position, folder / "POSCAR")
    shutil.copy2(paw, folder / "POTCAR")
    normalize_vasp_text_inputs(folder)
    (folder / "GPU_backend.json").write_text(json.dumps(dict(
        binary_sha256=approved["binary_sha256"], Slurm_job_id=allocation, CPU_fallback_allowed=False,
        CUDA_VISIBLE_DEVICES=device, openacc_probe=proof,
    ), indent=2))
    with (folder / "vasp.stdout").open("w") as stream:
        subprocess.run([*approved["MPI_launcher"], str(binary)], cwd=folder, env=env,
                       stdout=stream, stderr=subprocess.STDOUT, check=True)
    result = parse_static(folder)
    (folder / "completed.json").write_text(json.dumps(result, indent=2, allow_nan=False))
    return result
