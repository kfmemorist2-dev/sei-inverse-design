"""Freeze native and mapped site-26 static snapshots for one paired GPU check."""

import io
import json
from pathlib import Path
from zipfile import ZipFile

import numpy as np
from ase.io import read, write

from neb_raw_identity_contract import paw_signature
from run_gamma_vacancy_symmetry_static import compare
from verify_gamma_relaxed_endpoint_mapping import MAP, OUT as GEOMETRY, PKG, ROOT, STORE, sha, transform

TARGET = ROOT / "deployment/gamma_vacancy_symmetry_static_GPU_v1"
REMOTE = "<HPC_ROOT>/sei_inverse_design"


def main():
    probe = json.loads((GEOMETRY / "analysis.json").read_bytes())
    audit = json.loads((STORE / "closed_relaxation_audit.json").read_bytes())
    mapping = json.loads(MAP.read_bytes())
    cfg = json.loads((PKG / "manifest.json").read_bytes())
    if sha(MAP.read_bytes()) != probe["source_map_sha256"] or sha((PKG / "manifest.json").read_bytes()) != mapping["recovery_manifest_sha256"]:
        raise ValueError("Symmetry provenance changed")
    archive = STORE / "archive200047.zip"
    if sha(archive.read_bytes()) != audit["archive_sha256"]:
        raise ValueError("The original checkpoint archive differs")
    ref = cfg["previous_node_failure"]
    with ZipFile(archive) as raw:
        xml = raw.read(f"{ref['source_work']}/{ref['restart_stage']}/vasprun.xml")
    row, = [r for r in probe["geometries"] if r["expected_vacancy_site"] == 26]
    if sha(xml) != row["source_checkpoint_XML_sha256"]:
        raise ValueError("The saved canonical snapshot does not carry the force array")
    canonical = read(io.BytesIO(xml), format="vasp-xml")
    mapped = (GEOMETRY / row["file"]).read_bytes()
    if sha(mapped) != row["file_sha256"]:
        raise ValueError("The static test target changed")
    pristine = read(PKG / "perfect_reference_POSCAR", format="vasp")
    ideal = read(ROOT / "deployment/polymorph_vacancy_endpoints_v1/gamma_Li3PO4_class1/final/POSCAR", format="vasp")
    operation = mapping["geometry_certificates_to_representative"]["26"]
    _, indices, rotation, _ = transform(canonical, ideal, pristine, operation)
    if indices != row["source_indices_in_target_order"]:
        raise ValueError("Coordinate-to-force atom binding changed")
    reference = dict(energy_eV=canonical.get_potential_energy(), force_eV_A=canonical.get_forces(),
                     stress_GPa=np.array([[3., .1, .2], [.1, 1., .3], [.2, .3, 2.]]))
    predicted = dict(energy_eV=reference["energy_eV"], force_eV_A=row["modeled_rotated_force_eV_A"],
                     stress_GPa=rotation.T @ reference["stress_GPa"] @ rotation)
    expected_pass = compare(reference, predicted, indices, rotation)
    wrong = dict(predicted, force_eV_A=(np.array(predicted["force_eV_A"]) + .002).tolist())
    if not expected_pass["matched_static_pair_pass"] or compare(reference, wrong, indices, rotation)["matched_static_pair_pass"]:
        raise ValueError("The numerical comparison verifier failed its covariance regression")
    out = io.StringIO()
    write(out, canonical, format="vasp", direct=True, sort=False)
    files = {"canonical/POSCAR": out.getvalue().encode(), "mapped_site26/POSCAR": mapped}
    for name in ("bind_vasp_rank_gpu.py", "run_bulk_pilot.py", "queue_dedicated_DFT_parity.py",
                 "neb_raw_identity_contract.py", "crystal_level1_contract.py", "normalize_VASP_text_inputs.py",
                 "initial_static/INCAR", "initial_static/KPOINTS"):
        raw = (PKG / name).read_bytes()
        if sha(raw) != cfg["files"][name]:
            raise ValueError(f"Original runtime support changed: {name}")
        files[Path(name).name] = raw
    for name in ("run_gamma_vacancy_symmetry_static.py", "vasp_runtime_precision_contract.py"):
        content = (ROOT / "scripts" / name).read_bytes()
        compile(content, name, "exec")
        files[name] = content
    manifest = dict(
        **{key: cfg[key] for key in ("required_GPU_binary_sha256", "private_PAW_source", "expected_PAW_sha256")},
        case=TARGET.name, expected_PAW_signature=paw_signature(xml), operation=operation,
        order_in_target=indices, source_checkpoint_XML_sha256=sha(xml),
        source_geometry_probe_sha256=sha((GEOMETRY / "analysis.json").read_bytes()),
        scope="A pair of independent frozen-geometry statics prior to accepting symmetry reuse on converged endpoints.",
        geometry_and_comparison_regression_passed=True, relaxed_endpoint_admitted=False,
        files={key: sha(value) for key, value in files.items()},
    )
    files["manifest.json"] = (json.dumps(manifest, indent=2, allow_nan=False) + "\n").encode()
    digest = sha(files["manifest.json"])
    files["run.sbatch"] = f"""#!/bin/bash
#SBATCH --job-name=sei_gamma_sym
#SBATCH --partition=gpu
#SBATCH --gres=gpu:2
#SBATCH --nodes=1
#SBATCH --ntasks=2
#SBATCH --cpus-per-task=2
#SBATCH --time=04:00:00
#SBATCH --no-requeue
#SBATCH --output={REMOTE}/logs/gamma_symmetry_static_%j.log
set -euo pipefail
export SEI_VASP_GPU_APPROVAL={REMOTE}/runtime/VASP_GPU_approved.json
export SEI_GAMMA_PARITY_MANIFEST={digest}
exec {REMOTE}/runtime/chunked_recovery_env_v3/bin/python {REMOTE}/deployment/{TARGET.name}/run_gamma_vacancy_symmetry_static.py
""".encode()
    if TARGET.exists():
        if any((TARGET / name).read_bytes() != value for name, value in files.items()):
            raise ValueError("Existing package differs from reconstructed inputs")
    else:
        for name, value in files.items():
            path = TARGET / name
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes(value)
    print(json.dumps(dict(package=TARGET.name, manifest_sha256=digest, dry_comparison=expected_pass)))


if __name__ == "__main__":
    main()
