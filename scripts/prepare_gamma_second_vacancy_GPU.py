"""Prepare the inequivalent gamma-phosphate vacancy using the validated dual-GPU workflow."""

import hashlib
import json
from pathlib import Path

import numpy as np
from pymatgen.core import Structure

from audit_vacancy_endpoints import identify_vacancy

ROOT = Path(__file__).resolve().parents[1]
DEPLOY = ROOT / "deployment"
REFERENCE = DEPLOY / "gamma_Li3PO4_endpoint_node_fail_recovery_20261118"
PREPARED = DEPLOY / "polymorph_vacancy_endpoints_v1"
TOPOLOGY = ROOT / "results/gamma_Li3PO4_endpoint_symmetry_reuse_v1.json"
TARGET = DEPLOY / "gamma_Li3PO4_second_vacancy_GPU_v1"
REMOTE = "<HPC_ROOT>/sei_inverse_design"


def sha(payload):
    return hashlib.sha256(payload).hexdigest()


def change(text, before, after):
    if text.count(before) != 1:
        raise ValueError("The certified precursor driver changed")
    return text.replace(before, after)


def main():
    topology = json.loads(TOPOLOGY.read_bytes())
    cfg = json.loads((REFERENCE / "manifest.json").read_bytes())
    prepared = json.loads((PREPARED / "manifest.json").read_bytes())
    if (sha((REFERENCE / "manifest.json").read_bytes()) != topology["recovery_manifest_sha256"]
            or sha((PREPARED / "manifest.json").read_bytes()) != topology["endpoint_preparation_manifest_sha256"]):
        raise ValueError("Vacancy geometry provenance changed")
    canonical = topology["canonical_vacancy_sites_zero_based"]
    if canonical != {"0": 0, "4": 0, "26": 0, "40": 40, "44": 40}:
        raise ValueError("Unexpected set of independently needed vacancy sites")
    row, = [row for row in prepared["cases"] if row["case"] == "gamma_Li3PO4_class2"]
    source_name = "final/POSCAR"
    seed = (PREPARED / row["case"] / source_name).read_bytes()
    if sha(seed) != row["files"][source_name]:
        raise ValueError("Second-site seed differs from the audited source")
    seed_structure = Structure.from_str(seed.decode(), fmt="poscar")
    pristine_raw = (REFERENCE / "perfect_reference_POSCAR").read_bytes()
    pristine = Structure.from_str(pristine_raw.decode(), fmt="poscar")
    proof = identify_vacancy(pristine, seed_structure)
    if (len(seed_structure) != 127 or proof["vacancy_site_in_pristine"] != 40
            or proof["Li_assignment_max_A"] > 1e-6
            or not np.allclose(seed_structure.lattice.matrix, pristine.lattice.matrix, atol=1e-7, rtol=0)):
        raise ValueError("Input does not carry the requested second vacancy")
    names = ("bind_vasp_rank_gpu.py", "crystal_level1_contract.py", "neb_raw_identity_contract.py",
             "normalize_VASP_text_inputs.py", "perfect_reference_POSCAR", "queue_dedicated_DFT_parity.py",
             "run_bulk_pilot.py", "run_endpoint.py", "source_parent_vasprun.xml",
             "initial_static/INCAR", "initial_static/KPOINTS")
    files = {}
    for name in names:
        payload = (REFERENCE / name).read_bytes()
        if sha(payload) != cfg["files"][name]:
            raise ValueError(f"Source runtime or scientific input changed: {name}")
        files[name] = payload
    files["initial_seed_POSCAR"] = seed
    text = files["run_endpoint.py"].decode()
    text = change(text, "Run the gamma phosphate static capacity pilot on a main Slurm GPU.",
             "Run the independent gamma-phosphate vacancy-site 40 relaxation on two Slurm GPUs.")
    text = change(text, "from ase.geometry import find_mic", "from ase.geometry import find_mic\nfrom scipy.optimize import linear_sum_assignment")
    text = change(text, "config['source_job']!='gamma_Li3PO4_charged_capacity_V100_v1_20261109'",
                  "config['expected_vacancy_site_zero_based']!=40")
    text = change(text, "    position=package/'restart_POSCAR'", """    position=package/'initial_seed_POSCAR'
    perfect=read(package/'perfect_reference_POSCAR',format='vasp')
    li_coordinates=perfect.positions[np.array(perfect.get_chemical_symbols())=='Li']
    li_site_indices=np.flatnonzero(np.array(perfect.get_chemical_symbols())=='Li')""")
    text = change(text, "                state['stage']='requires_further_endpoint_relaxation'\n                save(work/'status.json',state)\n                return",
                  "                raise RuntimeError('Vacancy endpoint still exceeds force threshold after 64 chunks')")
    guard = """            coordinates=actual.positions[np.array(actual.get_chemical_symbols())=='Li']
            shifts=(coordinates[:,None,:]-li_coordinates[None,:,:]).reshape((-1,3))
            _,lengths=find_mic(shifts,perfect.cell,pbc=True)
            distances=lengths.reshape((len(coordinates),len(li_coordinates)))
            atom_indices,site_indices=linear_sum_assignment(distances**2)
            vacant,=set(range(len(li_coordinates)))-set(site_indices)
            if li_site_indices[vacant]!=config['expected_vacancy_site_zero_based']:
                raise ValueError('Independent endpoint no longer occupies its defined vacancy basin')
"""
    anchor = "            rows[label] = dict("
    text = change(text, anchor, guard + anchor)
    text = change(text, "actual_NELECT=q['NELECT'],actual_charge_e=q['charge_e'])",
                  """actual_NELECT=q['NELECT'],actual_charge_e=q['charge_e'],
                               assigned_vacancy_zero_based=int(li_site_indices[vacant]),
                               Li_assignment_max_A=float(distances[atom_indices,site_indices].max()))""")
    compile(text, "run_endpoint.py", "exec")
    files["run_endpoint.py"] = text.encode()
    settings = dict(
        **{key: cfg[key] for key in ("private_PAW_source", "expected_PAW_sha256", "required_GPU_binary_sha256",
                                    "records", "metadata", "allocation", "force_limit_eV_A", "steps_per_process")},
        case=TARGET.name, expected_vacancy_site_zero_based=40,
        endpoint_geometry_source=f"{row['case']}/{source_name}",
        endpoint_geometry_sha256=sha(seed), source_vacancy_symmetry_audit_sha256=sha(TOPOLOGY.read_bytes()),
        same_cell_and_quantum_settings_as_first_orbit=True, symmetry_equivalent_DFT_endpoint_admitted=False,
        files={name: sha(payload) for name, payload in files.items()},
    )
    settings["records"] = [dict(endpoint="site40", folder="initial_seed_POSCAR", NELECT=606)]
    files["manifest.json"] = (json.dumps(settings, indent=2, allow_nan=False) + "\n").encode()
    digest = sha(files["manifest.json"])
    files["run.sbatch"] = f"""#!/bin/bash
#SBATCH --job-name=sei_gamma_site40
#SBATCH --partition=gpu
#SBATCH --gres=gpu:2
#SBATCH --nodes=1
#SBATCH --ntasks=2
#SBATCH --cpus-per-task=2
#SBATCH --no-requeue
#SBATCH --output={REMOTE}/logs/gamma_second_vacancy_%j.log
set -euo pipefail
export SEI_VASP_GPU_APPROVAL={REMOTE}/runtime/VASP_GPU_approved.json
pkg={REMOTE}/deployment/{TARGET.name}
printf '%s  %s\n' '{digest}' "$pkg/manifest.json" | sha256sum -c -
exec {REMOTE}/runtime/chunked_recovery_env_v3/bin/python "$pkg/run_endpoint.py"
""".encode()
    if TARGET.exists():
        if any((TARGET / name).read_bytes() != payload for name, payload in files.items()):
            raise ValueError("Prepared package already exists with different bytes")
    else:
        for name, payload in files.items():
            path = TARGET / name
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes(payload)
    print(json.dumps(dict(package=TARGET.name, vacancy_site=40, manifest_sha256=digest)))


if __name__ == "__main__":
    main()
