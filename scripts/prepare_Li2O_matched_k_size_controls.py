"""Prepare common-grid frozen-path checks for the two audited strict-parent Li2O NEBs."""

import hashlib
import io
import json
from pathlib import Path
from zipfile import ZipFile

import numpy as np
from ase.io import read
from pymatgen.io.vasp import Incar, Kpoints


ROOT = Path(__file__).resolve().parents[1]
DEPLOY = ROOT / "deployment"
CASE = "Li2O_matched_k_size_controls_GPU_v1"
DEST = DEPLOY / CASE
SMALL = DEPLOY / "Li2O_strict_parent_frozen_checks_v2"
LARGE = DEPLOY / "Li2O_80atom_strict_CI_NEB_GPU_v1"


def sha(data):
    return hashlib.sha256(data).hexdigest()


def checked(data, expected):
    if sha(data) != expected:
        raise ValueError("Source digest differs")
    return data


def main():
    registry = json.loads((ROOT / "config/job_registry.json").read_bytes())
    small_path = ROOT / registry["Li2O_strict_parent_NEB_raw_audit"]
    small_controls = ROOT / registry["Li2O_strict_parent_frozen_raw_audit"]
    large_path = ROOT / "results/Li2O_80atom_endpoint_audit_20261120/NEB_independent_audit.json"
    small = json.loads(small_path.read_bytes())
    controls = json.loads(small_controls.read_bytes())
    large = json.loads(large_path.read_bytes())["terminal"]
    small_config = json.loads(checked((SMALL / "manifest.json").read_bytes(), controls["source_package_manifest_sha256"]))
    large_config = json.loads((LARGE / "manifest.json").read_bytes())
    pair = json.loads(checked((LARGE / "audit.json").read_bytes(), large_config["files"]["audit.json"]))
    if (not small["full_pilot_force_gate_accepted"] or not large["complete_path_raw_audited"]
            or not controls["all_expected_calls_closed"]
            or abs(small["forward_barrier_eV"] - controls["reference_frozen_difference_eV"]) > 1e-6
            or small["metadata"]["parent_CONTCAR_sha256"] != pair["metadata"]["parent_CONTCAR_sha256"]):
        raise ValueError("Paths lack common-parent audit evidence")
    expected_paw = small["actual_PAW_sha256"]
    if any(row["actual_PAW_sha256"] != expected_paw for row in pair["endpoints"].values()):
        raise ValueError("Endpoint PAW identities differ")
    receipt = large["receipt"]
    bundle = large_path.parent / "job200002_archive0/job200002_archive0.zip"
    checked(bundle.read_bytes(), receipt["sha256"])
    saddle_index, = large["profile"]["highest_sampled_image_indices"]
    proof, = (row for row in large["raw_force_calls"] if row["image"] == saddle_index)
    with ZipFile(bundle) as raw:
        name, = (n for n in raw.namelist() if n.endswith(f"/image{saddle_index:02d}/call_{proof['call']:05d}.zip"))
        with ZipFile(io.BytesIO(checked(raw.read(name), proof["raw_call_sha256"]))) as saddle:
            saddle_poscar = saddle.read("POSCAR")
    initial = "endpoints/initial/CONTCAR"
    large_positions = [checked((LARGE / initial).read_bytes(), large_config["files"][initial]), saddle_poscar]
    small_positions = [checked((SMALL / f"reference_{label}/POSCAR").read_bytes(),
                               small_config["files"][f"reference_{label}/POSCAR"])
                       for label in ("initial", "saddle")]
    cells = [read(io.StringIO(positions[0].decode()), format="vasp").cell.array / repeat
             for positions, repeat in ((small_positions, 2), (large_positions, 3))]
    if not np.allclose(cells[0], cells[1], atol=1e-7, rtol=0):
        raise ValueError("Supercells do not repeat the same oriented primitive lattice")
    template = DEPLOY / "Li2S_matched_k_size_controls_GPU_v1"
    resources = json.loads((DEPLOY / "Li2C2O4_isolated_static_GPU_v1/manifest.json").read_bytes())
    files = {name: (template / name).read_bytes() for name in json.loads((template / "manifest.json").read_bytes())["files"]
             if "/" not in name and name.endswith(".py")}
    batch = (template / "Li2S_matched_k_size_controls_GPU_v1.sbatch").read_text()
    files["run.sbatch"] = batch.replace(template.name, CASE).replace("Li2S_size_k", "Li2O_size_k").encode()
    models = []
    for index, (size, mesh, positions, metadata) in enumerate((
        (23, 6, small_positions, small["metadata"]), (80, 4, large_positions, pair["metadata"]),
    )):
        label = f"size{size}"
        count = (size + 1) // 3
        signature = [dict(row, atomspertype=2 * count - 1 if row["element"] == "Li" else count)
                     for row in small["actual_XML_PAW_signature"]]
        if metadata["charge_e"] != -1 or sum(row["valence"] * row["atomspertype"] for row in signature) + 1 != metadata["NELECT"]:
            raise ValueError("Unexpected defect charge or species count")
        incar = Incar.from_file(SMALL / "reference_initial/INCAR")
        incar["NELECT"] = metadata["NELECT"]
        records = []
        for point, pos in zip(("initial", "saddle"), positions, strict=True):
            base = f"{label}/{point}/"
            files[base + "POSCAR"] = pos
            files[base + "INCAR"] = (str(incar) + "\n").encode()
            files[base + "KPOINTS"] = str(Kpoints.gamma_automatic([mesh] * 3)).encode()
            records.append(dict(folder=point, source_POSCAR_sha256=sha(pos)))
        models.append(dict(index=index, case=label, input_folder=label, material_id=f"Li2O:{size}atoms",
                           primitive_kmesh=[12] * 3, model=dict(atoms=size, NELECT=metadata["NELECT"],
                           kmesh=[mesh] * 3, PAW_signature=signature, records=records)))
    manifest = dict(case=CASE, materials=models, ENCUT_eV=1150, EDIFF_eV=1e-8,
                    required_GPU_binary_sha256=resources["required_GPU_binary_sha256"],
                    PAW_archive=resources["PAW_archive"],
                    PAW_metadata=[x for x in resources["PAW_metadata"] if x["species"] in ("Li_sv", "O")],
                    expected_PAW_sha256=expected_paw,
                    source_audits={p.relative_to(ROOT).as_posix(): sha(p.read_bytes())
                                   for p in (small_path, small_controls, large_path)},
                    source_frozen_large_saddle=proof,
                    scope="Matched primitive k grid, fixed geometry, same charge and PAW. No reoptimized path or conductivity.",
                    files={name: sha(data) for name, data in files.items()})
    files["manifest.json"] = (json.dumps(manifest, indent=2) + "\n").encode()
    if DEST.exists() and any((DEST / name).read_bytes() != data for name, data in files.items()):
        raise ValueError("Existing bundle differs")
    for name, data in files.items():
        path = DEST / name
        path.parent.mkdir(parents=True, exist_ok=True)
        if not path.exists():
            path.write_bytes(data)
    print(sha(files["manifest.json"]))


if __name__ == "__main__":
    main()
