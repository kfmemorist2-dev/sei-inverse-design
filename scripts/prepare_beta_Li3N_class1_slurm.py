"""Freeze the two indispensable class-1 β-Li3N vacancy endpoints for Slurm."""

import json
from pathlib import Path

from prepare_beta_Li3N_escape_slurm import checked, sha


ROOT = Path(__file__).resolve().parents[1]
CASE = "beta_Li3N_class1_strict_endpoints_GPU_v1"
DEPL = ROOT / "deployment"


def main():
    check = ROOT / "results/beta_Li3N_geometric_hop_coverage_v1.json"
    report = json.loads(check.read_bytes())
    if report["minimum_geometric_3D_class_sets"] != [[0, 1]]:
        raise ValueError("Expected class 1 to be indispensable in the enumerated graph")
    source = DEPL / "polymorph_vacancy_endpoints_v1"
    prepared = json.loads((source / "manifest.json").read_bytes())
    request_file = ROOT / "results/polymorph_Li_hop_requests_v1/requests.json"
    if (sha(request_file.read_bytes()) != prepared["source_request_sha256"]
            or sha(request_file.read_bytes()) != report["source_hashes"][request_file.relative_to(ROOT).as_posix()]):
        raise ValueError("Endpoint geometry request changed")
    case, = (row for row in prepared["cases"] if row["case"] == "beta_Li3N_ideal_class1")
    folder = source / case["case"]
    if (case["atoms"], case["NELECT"], case["charge_e"]) != (31, 110, -1):
        raise ValueError("Expected a single charged vacancy")
    worker = DEPL / "beta_Li3N_negative_direction_escape_GPU_v1"
    prior = json.loads((ROOT / "results/beta_Li3N_negative_direction_escape_GPU_v1_submission.json").read_bytes())
    cfg = json.loads(checked((worker / "manifest.json").read_bytes(), prior["manifest_sha256"]))
    files = {name: checked((worker / name).read_bytes(), digest) for name, digest in cfg["files"].items()
             if name.endswith(".py")}
    reference = "perfect_reference_POSCAR"
    files[reference] = checked((folder / reference).read_bytes(), case["files"][reference])
    vacancy = DEPL / "SG31_phosphate_strict_endpoints_GPU_v1_py39"
    vacancy_cfg = json.loads((vacancy / "manifest.json").read_bytes())
    for name in ("audit_vacancy_endpoints.py", "validate_interface_snapshot.py"):
        files[name] = checked((vacancy / name).read_bytes(), vacancy_cfg["files"][name])
    materials = []
    for index, row in enumerate(case["endpoints"]):
        name = row["endpoint"]
        path = name + "/POSCAR"
        files[path] = checked((folder / path).read_bytes(), case["files"][path])
        for setting in ("INCAR", "KPOINTS"):
            src = "negative_escape/" + setting
            files[name + "/" + setting] = checked((worker / src).read_bytes(), cfg["files"][src])
        materials.append(dict(index=index, case=name, material_id=f"beta_Li3N:class1:{name}",
                              expected_vacancy_site=row["expected_vacancy_site"]))
    sbatch = checked((worker / "run.sbatch").read_bytes(), cfg["files"]["run.sbatch"]).decode()
    files["run.sbatch"] = (sbatch.replace(worker.name, CASE).replace("beta_escape", "beta_class1")).encode()
    for name in ("center_XML_sha256", "direction_audit_sha256", "vacancy_site_after_relaxation_unassigned"):
        cfg.pop(name)
    cfg.update(case=CASE, materials=materials, class_index=1, geometry_audit_sha256=sha(check.read_bytes()),
               representative=case["representative"],
               scope="Class-1 charged vacancy endpoints, fixed pristine cell. No accepted hopping barrier or kinetics.",
               files={name: sha(content) for name, content in files.items()})
    files["manifest.json"] = (json.dumps(cfg, indent=2, allow_nan=False) + "\n").encode()
    out = DEPL / CASE
    out.mkdir(exist_ok=True)
    for name, content in files.items():
        file = out / name
        file.parent.mkdir(parents=True, exist_ok=True)
        if file.exists() and name != "manifest.json" and file.read_bytes() != content:
            raise ValueError(f"Existing frozen file changed: {name}")
        file.write_bytes(content)
    print(sha(files["manifest.json"]))


if __name__ == "__main__":
    main()
