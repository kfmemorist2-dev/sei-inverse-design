"""Build a matched Ag2S restart comparison from the three audited raw checkpoints."""

import json
import shutil
import zipfile

from pymatgen.io.vasp import Incar

from audit_Ag2S_polymorph_relaxation_20261121 import ROOT, SOURCE, sha
from gamma_mesh_contract import unshifted_gamma_mesh

CASE = "Ag2S_restart_comparison_GPU_v1"


def main():
    audit = SOURCE / "raw_relaxation_audit.json"
    payload = audit.read_bytes()
    prior = json.loads(payload)
    cases = []
    for phase, record in prior["reports"].items():
        folder = SOURCE / phase
        claim = json.loads((folder / "status.json").read_bytes())
        job = claim["worker_job"]
        assert job == record["job"] and not record["candidate_geometry_admitted"]
        terminal = record["points"][-1]
        archive = folder / "public_raw.zip"
        assert sha(archive.read_bytes()) == record["archive_sha256"] == claim["raw_archive"]["sha256"]
        work = f"campaigns/{claim['task']['package']}/{phase}/job_{job}/"
        restart = work + terminal["label"] + "/"
        with zipfile.ZipFile(archive) as raw:
            seed = raw.read(restart + "CONTCAR")
            assert sha(seed) == terminal["CONTCAR_sha256"]
            assert sha(raw.read(restart + "vasprun.xml")) == terminal["XML_sha256"]
            inc = raw.read(restart + "INCAR")
            kpoints = raw.read(restart + "KPOINTS")
            configuration = json.loads(raw.read(work + "frozen_manifest.json"))
            state = json.loads(raw.read(work + "status.json"))
        assert state == claim["scientific_worker_status"]
        template = Incar.from_str(inc.decode())
        assert template["NELECT"] == state["source"]["NELECT"] and template["ENCUT"] == state["cutoff_eV"]
        assert template["ISIF"] == 3 and template["IBRION"] == 2 and template["NSW"] == 2
        assert not template["LWAVE"] and not template["LCHARG"]
        mesh = unshifted_gamma_mesh(kpoints.decode())
        assert mesh == state["kmesh"]
        entry = dict(index=len(cases), case=phase, material_id=state["source"]["material_id"], kmesh=mesh,
                     PAW_metadata=state["source"]["PAW_metadata"], species_order=state["source"]["species_order"],
                     ENCUT_eV=template["ENCUT"], EDIFF_eV=template["EDIFF"], NELECT=template["NELECT"],
                     original_POSCAR_sha256=sha(seed), source_job=job, source_work=work.rstrip("/"),
                     source_archive_sha256=record["archive_sha256"], source_point=terminal)
        cases.append((entry, seed, inc, kpoints, configuration))
    assert len(cases) == 3
    binaries = {data["required_GPU_binary_sha256"] for *_, data in cases}
    paw_sources = {data["PAW_archive"] for *_, data in cases}
    binary, = binaries
    paw_archive, = paw_sources

    output = ROOT / "deployment" / CASE
    output.mkdir()
    for entry, seed, inc, kpoints, _ in cases:
        folder = output / entry["case"]
        folder.mkdir()
        (folder / "POSCAR").write_bytes(seed)
        (folder / "INCAR").write_bytes(inc)
        (folder / "KPOINTS").write_bytes(kpoints)
    for source, target in (
        ("archive_frozen_endpoint.py", "archive_endpoint.py"),
        *[(name, name) for name in ("run_Ag2S_restart_comparison.py", "crystal_level1_contract.py",
                                   "gamma_mesh_contract.py", "neb_raw_identity_contract.py",
                                   "vasp_runtime_precision_contract.py", "normalize_VASP_text_inputs.py",
                                   "Ag2S_restart_comparison_GPU_v1.sbatch")],
    ):
        shutil.copyfile(ROOT / "scripts" / source, output / target)
    shutil.copyfile(ROOT / "deployment/crystal_cohort_level1_GPU_wave5_v1/run_bulk_pilot.py", output / "run_bulk_pilot.py")
    manifest = dict(
        case=CASE, materials=[entry for entry, *_ in cases], required_GPU_binary_sha256=binary,
        PAW_archive=paw_archive, source_audit=audit.relative_to(ROOT).as_posix(), source_audit_sha256=sha(payload),
        match_actual_steps=8, continuous_relaxation_NSW=8, restarted_relaxation_NSW=[2] * 4,
        scientific_scope="Fixed-Hamiltonian optimizer-history diagnostic; no relaxed parent or elastic admission.",
        files={p.relative_to(output).as_posix(): sha(p.read_bytes()) for p in sorted(output.rglob("*")) if p.is_file()},
    )
    (output / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print(sha((output / "manifest.json").read_bytes()))


if __name__ == "__main__":
    main()
