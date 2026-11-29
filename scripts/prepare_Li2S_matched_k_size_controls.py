"""Match Li2S frozen-size controls on a common unfolded primitive Gamma grid."""

import json
import math
import shutil
from pathlib import Path

from pymatgen.io.vasp import Incar, Kpoints

from audit_Li2S_size_periodic_graph import ROOT, checked, read_source, sha
from gamma_mesh_contract import unshifted_gamma_mesh

CASE = "Li2S_matched_k_size_controls_GPU_v1"
SMALL_AUDIT = ROOT / "results/frozen_barrier_raw_audits/20261105T171506Z/Li2S_frozen_path_convergence_v1/analysis.json"
SMALL_PATH = ROOT / "results/GPU_neb_194786/neb_result.json"
KB_EV_K = 8.617333262145e-5


def mesh_in_primitive(kpoints, repeat):
    return [a * b for a, b in zip(kpoints, repeat, strict=True)]


def compare_barriers(small, big, small_controls, big_controls):
    delta = small["forward_barrier_eV"] - big["forward_barrier_eV"]
    sensitivities = {
        label: max(abs(row["change_from_reference_eV"]) for row in raw["checks"])
        for label, raw in (("23_atom", small_controls), ("80_atom", big_controls))
    }
    return dict(
        signed_small_minus_large_forward_barrier_eV=delta, known_frozen_control_max_abs_change_eV=sensitivities,
        equal_attempt_frequency_relative_large_over_small_jump_rate=[
            dict(temperature_K=T, factor=math.exp(delta / (KB_EV_K * T))) for T in (273.15, 298.15, 333.15)
        ],
        scope="Fixed-attempt-frequency sensitivity of two differently sampled charged periodic paths. "
              "The observed difference is not a pure size law. No carrier population or absolute conductivity.",
    )


def main():
    big, _, _, bound = read_source()
    small = json.loads(SMALL_PATH.read_bytes())
    small_audit = json.loads(SMALL_AUDIT.read_bytes())
    big_audit_path = ROOT / bound["frozen_control_evidence"]["audit"]
    big_audit = json.loads(checked(big_audit_path, bound["frozen_control_evidence"]["audit_sha256"]))
    assert small["force_converged"] and small["metadata"]["charge_e"] == big["metadata"]["charge_e"] == -1
    assert small_audit["frozen_geometry_energy_sensitivity_accepted"]
    assert small_audit["all_expected_calls_closed"]
    assert abs(small_audit["reference_frozen_difference_eV"] - small["forward_barrier_eV"]) < 1e-9
    assert small_audit["actual_PAW_sha256"] == big["actual_PAW_sha256"] == big_audit["actual_PAW_sha256"]
    assert abs(small["metadata"]["initial_hop_distance_A"] - big["metadata"]["hop_distance_A"]) < 1e-9
    source_tuples = (
        ("size23", small, small_audit["source_package_manifest_sha256"], "Li2S_frozen_path_convergence_v1", "k5", 6),
        ("size80", big, big_audit["original_package_manifest_sha256"], "Li2S_size_frozen_checks_v1", "reference", 4),
    )
    destination = ROOT / "deployment" / CASE
    destination.mkdir()
    models = []
    for index, (case, path, manifest_hash, package_name, setting, k) in enumerate(source_tuples):
        source = ROOT / "deployment" / package_name
        archived = json.loads(checked(source / "manifest.json", manifest_hash))
        metadata = path["metadata"]
        assert mesh_in_primitive([k]*3, metadata["supercell"]) == [12, 12, 12]
        points = []
        for geometry in ("initial", "saddle"):
            leaf = destination / case / geometry
            leaf.mkdir(parents=True)
            base = f"{setting}_{geometry}/"
            pos = checked(source / (base + "POSCAR"), archived["files"][base + "POSCAR"])
            inc = Incar.from_str(checked(source / (base + "INCAR"), archived["files"][base + "INCAR"]).decode())
            inc.update(ENCUT=950, EDIFF=1e-8, NELM=220, NSW=0, IBRION=-1, ISIF=2, ISYM=0)
            inc.pop("EDIFFG", None)
            (leaf / "POSCAR").write_bytes(pos)
            (leaf / "INCAR").write_bytes((str(inc) + "\n").encode())
            kpoints = str(Kpoints.gamma_automatic([k]*3))
            assert unshifted_gamma_mesh(kpoints) == [k]*3
            (leaf / "KPOINTS").write_bytes(kpoints.encode())
            points.append(dict(folder=geometry, original_folder=base.rstrip("/"), source_POSCAR_sha256=sha(pos)))
        sig = [dict(row) for row in big["actual_XML_PAW_signature"]]
        repeat = int(metadata["atoms"] + 1) // 3
        for row in sig:
            row["atomspertype"] = repeat * (2 if row["element"] == "Li" else 1) - (row["element"] == "Li")
        assert sum(row["atomspertype"] * row["valence"] for row in sig) + 1 == metadata["NELECT"]
        models.append(dict(
            index=index, case=case, input_folder=case, material_id=f"COD:9009060:{metadata['atoms']}atoms",
            original_package_manifest_sha256=manifest_hash, model=dict(
                atoms=metadata["atoms"], NELECT=metadata["NELECT"], kmesh=[k]*3,
                PAW_signature=sig, records=points,
            ), primitive_kmesh=[12,12,12],
        ))

    rotation_package = ROOT / "deployment/Li2S80_rotated_force_checks_GPU_v1"
    current = json.loads((rotation_package / "manifest.json").read_bytes())
    assert big["actual_PAW_sha256"] == current["expected_PAW_sha256"]
    for src, dst in (
        ("archive_frozen_endpoint.py", "archive_endpoint.py"),
        *[(n, n) for n in ("run_Li2S80_rotated_force_checks.py", "Li2S_matched_k_size_controls_GPU_v1.sbatch",
                           "crystal_level1_contract.py", "gamma_mesh_contract.py", "neb_raw_identity_contract.py",
                           "vasp_runtime_precision_contract.py", "normalize_VASP_text_inputs.py")],
    ):
        shutil.copyfile(ROOT / "scripts" / src, destination / dst)
    shutil.copyfile(rotation_package / "run_bulk_pilot.py", destination / "run_bulk_pilot.py")
    manifest = dict(
        case=CASE, materials=models, ENCUT_eV=950, EDIFF_eV=1e-8,
        required_GPU_binary_sha256=current["required_GPU_binary_sha256"],
        PAW_archive=current["PAW_archive"], PAW_metadata=current["PAW_metadata"],
        expected_PAW_sha256=big["actual_PAW_sha256"], inherited_large_path_provenance=bound,
        source_audits={p.relative_to(ROOT).as_posix():sha(p.read_bytes())
                       for p in (SMALL_PATH, SMALL_AUDIT, big_audit_path)},
        prior_observed_rate_sensitivity=compare_barriers(small, big, small_audit, big_audit),
        scope="Frozen 23- and 80-atom endpoints and climbing images. Common electronic settings and shared "
              "unfolded primitive reciprocal grid. No path, defect-population, or size convergence admission.",
        files={p.relative_to(destination).as_posix():sha(p.read_bytes()) for p in sorted(destination.rglob("*")) if p.is_file()},
    )
    (destination/"manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(manifest["prior_observed_rate_sensitivity"]))


if __name__ == "__main__":
    main()
