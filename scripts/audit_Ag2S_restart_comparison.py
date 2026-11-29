"""Validate Ag2S GPU comparison results and count force evaluations and geometry updates."""

import argparse
import json
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path, PurePosixPath

import numpy as np
from pymatgen.core import Structure
from pymatgen.io.vasp import Incar

from audit_Ag2S_polymorph_relaxation_20261121 import ROOT, matrix, max_component, sha
from gamma_mesh_contract import unshifted_gamma_mesh
from neb_raw_identity_contract import require_normal_gpu_termination, require_same_paw
from vasp_runtime_precision_contract import require_actual_ediff

CASE = "Ag2S_restart_comparison_GPU_v1"
CALLS = [
    ("baseline_static", 0, None), ("continuous_08", 8, None),
    *((f"reset_{i:02d}", 2, f"reset_{i-1:02d}" if i > 1 else None) for i in range(1, 5)),
    ("continuous_static", 0, "continuous_08"), ("reset_static", 0, "reset_04"),
]


def xml_geometry(node):
    return matrix(node.find("crystal"), "basis"), matrix(node, "positions")


def geometry(payload):
    structure = Structure.from_str(payload.decode(), fmt="poscar")
    return (structure.lattice.matrix, structure.frac_coords), [site.specie.symbol for site in structure]


def same_geometry(left, right):
    offset = left[1] - right[1]
    return bool(np.allclose(left[0], right[0], rtol=0, atol=1e-6)
                and max_component(offset - np.rint(offset)) < 1e-6)


def replay_point(raw, prefix, parent_poscar, template, nsw, entry, binary, job, saved):
    read = lambda name: raw.read(prefix + name)
    seed, contcar, xml, outcar = (read(name) for name in ("POSCAR", "CONTCAR", "vasprun.xml", "OUTCAR"))
    start, species = geometry(seed)
    declared, initial_species = geometry(parent_poscar)
    assert seed == parent_poscar and initial_species == species and same_geometry(start, declared)
    finish, final_species = geometry(contcar)
    assert species == final_species
    expected = Incar(dict(template))
    expected.update(NSW=nsw, IBRION=2 if nsw else -1, ISIF=3 if nsw else 2)
    actual = Incar.from_str(read("INCAR").decode())
    # The older pymatgen writer changes the case of the descriptive SYSTEM label.
    assert actual.pop("SYSTEM").casefold() == expected.pop("SYSTEM").casefold()
    assert actual == expected
    assert (sha(xml), sha(contcar)) == (saved["XML_sha256"], saved["CONTCAR_sha256"])
    signature = [
        dict(element=element, atomspertype=species.count(element), valence=paw["ZVAL"], pseudopotential=paw["TITEL"])
        for element, paw in zip(entry["species_order"], entry["PAW_metadata"], strict=True)
    ]
    require_same_paw(xml, signature)
    require_normal_gpu_termination(outcar, read("vasp.stdout"))
    backend = json.loads(read("GPU_backend.json"))
    assert backend["Slurm_job_id"] == str(job) and backend["binary_sha256"] == binary
    assert not backend["CPU_fallback_allowed"] and backend["CUDA_VISIBLE_DEVICES"]
    tree = ET.fromstring(xml)
    params = {node.attrib["name"]: node.text.strip() for node in tree.findall("parameters//i") if node.text}
    for field in ("NSW", "IBRION", "ISIF", "ISYM", "NELECT", "ISPIN", "ISMEAR", "SIGMA", "POTIM", "NELM", "EDIFFG"):
        assert float(params[field]) == float(expected[field]), field
    assert float(params["ENMAX"]) == entry["ENCUT_eV"] and params["GGA"] == expected["GGA"].upper()
    assert all(params[flag].upper() in {"F", "FALSE", ".FALSE."} for flag in
               ("LHFCALC", "LDAU", "LSORBIT", "LNONCOLLINEAR", "LWAVE", "LCHARG"))
    require_actual_ediff(outcar, entry["EDIFF_eV"], params["EDIFF"])
    assert unshifted_gamma_mesh(read("KPOINTS").decode()) == entry["kmesh"]
    assert list(map(int, tree.findtext("kpoints/generation/v[@name='divisions']").split())) == entry["kmesh"]
    samples = tree.findall("calculation")
    assert len(samples) == saved["ionic_steps"] and 1 <= len(samples) <= max(nsw, 1)
    assert all(0 < len(item.findall("scstep")) < int(params["NELM"]) for item in samples)
    internal = [xml_geometry(sample.find("structure")) for sample in samples]
    assert same_geometry(start, internal[0]) and same_geometry(finish, internal[-1])
    assert same_geometry(xml_geometry(tree.find("structure[@name='finalpos']")), finish)
    updates = sum(not same_geometry(a, b) for a, b in zip(internal, internal[1:]))
    if not nsw:
        assert same_geometry(start, finish) and updates == 0
    last = samples[-1]
    force = float(np.linalg.norm(matrix(last, "forces"), axis=1).max())
    stress = max_component(matrix(last, "stress") * .1)
    energy = float(last.findtext("energy/i[@name='e_0_energy']"))
    assert np.isclose(force, saved["max_force_eV_A"], atol=1e-12, rtol=0)
    assert np.isclose(stress, saved.get("max_stress_component_GPa", max_component(np.array(saved["stress_GPa"]))),
                      atol=1e-12, rtol=0)
    assert energy == saved["energy_eV"]
    return dict(force_evaluations=len(samples), evaluated_geometry_updates=updates,
                max_force_eV_A=force, max_stress_component_GPa=stress, energy_eV=energy,
                XML_sha256=sha(xml), CONTCAR_sha256=sha(contcar)), contcar


def summarize(observations, step_budget):
    continuous = observations["continuous_08"]
    restarted = [observations[f"reset_{i:02d}"] for i in range(1, 5)]
    matched = continuous["force_evaluations"] == sum(row["force_evaluations"] for row in restarted) == step_budget
    final = observations["continuous_static"]
    reset = observations["reset_static"]
    return dict(
        matched_force_evaluation_budget=matched,
        ionic_geometry_updates={"continuous": continuous["evaluated_geometry_updates"],
                                "restarted": sum(row["evaluated_geometry_updates"] for row in restarted)},
        continuous_minus_restarted_at_matched_force_evaluations={
            key: final[key] - reset[key] for key in ("max_force_eV_A", "max_stress_component_GPa", "energy_eV")
        } if matched else None,
        scope="Fixed force-evaluation budget. Resetting repeats the initial geometry evaluation and changes "
              "the number of optimizer geometry updates. No individual physical cause isolated.",
    )


def audit_case(receipt_path, manifest, cfg, accounting, case_name=CASE):
    package = ROOT / "deployment" / case_name
    receipt = json.loads(receipt_path.read_bytes())
    job, array, index = (receipt[key] for key in ("source_job", "array_job", "index"))
    entry = cfg["materials"][index]
    assert (entry["index"], entry["material_id"], receipt["worker_exit_code"]) == (index, receipt["material_id"], 0)
    scheduler = next(row for row in accounting if row.startswith(f"{array}_{index}|{job}|COMPLETED|0:0|"))
    archive = receipt_path.with_suffix(".zip")
    assert archive.stat().st_size == receipt["bytes"] and sha(archive.read_bytes()) == receipt["sha256"]
    case = entry["case"]
    prefix = f"campaigns/{case_name}/{case}/job_{job}/"
    base = f"deployment/{case_name}/"
    with zipfile.ZipFile(archive) as raw:
        names = raw.namelist()
        assert len(names) == len(set(names)) and not any(
            PurePosixPath(name).is_absolute() or ".." in PurePosixPath(name).parts
            or PurePosixPath(name).name in {"POTCAR", "WAVECAR", "CHG", "CHGCAR", "WAVEDER"} for name in names
        )
        assert raw.read(base + "manifest.json") == manifest
        for name, digest in cfg["files"].items():
            assert sha(raw.read(base + name)) == digest == sha((package / name).read_bytes())
        assert raw.read(prefix + "executed_driver.py") == raw.read(base + "run_Ag2S_restart_comparison.py")
        state = json.loads(raw.read(prefix + "status.json"))
        assert state["job"] == str(job) and state["material_id"] == entry["material_id"]
        assert state["package_manifest_sha256"] == sha(manifest)
        assert state["stage"] == "closed_comparison_requires_independent_raw_audit" and not state["property_admitted"]
        result = json.loads(raw.read(prefix + "result.json"))
        records = json.loads(raw.read(prefix + "partial_result.json"))
        assert result["records"] == records and not result["property_admitted"]
        assert set(records) == {label for label, _, _ in CALLS}
        seed = raw.read(base + f"{case}/POSCAR")
        assert sha(seed) == entry["original_POSCAR_sha256"]
        template = Incar.from_str(raw.read(base + f"{case}/INCAR").decode())
        observations, endpoints = {}, {}
        for label, nsw, parent in CALLS:
            before = endpoints[parent] if parent else seed
            saved = records[label]
            assert saved["input_geometry_sha256"] == sha(before) and saved["nominal_NSW"] == nsw
            observations[label], endpoints[label] = replay_point(
                raw, prefix + label + "/", before, template, nsw, entry, cfg["required_GPU_binary_sha256"], job, saved,
            )
    comparison = summarize(observations, cfg["match_actual_steps"])
    assert comparison["matched_force_evaluation_budget"] == result["equal_actual_ionic_step_budget"]
    return case, dict(scheduler=scheduler, archive_sha256=receipt["sha256"], calls=observations, comparison=comparison)


def main():
    if not __debug__:
        raise RuntimeError("Raw audit requires Python assertions enabled")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("receipts", type=Path)
    cli.add_argument("accounting", type=Path, help="sacct -X -n -P -o JobID,JobIDRaw,State,ExitCode,NodeList")
    cli.add_argument("output", type=Path)
    cli.add_argument("--package", choices=(CASE, CASE + "_py39"), default=CASE)
    args = cli.parse_args()
    if not args.receipts.is_dir():
        cli.error("receipts directory does not exist")
    manifest = (ROOT / "deployment" / args.package / "manifest.json").read_bytes()
    cfg = json.loads(manifest)
    accounting = args.accounting.read_text(encoding="utf-8-sig").splitlines()
    completed = {}
    for receipt in sorted(args.receipts.glob("job*.json")):
        case, observation = audit_case(receipt, manifest, cfg, accounting, args.package)
        if case in completed:
            raise ValueError(f"Repeated completed fixture: {case}")
        completed[case] = observation
    result = dict(manifest_sha256=sha(manifest), audited_cases=completed,
                  pending_cases=[row["case"] for row in cfg["materials"] if row["case"] not in completed],
                  new_parent_properties_admitted=False)
    with args.output.open("x", encoding="utf-8") as output:
        json.dump(result, output, indent=2, allow_nan=False)
        output.write("\n")


if __name__ == "__main__":
    main()
