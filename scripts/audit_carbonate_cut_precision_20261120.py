"""Replay both carbonate precision control series and compare the complete tensors when available."""
import argparse
import json
import subprocess
import sys
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path

import numpy as np

from audit_carbonate_chunked_pilot_v3 import ROOT, audit_leaf, sha

sys.path.insert(0, str(ROOT))
from finite_strain_DFT_contract import ORDER, fit, states
from sei import cauchy_to_second_piola


QUEUE = "sei_continuous_GPU_20261116"
BASE_DEST = ROOT / "results/carbonate_cut_precision_raw_20261120"
VARIANTS = {
    "cut1150": (1150, [10, 10, 7], BASE_DEST),
    "kfine": (1050, [12, 12, 9], ROOT / "results/carbonate_kfine_precision_raw_20261120"),
}
PRIVATE = {"POTCAR", "WAVECAR", "CHG", "CHGCAR", "WAVEDER"}
REMOTE_ROOT = "<HPC_ROOT>/sei_inverse_design"


def collect_closed_points():
    paths = " ".join(
        f"carbonate_tensor_{variant}_GPU_20261117_{index}/status.json"
        for variant in VARIANTS for index in range(24)
    )
    command = f"""cd {REMOTE_ROOT}/campaigns/{QUEUE} &&
for path in {paths}; do
    if test -f "$path"; then cat -- "$path"; printf '\n'; fi
done"""
    buffer = subprocess.check_output(
        ["ssh", "-o", "BatchMode=yes", "battery-server", command], text=True
    ).lstrip()
    decoder = json.JSONDecoder()
    while buffer:
        claim, end = decoder.raw_decode(buffer)
        buffer = buffer[end:].lstrip()
        if claim["stage"] != "driver_finished" or claim.get("exit_code") != 0 or "raw_archive" not in claim:
            continue
        variant, index = (claim["task"][name] for name in ("variant", "index"))
        assert variant in VARIANTS
        assert index in range(24) and claim["task"]["index"] == index
        task = f"carbonate_tensor_{variant}_GPU_20261117_{index}"
        expected = f"campaigns/{QUEUE}/{task}/public_raw.zip"
        receipt = claim["raw_archive"]
        assert claim["task"]["id"] == task and receipt["path"] == expected
        folder = VARIANTS[variant][2] / f"point_{index}"
        folder.mkdir(parents=True, exist_ok=True)
        archive = folder / "public_raw.zip"
        status = folder / "status.json"
        if status.exists() and json.loads(status.read_bytes()) != claim:
            raise ValueError(f"Local and server claim differ for {task}")
        if not archive.exists():
            pending = archive.with_suffix(".partial")
            subprocess.run(["scp", "-q", "-o", "BatchMode=yes",
                f"battery-server:{REMOTE_ROOT}/{expected}", str(pending)], check=True)
            assert pending.stat().st_size == receipt["bytes"] and sha(pending.read_bytes()) == receipt["sha256"]
            pending.replace(archive)
        if not status.exists():
            pending_status = status.with_suffix(".partial")
            pending_status.write_text(json.dumps(claim, indent=2), encoding="utf-8")
            pending_status.replace(status)


def baseline_raw(index, record, point):
    previous = record["final_reference"]
    if "source_archive_receipt" in record:
        receipt = record["source_archive_receipt"]
        archive = ROOT / receipt["local_file"]
    else:
        job = record["source_job"]
        archive = ROOT / f"results/carbonate_restart_raw_20261117/job{job}/job{job}.zip"
        receipt = json.loads(archive.with_suffix(".json").read_bytes())
    assert archive.stat().st_size == receipt["bytes"] and sha(archive.read_bytes()) == receipt["sha256"]
    prefix = point["source_closed_work"] + "/final_static/"
    assert prefix.endswith(f"/point_{index:02d}/job_{record['source_job']}/final_static/")
    with zipfile.ZipFile(archive) as raw:
        xml = raw.read(prefix + "vasprun.xml")
        seed = raw.read(prefix + "CONTCAR")
    assert sha(xml) == point["source_XML_sha256"] == previous["XML_sha256"]
    assert sha(seed) == point["source_CONTCAR_sha256"] == previous["CONTCAR_sha256"]
    step = ET.fromstring(xml).findall("calculation")[-1]
    stress = -0.1 * np.array([np.fromstring(v.text, sep=" ") for v in step.findall("varray[@name='stress']/v")])
    assert stress.shape == (3, 3) and np.allclose(stress, previous["Cauchy_tensile_GPa"], atol=1e-9, rtol=0)
    return seed, stress


def audit_point(folder, package, config, manifest_digest, baseline, accounting):
    claim = json.loads((folder / "status.json").read_bytes())
    task = claim["task"]
    index, job = task["index"], claim["worker_job"]
    case = config["case"]
    assert task["id"] == f"{case}_{index}" and task["package"] == case
    assert task["manifest_sha256"] == manifest_digest and task["strain_index"] == index
    assert claim["stage"] == "driver_finished" and claim["exit_code"] == 0
    assert not claim["scientific_admission"] and claim["GPU"]
    assert accounting[job][1] == claim["node"]
    proof = claim["raw_archive"]
    assert proof["path"] == f"campaigns/{QUEUE}/{task['id']}/public_raw.zip"
    archive = folder / "public_raw.zip"
    assert archive.stat().st_size == proof["bytes"] and sha(archive.read_bytes()) == proof["sha256"]
    point = config["points"][index]
    raw_seed, baseline_stress = baseline_raw(index, baseline[index], point)
    position = (package / point["POSCAR_file"]).read_bytes()
    assert position == raw_seed
    prefix = f"campaigns/{case}/point_{index:02d}/job_{job}/"
    with zipfile.ZipFile(archive) as raw:
        names = raw.namelist()
        assert len(set(names)) == len(names)
        assert all(not Path(n).is_absolute() and ".." not in Path(n).parts and Path(n).name not in PRIVATE
                   for n in names)
        assert sha(raw.read(f"deployment/{case}/manifest.json")) == manifest_digest
        assert raw.read(prefix + "executed_driver.py") == (package / task["driver"]).read_bytes()
        assert json.loads(raw.read(prefix + "frozen_manifest.json")) == config
        state = json.loads(raw.read(prefix + "status.json"))
        assert state == claim["scientific_worker_status"]
        assert state["stage"] == "closed_point_requires_raw_audit" and state["Slurm_job"] == job
        assert state["package_manifest_sha256"] == manifest_digest and state["hostname"] == claim["node"]
        assert not state["CPU_fallback_allowed"] and not state["DFT_property_admitted"]
        provenance = json.loads(raw.read(prefix + "provenance.json"))
        assert provenance["source_geometry_only"] and not provenance["source_quantum_labels_reused"]
        assert provenance["seed_sha256"] == sha(position) and provenance["point"] == point
        assert provenance["PAW_sha256"] == config["expected_PAW_sha256"]
        assert provenance["package_manifest_sha256"] == manifest_digest
        result = json.loads(raw.read(prefix + "result.json"))
        rows = result["points"]
        expected_labels = [f"relax_chunk_{i:02d}" for i in range(1, len(rows))] + ["final_static"]
        assert 3 <= len(rows) <= config["maximum_relaxation_processes"] + 1
        assert [r["label"] for r in rows] == expected_labels
        actual_labels = {n[len(prefix):].split("/")[0] for n in names
                         if n.startswith(prefix) and n.endswith("/vasprun.xml")}
        assert actual_labels == set(expected_labels)
        assert json.loads(raw.read(prefix + "partial_result.json"))["points"] == rows
        stages = []
        consecutive = 0
        for row in rows:
            label = row["label"]
            relax = label != "final_static"
            actual, audit, position = audit_leaf(raw, prefix + label + "/", position, relax,
                                                  package, config, job, index)
            assert all(actual[k] == row[k] for k in actual)
            stages.append(dict(label=label, **actual, **audit))
            if relax:
                consecutive = consecutive + 1 if actual["point_force_accepted"] else 0
                assert consecutive < 2 or label == expected_labels[-2]
        assert consecutive == 2 and actual["point_force_accepted"]
        assert result["point"] == point and result["index"] == index
        assert result["final_parent_stage"] == expected_labels[-2] and result["provisional_point_accepted"]
        assert result["requires_independent_raw_audit"] and not result["strained_cell_zero_stress_gate_applied"]
    f = np.array(point["deformation_gradient"])
    reference_pk2 = cauchy_to_second_piola(baseline_stress, f)[ORDER]
    cut_pk2 = cauchy_to_second_piola(np.array(actual["Cauchy_tensile_GPa"]), f)[ORDER]
    return dict(index=index, job=job, scheduler_state=accounting[job][0], claim=claim,
                stages=stages, baseline_PK2_GPa=reference_pk2.tolist(), control_PK2_GPa=cut_pk2.tolist())


def tensor_comparison(details, baseline_tensor, config, matched):
    samples = [dict(index=row["index"],
                    deformation_gradient=config["points"][row["index"]]["deformation_gradient"],
                    Cauchy_tensile_GPa=row["stages"][-1]["Cauchy_tensile_GPa"],
                    max_force_eV_A=row["stages"][-1]["max_force_eV_A"])
               for row in details]
    control = fit(samples, config["force_limit_eV_A"], config["tensor_relative_range_limit"],
                  config["tensor_asymmetry_limit_GPa"], config["B_G_range_limit"])
    differences = {}
    for key in ("C_raw_GPa", "C_half_range_raw_GPa"):
        reference = np.array(baseline_tensor[key])
        observed = np.array(control[key])
        for matched_key, expected in (("baseline_slope_GPa", reference), ("control_slope_GPa", observed)):
            half, full = (np.column_stack([p[matched_key] for p in matched if p["amplitude"] == amplitude])
                          for amplitude in (.005, .01))
            independently_reconstructed = half if key == "C_half_range_raw_GPa" else (half + 4 * full) / 5
            assert np.allclose(independently_reconstructed, expected, atol=1e-8, rtol=0)
        delta = observed - reference
        differences[key] = dict(max_absolute_GPa=float(np.max(np.abs(delta))),
                                relative_frobenius=float(np.linalg.norm(delta) / np.linalg.norm(reference)))
    property_deltas = None
    if control["accepted"]:
        property_deltas = {key: control["properties"][key] - baseline_tensor["properties"][key]
                           for key in ("E_GPa", "B_GPa", "G_GPa")}
    return dict(control_fit=control, differences=differences, modulus_deltas_GPa=property_deltas)


def audit_variant(variant):
    cutoff, mesh, dest = VARIANTS[variant]
    case = f"carbonate_tensor_{variant}_GPU_20261117"
    package = ROOT / "deployment" / case
    manifest = (package / "manifest.json").read_bytes()
    digest = sha(manifest)
    config = json.loads(manifest)
    assert config["case"] == case and config["precision_variant"] == variant
    assert config["ENCUT_eV"] == cutoff and config["kmesh"] == mesh
    assert config["force_limit_eV_A"] == 1e-4
    for name, expected in config["files"].items():
        assert sha((package / name).read_bytes()) == expected, name
    source = (package / "source_strict24_raw_audit.json").read_bytes()
    assert sha(source) == config["source_strict24_raw_audit_sha256"]
    baseline_report = json.loads(source)
    assert baseline_report["elastic_properties_admitted"] and baseline_report["tensor"]["accepted"]
    baseline = {r["point"]["index"]: r for r in baseline_report["raw_points"]}
    assert set(baseline) == set(range(24))
    folders = sorted(p.parent for p in dest.glob("point_*/status.json"))
    jobs = sorted({json.loads((p / "status.json").read_bytes())["worker_job"] for p in folders})
    assert all(j.isdecimal() for j in jobs)
    ledger = subprocess.check_output(["ssh", "-o", "BatchMode=yes", "battery-server",
        f"sacct -X -n -P -j {','.join(jobs)} -o JobIDRaw,State,NodeList"], text=True) if jobs else ""
    accounting = {j: (state, node) for j, state, node in (line.split("|") for line in ledger.splitlines())}
    details = [audit_point(folder, package, config, digest, baseline, accounting) for folder in folders]
    by_index = {row["index"]: row for row in details}
    assert len(by_index) == len(details)
    matched = []
    for minus, plus in zip(states()[::2], states()[1::2]):
        i, j = minus["index"], plus["index"]
        if not {i, j} <= by_index.keys():
            continue
        before, after = ((np.array(by_index[j][key]) - by_index[i][key]) / (2 * plus["magnitude"])
                         for key in ("baseline_PK2_GPa", "control_PK2_GPa"))
        matched.append(dict(amplitude=plus["magnitude"], strain_component=plus["component"],
                            baseline_slope_GPa=before.tolist(), control_slope_GPa=after.tolist(),
                            delta_GPa=(after - before).tolist()))
    missing = sorted(set(range(24)) - by_index.keys())
    comparison = None if missing else tensor_comparison(details, baseline_report["tensor"], config, matched)
    return dict(variant=variant, ENCUT_eV=cutoff, kmesh=mesh, manifest_sha256=digest,
                baseline_audit_sha256=sha(source), raw_points=details,
                closed_indices=sorted(by_index), missing_indices=missing,
                matched_PK2_slope_components=matched, full_tensor_comparison=comparison)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--collect", action="store_true", help="Fetch closed public archives from the Slurm queue")
    if parser.parse_args().collect:
        collect_closed_points()
    results = [audit_variant(variant) for variant in VARIANTS]
    assert len({row["baseline_audit_sha256"] for row in results}) == 1
    output = BASE_DEST / "precision_comparison.json"
    data = dict(controls=results, both_complete=all(r["full_tensor_comparison"] is not None for r in results),
                scope="Numerical sensitivity to separate cutoff and k-mesh changes at fixed strain definitions")
    output.write_text(json.dumps(data, indent=2, allow_nan=False), encoding="utf-8")
    print(json.dumps({r["variant"]: len(r["closed_indices"]) for r in results}))


if __name__ == "__main__":
    main()
