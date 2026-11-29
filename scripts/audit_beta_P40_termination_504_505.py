"""Audit P40 beta-Li3N termination bundles job504/job505 (chunks 07-16) chained to job498/job499 (chunks 01-06)."""

import hashlib
import io
import json
import sys
import xml.etree.ElementTree as ET
from pathlib import Path
from zipfile import ZipFile

import numpy as np
from ase.geometry import find_mic
from ase.io import read
from pymatgen.io.ase import AseAtomsAdaptor
from pymatgen.io.vasp import Incar, Poscar

sys.path.insert(0, str(Path(__file__).resolve().parent))
from audit_Li2O_80atom_endpoints_20261120 import ROOT, replay, sha
from audit_vacancy_endpoints import identify_vacancy
from rank_beta_vacancy_assignments import rank


OLD_CASE = "beta_Li3N_negative_direction_escape_GPU_v1_P40"
NEW_CASE = OLD_CASE + "_timeout_resume"
OLD_DIR = ROOT / "results/beta_P40_timeout_raw_20261124"
NEW_DIR = ROOT / "results/p40_beta_Li3N_504_505_audit_20261127"
REF_PATH = ROOT / "deployment/polymorph_vacancy_endpoints_v1/beta_Li3N_ideal_class0/perfect_reference_POSCAR"


def signature_for(cfg):
    return [
        dict(atomspertype=count, element=symbol, valence=p["ZVAL"], pseudopotential=p["TITEL"])
        for (symbol, count), p in zip(cfg["species_counts"], cfg["PAW_metadata"], strict=True)
    ]


def audit_branch(prior_job, resumed_job, branch, array_index, reference_atoms, perfect_pmg):
    # 1. Verify predecessor (chunks 01-06)
    prior_receipt = json.loads((OLD_DIR / f"job{prior_job}.json").read_bytes())
    prior_zip_path = OLD_DIR / f"job{prior_job}.zip"
    assert prior_zip_path.stat().st_size == prior_receipt["bytes"]
    assert sha(prior_zip_path.read_bytes()) == prior_receipt["sha256"]

    old_pkg = f"deployment/{OLD_CASE}/"
    old_work = f"campaigns/{OLD_CASE}/{branch}/job_{prior_job}/"

    all_stages = []
    with ZipFile(prior_zip_path) as z_old:
        old_manifest = z_old.read(old_pkg + "manifest.json")
        old_cfg = json.loads(old_manifest)
        for name, digest in old_cfg["files"].items():
            assert sha(z_old.read(old_pkg + name)) == digest
        center = read(io.StringIO(z_old.read(old_pkg + "center_POSCAR").decode()), format="vasp")
        direction = np.asarray(json.loads(z_old.read(old_pkg + "direction.json")))
        seed_bytes = z_old.read(old_pkg + f"{branch}/POSCAR")
        geometry = read(io.StringIO(seed_bytes.decode()), format="vasp")
        settings = Incar.from_str(z_old.read(old_pkg + f"{branch}/INCAR").decode())
        old_state = json.loads(z_old.read(old_work + "status.json"))
        assert old_state["package_manifest_sha256"] == sha(old_manifest)
        assert old_state["current_call"] == "relax_chunk_07"
        old_rows = json.loads(z_old.read(old_work + "partial_result.json"))
        assert len(old_rows) == 6
        sig = signature_for(old_cfg)
        for idx, pt in enumerate(old_rows, 1):
            label = f"relax_chunk_{idx:02d}"
            assert pt["label"] == label
            backend = json.loads(z_old.read(old_work + label + "/GPU_backend.json"))
            assert "GPU_KERNEL_EXECUTED" in backend["openacc_probe"]
            row, geometry, _ = replay(
                z_old, old_work, label, geometry, dict(old_cfg, charge_e=-1), sig, settings, prior_job, pt
            )
            contcar_bytes = z_old.read(old_work + label + "/CONTCAR")
            xml_bytes = z_old.read(old_work + label + "/vasprun.xml")
            all_stages.append((idx, prior_job, row, contcar_bytes, xml_bytes))
        chunk06_contcar = z_old.read(old_work + "relax_chunk_06/CONTCAR")

    # 2. Verify termination bundle (chunks 07-16) and Slurm walltime log
    new_receipt = json.loads((NEW_DIR / f"job{resumed_job}.json").read_bytes())
    new_zip_path = NEW_DIR / f"job{resumed_job}.zip"
    assert new_zip_path.stat().st_size == new_receipt["bytes"]
    assert sha(new_zip_path.read_bytes()) == new_receipt["sha256"]
    assert new_receipt["source_job"] == resumed_job and new_receipt["index"] == array_index
    assert new_receipt["scientific_admission"] is False

    slurm_log_path = NEW_DIR / f"beta_escape_P40_resume_504_{array_index}.log"
    slurm_log_text = slurm_log_path.read_text(encoding="utf-8", errors="replace")
    timeout_lines = [
        ln for ln in slurm_log_text.splitlines()
        if f"JOB {resumed_job} " in ln and "DUE TO TIME LIMIT" in ln
    ]
    assert len(timeout_lines) == 1, f"Expected exact walltime termination line for {resumed_job}"

    new_pkg = f"deployment/{NEW_CASE}/"
    new_work = f"campaigns/{NEW_CASE}/{branch}/job_{resumed_job}/"

    with ZipFile(new_zip_path) as z_new:
        new_manifest = z_new.read(new_pkg + "manifest.json")
        new_cfg = json.loads(new_manifest)
        for name, digest in new_cfg["files"].items():
            assert sha(z_new.read(new_pkg + name)) == digest
        entry, = [m for m in new_cfg["materials"] if m["case"] == branch]
        assert entry["restart"]["source_job"] == prior_job
        assert z_new.read(new_work + "executed_driver.py") == z_new.read(new_pkg + "run_endpoint.py")
        restart_poscar = z_new.read(new_pkg + f"{branch}/restart_POSCAR")
        assert sha(restart_poscar) == sha(chunk06_contcar) == entry["restart"]["geometry_sha256"]
        new_state = json.loads(z_new.read(new_work + "status.json"))
        assert new_state["package_manifest_sha256"] == sha(new_manifest)
        assert new_state["current_call"] == "relax_chunk_17"
        assert new_state["endpoint_admitted"] is False
        new_rows = json.loads(z_new.read(new_work + "partial_result.json"))
        assert [r["label"] for r in new_rows] == [f"relax_chunk_{i:02d}" for i in range(7, 17)]
        new_settings = Incar.from_str(z_new.read(new_pkg + f"{branch}/INCAR").decode())
        sig_new = signature_for(new_cfg)
        for idx, pt in enumerate(new_rows, 7):
            label = f"relax_chunk_{idx:02d}"
            backend = json.loads(z_new.read(new_work + label + "/GPU_backend.json"))
            assert "GPU_KERNEL_EXECUTED" in backend["openacc_probe"]
            row, geometry, _ = replay(
                z_new, new_work, label, geometry, dict(new_cfg, charge_e=-1), sig_new, new_settings, resumed_job, pt
            )
            contcar_bytes = z_new.read(new_work + label + "/CONTCAR")
            xml_bytes = z_new.read(new_work + label + "/vasprun.xml")
            all_stages.append((idx, resumed_job, row, contcar_bytes, xml_bytes))

    # 3. Full trajectory & vacancy analysis across chunks 01..16
    detailed = []
    prev_e = None
    for idx, job_id, row, contcar_bytes, xml_bytes in all_stages:
        atoms = read(io.StringIO(contcar_bytes.decode()), format="vasp")
        rk = rank(contcar_bytes, reference_atoms)
        top1, top2 = rk["ranked_sites"][0], rk["ranked_sites"][1]
        motion, dist_from_center = find_mic(atoms.positions - center.positions, center.cell, pbc=True)
        signed_proj = float(np.sum(motion * direction))
        tree = ET.fromstring(xml_bytes)
        calcs = tree.findall("calculation")
        first_e0 = float(calcs[0].find("energy/i[@name='e_0_energy']").text)
        last_e0 = float(calcs[-1].find("energy/i[@name='e_0_energy']").text)
        forces = np.array([list(map(float, v.text.split())) for v in calcs[-1].findall("varray[@name='forces']/v")])
        fnorms = np.linalg.norm(forces, axis=1)
        top_force_atom = int(np.argmax(fnorms))
        top_disp_atom = int(np.argmax(dist_from_center))
        delta_e = None if prev_e is None else float(row["energy_eV"] - prev_e)
        prev_e = float(row["energy_eV"])
        detailed.append(dict(
            chunk_index=idx,
            label=row["label"],
            slurm_job=job_id,
            ionic_steps=row["ionic_steps"],
            first_step_e0_eV=first_e0,
            final_e0_eV=last_e0,
            energy_eV=row["energy_eV"],
            delta_energy_from_prev_chunk_eV=delta_e,
            force_eV_A=row["force_eV_A"],
            most_forced_atom_zero_based=top_force_atom,
            most_forced_species=atoms[top_force_atom].symbol,
            most_moved_from_center_atom_zero_based=top_disp_atom,
            most_moved_from_center_A=float(dist_from_center[top_disp_atom]),
            signed_projection_A=signed_proj,
            top1_vacancy_site=top1["site_zero_based"],
            top1_rms_A=top1["rms_A"],
            top1_max_A=top1["max_A"],
            top2_vacancy_site=top2["site_zero_based"],
            top2_rms_A=top2["rms_A"],
            RMS_gap_A=rk["RMS_gap_A"],
            metrics_agree=rk["metrics_agree"],
            geometric_matching_gate_passed=rk["geometric_matching_gate_passed"],
            CONTCAR_sha256=row["CONTCAR_sha256"],
            XML_sha256=row["XML_sha256"],
        ))

    last_vacancy = identify_vacancy(perfect_pmg, AseAtomsAdaptor.get_structure(geometry))
    # Also write extracted chunk_16 CONTCAR for inspection/continuation reference
    (NEW_DIR / f"{branch}_chunk16_CONTCAR").write_bytes(all_stages[-1][3])

    return dict(
        branch=branch,
        predecessor_job=prior_job,
        predecessor_archive_sha256=prior_receipt["sha256"],
        termination_job=resumed_job,
        termination_archive_sha256=new_receipt["sha256"],
        termination_archive_bytes=new_receipt["bytes"],
        slurm_termination_proof=timeout_lines[0],
        interrupted_call=new_state["current_call"],
        maximum_chunks_configured=new_cfg["maximum_chunks"],
        steps_per_chunk=new_cfg["steps_per_chunk"],
        force_limit_eV_A=new_cfg["force_limit_eV_A"],
        total_closed_chunks=len(detailed),
        total_energy_change_01_to_16_eV=float(detailed[-1]["energy_eV"] - detailed[0]["first_step_e0_eV"]),
        last_vacancy_identify_vacancy=last_vacancy,
        endpoint_force_gate_passed=detailed[-1]["force_eV_A"] <= new_cfg["force_limit_eV_A"],
        endpoint_geometric_gate_passed=detailed[-1]["geometric_matching_gate_passed"],
        scientific_admission=False,
        stages=detailed,
    )


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    reference_atoms = read(REF_PATH, format="vasp")
    perfect_pmg = Poscar.from_file(REF_PATH).structure
    branches = [
        audit_branch(499, 505, "negative_escape", 0, reference_atoms, perfect_pmg),
        audit_branch(498, 504, "positive_escape", 1, reference_atoms, perfect_pmg),
    ]
    report = dict(
        audit_date="2026-11-27",
        perfect_reference_sha256=sha(REF_PATH.read_bytes()),
        scientific_admission=False,
        scope="Raw audit of closed chunks 01-16 across jobs 498/499 and 504/505 on P40; both branches hit 48h walltime during relax_chunk_17 with forces above 0.0005 eV/A.",
        branches=branches,
    )
    out_path = NEW_DIR / "beta_P40_504_505_full_16chunk_audit_20261127.json"
    out_path.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    for b in branches:
        print(f"=== {b['branch']} (jobs {b['predecessor_job']} -> {b['termination_job']}) ===")
        print("  termination:", b["slurm_termination_proof"])
        print(f"  config: steps_per_chunk={b['steps_per_chunk']}, max_chunks={b['maximum_chunks_configured']}, force_gate={b['force_limit_eV_A']}")
        print(f"  total dE (chunk01_start -> chunk16_end): {b['total_energy_change_01_to_16_eV']:.6f} eV")
        for s in b["stages"]:
            de_str = f"{s['delta_energy_from_prev_chunk_eV']:+.6f}" if s["delta_energy_from_prev_chunk_eV"] is not None else "   init  "
            print(
                f"  {s['label']} (job {s['slurm_job']}): steps={s['ionic_steps']:2d} E={s['energy_eV']:.6f} ({de_str}) "
                f"Fmax={s['force_eV_A']:.6f} ({s['most_forced_species']}#{s['most_forced_atom_zero_based']}) "
                f"proj={s['signed_projection_A']:+.3f}A "
                f"vac={s['top1_vacancy_site']}/{s['top2_vacancy_site']} gap={s['RMS_gap_A']:.3f} maxd={s['top1_max_A']:.3f}"
            )


if __name__ == "__main__":
    main()
