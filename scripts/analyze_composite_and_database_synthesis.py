"""Comprehensive synthesis of 11 elastic tensors, 6 Li-contact reactions, 3D composite flip boundaries, and 28 Level-1 Slurm requests."""

from __future__ import annotations

import hashlib
import json
import sqlite3
import sys
from collections import Counter
from contextlib import closing
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
RETRO = ROOT.parent / "sei_retro_synthesis_review"
SOLVER_DIR = ROOT / "deployment/beta_directional_transport_v1"
for p in (ROOT, ROOT / "scripts", RETRO, SOLVER_DIR):
    if str(p) not in sys.path:
        sys.path.insert(0, str(p))

from evaluate_route_A_occlusion import redistribute_outlet
from network_solver import conductivity, solve_voltage
from sei import directional_young, vrh

DB_PATH = ROOT / "results/crystal_database_v1/sei_crystal_phases.sqlite"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def reconcile_28_level1_requests() -> dict:
    inv_path = ROOT / "results/sei_closure_inventory_after_oxalate_20261126.json"
    stale_check_path = ROOT / "results/sei_Level1_stale_completed_raw_checks_20261126.json"
    ag2s_sub_path = ROOT / "results/Ag2S_long_block_resume_GPU_submission.json"

    inv = json.loads(inv_path.read_text(encoding="utf-8"))
    stale_checks = {r["material"]: r for r in json.loads(stale_check_path.read_text(encoding="utf-8"))}
    ag2s_sub = json.loads(ag2s_sub_path.read_text(encoding="utf-8"))

    reconciled = []
    for item in inv["historical_requests"]:
        cid = item["crystal_id"]
        hist = item["historical_submission"]
        state = hist["state"] if hist else "UNKNOWN"
        if cid in {"COD:1509708", "COD:1509710", "COD:1544685"}:
            category = "historical_FAILED_superseded_by_active_Slurm_200330_long_block_resume"
            action = "Wait for Slurm array 200330 completion and audit raw 0.005 eV/A + 0.05 GPa parent gates."
            active_successor = ag2s_sub
        elif cid == "project_polymorph:beta_Li3N_ideal":
            chk = stale_checks["Li3N_project_polymorph_beta_Li3N_ideal"]
            category = "historical_COMPLETED_parent_stress_0p0520GPa_exceeded_gate_but_strict_parent_194841_already_admitted"
            action = "Do not admit job 195948; strict parent and native GPU Cij from job 194841 are already in calculation_record."
            active_successor = dict(accepted_strict_elastic_audit="results/beta_Li3N_native_GPU_raw_audit_v1/analysis.json", raw_check=chk)
        elif cid == "COD:1514087":
            chk = stale_checks["Li2O_COD_1514087"]
            category = "historical_COMPLETED_parent_stress_0p0571GPa_exceeded_0p05GPa_gate_no_final_static"
            action = "Near-equivalent secondary Li2O polymorph (primary COD:9009059 already has strict parent, Cij, and 23/80-atom NEB); resume variable-cell only if secondary COD lineage comparison is needed."
            active_successor = dict(raw_check=chk)
        elif cid == "COD:1010004":
            category = "historical_FAILED_exit_1_0_requires_spin_or_step_recovery_review"
            action = "Inspect Bi2O3 COD:1010004 failure mode before re-queuing after P0/P1 completion."
            active_successor = None
        elif state.startswith("CANCELLED"):
            category = "historical_CANCELLED_by_scheduler_drain_not_yet_rerun"
            action = "Keep marked as unexecuted Level-1 candidate; prioritize P0/P1 phases before re-submitting P2 cohorts."
            active_successor = None
        else:
            category = f"unclassified_{state}"
            action = "Manual review required."
            active_successor = None

        reconciled.append(dict(
            crystal_id=cid,
            formula=item["formula"],
            level=item["level"],
            historical_submission=hist,
            reconciled_category=category,
            recommended_action=action,
            successor_evidence=active_successor,
        ))

    counts = dict(Counter(r["reconciled_category"] for r in reconciled))
    assert len(reconciled) == 28
    out = dict(
        reconciled_date="2026-11-27",
        source_inventory_sha256=sha(inv_path),
        stale_completed_raw_checks_sha256=sha(stale_check_path),
        ag2s_resume_submission_sha256=sha(ag2s_sub_path),
        total_reconciled=len(reconciled),
        category_counts=counts,
        records=reconciled,
    )
    (ROOT / "results/level1_28_requests_reconciled_ledger_20261127.json").write_text(
        json.dumps(out, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )
    return out


def analyze_all_11_elastic_tensors() -> list[dict]:
    rows = []
    with closing(sqlite3.connect(DB_PATH.as_uri() + "?mode=ro", uri=True)) as db:
        cij_records = db.execute(
            """SELECT c.id, c.single_phase_id, sp.formula, sp.spacegroup_number, o.value_json, o.quality_scope, c.source_audit_path
               FROM property_observation o
               JOIN calculation_record c ON o.calculation_id = c.id
               LEFT JOIN single_phase sp ON c.single_phase_id = sp.id
               WHERE o.quantity = 'Cij'
               ORDER BY sp.formula, c.single_phase_id"""
        ).fetchall()
    for cid, pid, formula, sg, val_json, scope, audit_path in cij_records:
        c_raw = np.asarray(json.loads(val_json), dtype=float)
        max_recip_asym = float(np.abs(c_raw - c_raw.T).max())
        c_mat = 0.5 * (c_raw + c_raw.T)
        mod = vrh(c_mat)
        e_100 = directional_young(c_mat, [1, 0, 0])
        e_010 = directional_young(c_mat, [0, 1, 0])
        e_001 = directional_young(c_mat, [0, 0, 1])
        e_110 = directional_young(c_mat, [1, 1, 0])
        e_111 = directional_young(c_mat, [1, 1, 1])
        # Ranganathan-Ostoja-Starzewski Universal Elastic Anisotropy Index A^U >= 0
        a_univ = float(5.0 * (mod["G_voigt_GPa"] / mod["G_reuss_GPa"]) + (mod["B_voigt_GPa"] / mod["B_reuss_GPa"]) - 6.0)
        rows.append(dict(
            calculation_id=cid,
            phase_id=pid,
            formula=formula,
            spacegroup_number=sg,
            quality_scope=scope,
            source_audit=audit_path,
            E_VRH_GPa=mod["E_GPa"],
            B_VRH_GPa=mod["B_GPa"],
            G_VRH_GPa=mod["G_GPa"],
            B_over_G=mod["B_over_G"],
            poisson=mod["poisson"],
            min_stiffness_eigenvalue_GPa=mod["min_stiffness_eigenvalue_GPa"],
            raw_reciprocity_asymmetry_GPa=max_recip_asym,
            universal_anisotropy_AU=a_univ,
            E_100_GPa=e_100,
            E_010_GPa=e_010,
            E_001_GPa=e_001,
            E_110_GPa=e_110,
            E_111_GPa=e_111,
            passes_100GPa_VRH=mod["E_GPa"] >= 100.0,
            passes_100GPa_along_001=e_001 >= 100.0,
            passes_100GPa_along_111=e_111 >= 100.0,
        ))
    return rows


def compute_composite_flip_boundaries() -> dict:
    """Solve exact critical outer_sigma and beta_sigma flip boundaries for ASR = 10.0 ohm cm^2 using Brent's root finder."""
    from scipy.optimize import brentq

    manifest = json.loads((SOLVER_DIR / "manifest.json").read_bytes())
    cond = manifest["conditions"]
    budget = cond["film_budget_ohm_cm2"]  # 10.0 ohm cm^2
    grid = 32  # verified <0.8% from 48 grid, cross-checked at 48 on critical outer roots

    def eval_asr(inner_mask_8, g, beta_sig, outer_sig, lif_sig=1e-9):
        refined = inner_mask_8.repeat(g // 8, 0).repeat(g // 8, 1).repeat(g // 8, 2)
        dz_cm = cond["inner_nm"] * 1e-7 / g
        outer_planes = round(cond["outer_nm"] * 1e-7 / dz_cm)
        film = np.concatenate((refined, np.full((outer_planes, g, g), 2)))
        phase_sigma = np.array([lif_sig, beta_sig, outer_sig])
        sigma_eff = conductivity(
            phase_sigma[film], 0, phase=film, voxel_cm=dz_cm, return_flux=False,
            terminal_asr=(0.1 * (refined[0] == 1), 0), interface_pairs_asr={(1, 2): 0.1},
            linear_solver=solve_voltage,
        )
        return float(film.shape[0] * dz_cm / sigma_eff + cond["assumed_sum_contact_ASR_ohm_cm2"])

    boundaries = []
    for mask_name in ("columns.npz", "in_plane_ribbons.npz"):
        with np.load(SOLVER_DIR / mask_name, allow_pickle=False) as arc:
            base = arc["phase_index_zyx"]
        for count in (0, 2, 4):
            occ_frac = count / 8.0
            inner = redistribute_outlet(base, count)
            log_crit_outer = brentq(
                lambda x: eval_asr(inner, grid, 2.085e-4, 10.0 ** x) - budget,
                math.log10(3.0e-7),
                math.log10(1.5e-5),
                xtol=1e-3,
            )
            crit_outer_32 = 10.0 ** log_crit_outer
            asr_check_48 = eval_asr(inner, 48, 2.085e-4, crit_outer_32)

            asr_high_beta = eval_asr(inner, grid, 5.0e-3, 2.0e-6)
            if asr_high_beta < budget:
                log_crit_beta = brentq(
                    lambda x: eval_asr(inner, grid, 10.0 ** x, 2.0e-6) - budget,
                    math.log10(5.0e-6),
                    math.log10(5.0e-3),
                    xtol=1e-3,
                )
                crit_beta_at_2e6 = 10.0 ** log_crit_beta
            else:
                crit_beta_at_2e6 = None

            boundaries.append(dict(
                topology=Path(mask_name).stem,
                outlet_occlusion_fraction=occ_frac,
                connected_outlet_area_fraction=(8 - count) / 64.0,
                critical_outer_wet_sigma_S_cm_at_baseline_beta=crit_outer_32,
                ASR_at_48grid_with_critical_outer_ohm_cm2=asr_check_48,
                ASR_at_outer_2e6_beta_5e3_ohm_cm2=asr_high_beta,
                critical_beta_sigma_S_cm_at_outer_2e6=crit_beta_at_2e6,
            ))
    return dict(grid_solver=grid, cross_checked_grid=48, ASR_budget_ohm_cm2=budget, flip_boundaries=boundaries)


import math


def main():
    ledger = reconcile_28_level1_requests()
    elastic_rows = analyze_all_11_elastic_tensors()
    flip = compute_composite_flip_boundaries()

    cand_ev = json.loads((ROOT / "results/sei_carbonate_candidate_evidence_20261125.json").read_bytes())
    mixed_load = json.loads((ROOT / "results/sei_texture_mixed_loading_20261126.json").read_bytes())
    pvol = json.loads((ROOT / "results/Li_contact_product_volume_v1.json").read_bytes())

    # Evaluate hard gates on the 4 candidates x 2 textures x 2 outer_sigma x 4 leakage scenarios
    candidate_screening = []
    for c in cand_ev["candidates"]:
        for tex, mech in c["mechanics"].items():
            e_gate = mech["E_z_GPa"] >= 100.0
            leak_intact = c["max_sampled_leakage_A_cm2"]["intact"] <= 1.0e-5
            leak_blind = c["max_sampled_leakage_A_cm2"]["blind_residue_above_beta"] <= 1.0e-5
            leak_through = (
                c["max_sampled_leakage_A_cm2"]["through_residue_above_beta"] <= 1.0e-5
                and c["max_sampled_leakage_A_cm2"]["through_residue_above_LiF"] <= 1.0e-5
            )
            sig_req_2e6 = next(
                r["beta_sigma_threshold_S_cm"] for r in c["ionic_treatments"]
                if r["inner_grid"] == 64 and r["outer_sigma_S_cm"] == 2e-6
            )
            sig_req_1e6 = next(
                r["beta_sigma_threshold_S_cm"] for r in c["ionic_treatments"]
                if r["inner_grid"] == 64 and r["outer_sigma_S_cm"] == 1e-6
            )
            candidate_screening.append(dict(
                candidate=c["candidate"],
                phase_fractions_LiF_beta_Li2CO3=c["phase_fractions"],
                LiF_texture=tex,
                E_z_GPa=mech["E_z_GPa"],
                passes_100GPa_stiffness_gate=e_gate,
                beta_principal_tension_p95_GPa_at_1GPa_load=mech["principal_tension_p95_GPa"],
                beta_shear_xz_p95_GPa_at_1GPa_load=mech["shear_xz_abs_p95_GPa"],
                passes_leakage_if_intact_or_blind_metal=leak_intact and leak_blind,
                passes_leakage_if_through_metal_residue=leak_through,
                required_beta_sigma_at_outer_2e6_S_cm=sig_req_2e6,
                required_beta_sigma_at_outer_1e6_S_cm=sig_req_1e6,
            ))

    synthesis = dict(
        generated_date="2026-11-27",
        level1_28_reconciliation_summary=ledger["category_counts"],
        elastic_anisotropy_and_directional_table=elastic_rows,
        composite_ASR_flip_boundaries=flip,
        binary_and_ternary_hard_gate_screening=candidate_screening,
        mixed_tension_shear_crossover_summary=mixed_load,
        li_contact_reduction_volume_and_percolation_risk=[
            dict(
                calculation_id=r["calculation_id"],
                reaction=r["reaction"],
                dE_0K_eV=r["selected_reaction_energy_eV"],
                solid_volume_expansion_ratio=r["retained_product_volume_over_parent_solid_volume"],
                product_fractions_within_converted_zone=r["product_volume_fractions_within_converted_solid"],
                exceeds_3D_random_percolation_threshold_16volpct_if_contiguous=(
                    r["product_volume_fractions_within_converted_solid"].get("Ag", 0.0) >= 0.16
                    or r["product_volume_fractions_within_converted_solid"].get("Li3P", 0.0) >= 0.16
                ),
                max_initial_parent_fraction_under_5volpct_Li2O_cap=r["maximum_initial_parent_fraction_for_oxide_cap_fixed_80nm"],
            )
            for r in pvol["reactions"]
        ],
    )
    out_path = ROOT / "results/composite_multiphysics_synthesis_20261127.json"
    out_path.write_text(json.dumps(synthesis, indent=2, allow_nan=False) + "\n", encoding="utf-8")

    print("=== 28 LEVEL-1 REQUESTS RECONCILED ===")
    for k, v in ledger["category_counts"].items():
        print(f"  {v:2d}x {k}")

    print("\n=== ELASTIC DIRECTIONAL SUMMARY (11 RECORDS) ===")
    for r in elastic_rows:
        print(f"  {r['formula']:8s} ({r['phase_id']:32s}): E_VRH={r['E_VRH_GPa']:6.2f}, E[001]={r['E_001_GPa']:6.2f}, E[111]={r['E_111_GPa']:6.2f} GPa, B/G={r['B_over_G']:.3f}, A^U={r['universal_anisotropy_AU']:.3f}")

    print("\n=== COMPOSITE ASR=10 OHM*CM2 FLIP BOUNDARIES ===")
    for b in flip["flip_boundaries"]:
        cb = f"{b['critical_beta_sigma_S_cm_at_outer_2e6']:.3e}" if b["critical_beta_sigma_S_cm_at_outer_2e6"] else "INFEASIBLE"
        print(f"  {b['topology']:16s} occ={b['outlet_occlusion_fraction']*100:4.1f}% (outlet={b['connected_outlet_area_fraction']*100:5.2f}%): crit_outer_sigma={b['critical_outer_wet_sigma_S_cm_at_baseline_beta']:.3e} S/cm | crit_beta_sigma(@2e-6)={cb}")


if __name__ == "__main__":
    main()
