"""Wave 3 on 3x Tesla V100 GPUs:
  - Shard 0 (cuda:0): 64^3 (983,040 DOFs) 3D Interfacial Debonding, Peel/Shear Traction & Griffith Critical Cycling Strain Atlas
  - Shard 1 (cuda:1): 48^3 Dense Ternary (f_beta x f_sheath) Co-Design Pareto Surface (SG31-Li3PO4 HF-shield vs LiNO3 co-product Li2O)
  - Shard 2 (cuda:2): 1,000-Model 3D FVM Global Sensitivity & Experimental EIS Calibration Inversion Atlas (48^3)
"""

from __future__ import annotations

import argparse
import json
import math
import multiprocessing as mp
import time
from pathlib import Path

import numpy as np
try:
    import torch
except ImportError:
    torch = None

from gpu_3d_composite_multiphysics import (
    homogenize_elasticity_3d_torch,
    solve_conduction_3d_torch,
)
from run_v100_3gpu_composite_atlas import (
    evaluate_film_transport_and_mechanics,
    verify_gpu_parity,
)
from run_v100_wave2_nextgen_blueprints import build_nextgen_topology


def build_coreshell_hourglass(n: int, f_beta: float, f_sheath: float, occ: float) -> np.ndarray:
    mask = build_nextgen_topology("hourglass_dual_flared_4x4", n, f_beta, occ)
    if f_sheath > 0.0:
        _, y, x = np.indices((n, n, n), dtype=np.float64)
        yn, xn = (y + 0.5) / n, (x + 0.5) / n
        gy = np.minimum(np.abs((yn * 4) % 1.0 - 0.5), 0.5)
        gx = np.minimum(np.abs((xn * 4) % 1.0 - 0.5), 0.5)
        d2_4x4 = gx ** 2 + gy ** 2
        lif_idx = np.flatnonzero(mask == 0)
        n_sheath = min(len(lif_idx), int(round(f_sheath * (n ** 3))))
        sheath_order = lif_idx[np.argsort(d2_4x4.ravel()[lif_idx])]
        mask.ravel()[sheath_order[:n_sheath]] = 2
    return mask


def wave3_shard_0(inputs: dict, out_dir: Path) -> None:
    """GPU 0: 64^3 (983k DOFs) 3D Interfacial Peel/Shear Debonding & Critical Cycling Strain Atlas."""
    device = "cuda:0"
    t0 = time.time()
    parity = verify_gpu_parity(inputs, device)
    ph = inputs["phases"]

    loads = [
        np.array([0.0, 0.0, -1.0, 0.0, 0.0, 0.0]),     # Case A: 1 GPa normal plating compression
        np.array([1.0, 1.0, 0.0, 0.0, 0.0, 0.0]),      # Case B: 1 GPa biaxial anode breathing tension
        np.array([0.3, 0.3, -0.5, 0.0, 0.25, 0.0]),    # Case C: Combined mound stretch + tip compression + shear
    ]
    load_names = [
        "plating_compression_1GPa",
        "biaxial_breathing_tension_1GPa",
        "combined_mound_compression_stretch_shear",
    ]

    blueprints = [
        ("standard_pillars_8_LiF111", "standard_pillars_8", 0.0, "LiF_111"),
        ("fine_pillars_4x4_LiF111", "fine_pillars_4x4", 0.0, "LiF_111"),
        ("flared_funnel_8_LiF111", "flared_funnel_8", 0.0, "LiF_111"),
        ("fine_flared_4x4_LiF111", "fine_flared_4x4", 0.0, "LiF_111"),
        ("hourglass_dual_flared_4x4_LiF111", "hourglass_dual_flared_4x4", 0.0, "LiF_111"),
        ("hourglass_dual_flared_4x4_LiF_VRH", "hourglass_dual_flared_4x4", 0.0, "LiF_VRH"),
        ("hourglass_dual_flared_4x4_LiF_001", "hourglass_dual_flared_4x4", 0.0, "LiF_001"),
        ("hourglass_coreshell_SG31_6p25_LiF111", "hourglass_dual_flared_4x4", 0.0625, "LiF_111_SG31"),
    ]

    n = 64
    a0_m = 5.0e-9  # 5 nm half-flaw (10 nm interfacial defect in 80 nm SEI)
    rows = []

    for label, topo, f_sheath, mat_mode in blueprints:
        if f_sheath > 0.0:
            mask = build_coreshell_hourglass(n, 0.125, f_sheath, 0.25)
            tensors = np.array([
                ph["LiF"]["Cij_111_oriented_GPa"],
                ph["beta_Li3N"]["Cij_GPa"],
                ph["SG31_Li3PO4"]["Cij_VRH_isotropic_GPa"],
            ], dtype=np.float64)
        else:
            mask = build_nextgen_topology(topo, n, 0.125, 0.25)
            lif_key = {
                "LiF_111": "Cij_111_oriented_GPa",
                "LiF_VRH": "Cij_VRH_isotropic_GPa",
                "LiF_001": "Cij_GPa",
            }[mat_mode]
            tensors = np.array([ph["LiF"][lif_key], ph["beta_Li3N"]["Cij_GPa"]], dtype=np.float64)

        mech = homogenize_elasticity_3d_torch(
            mask, tensors, macroscopic_stresses_np=loads, include_interfacial_tractions=True, device=device
        )
        c_eff = np.asarray(mech["Cij_GPa"], dtype=np.float64)
        eps_biax_1gpa = float(np.linalg.solve(c_eff, loads[1])[0])  # in-plane strain at 1 GPa biaxial stress

        # Worst heterophase pair p95 mixed-mode traction under 1 GPa biaxial breathing
        biax_pairs = mech["load_cases"][1]["interfacial_debonding"]["heterophase_pairs"]
        worst_pair_key = max(biax_pairs, key=lambda k: biax_pairs[k]["mixed_mode_traction_p95_GPa"])
        t_mix_1gpa = biax_pairs[worst_pair_key]["mixed_mode_traction_p95_GPa"]  # GPa
        t_peel_1gpa = biax_pairs[worst_pair_key]["peel_tension_p95_GPa"]

        # Effective interfacial modulus E_bar ~ harmonic mean of lateral moduli (~125 GPa)
        e_int_pa = 125.0e9
        crit_strains = {}
        for w_label, w_sep in (("Wsep_0p632_J_m2_LiF_bound", 0.632), ("Wsep_1p224_J_m2_betaLi3N_bound", 1.224)):
            sigma_crit_gpa = math.sqrt(w_sep * e_int_pa / (math.pi * a0_m)) * 1.0e-9
            eps_crit = eps_biax_1gpa * (sigma_crit_gpa / max(t_mix_1gpa, 1.0e-12))
            crit_strains[w_label] = dict(
                critical_mixed_traction_GPa=sigma_crit_gpa,
                critical_biaxial_strain_pct=100.0 * eps_crit,
            )

        named_cases = {
            name: lc for name, lc in zip(load_names, mech["load_cases"], strict=True)
        }
        rows.append(dict(
            blueprint=label,
            grid=n,
            E_xyz_GPa=mech["E_xyz_GPa"],
            G_yz_xz_xy_GPa=mech["G_yz_xz_xy_GPa"],
            biaxial_strain_at_1GPa_pct=100.0 * eps_biax_1gpa,
            governing_heterophase_pair_in_breathing=worst_pair_key,
            biaxial_peel_p95_GPa_at_1GPa=t_peel_1gpa,
            biaxial_mixed_traction_p95_GPa_at_1GPa=t_mix_1gpa,
            griffith_debonding_limits_a0_5nm=crit_strains,
            load_cases=named_cases,
        ))

    out = dict(wave=3, shard=0, gpu=parity, elapsed_sec=time.time() - t0, count=len(rows), results=rows)
    (out_dir / "wave3_shard0_debonding_64cube.json").write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")


def wave3_shard_1(inputs: dict, out_dir: Path) -> None:
    """GPU 1: 48^3 Dense Ternary (f_beta x f_sheath) Co-Design Pareto Surface (SG31-Li3PO4 vs Li2O co-product)."""
    device = "cuda:1"
    t0 = time.time()
    parity = verify_gpu_parity(inputs, device)
    ph = inputs["phases"]
    n = 48

    sheath_catalog = {
        "SG31_Li3PO4": (1.0e-8, ph["SG31_Li3PO4"]["Cij_VRH_isotropic_GPa"]),
        "Li2O_80atom_cV1e4": (3.2e-5, ph["Li2O"]["Cij_VRH_isotropic_GPa"]),
    }

    rows = []
    for sheath_name, (sheath_sig, sheath_cij) in sheath_catalog.items():
        tensors = np.array([
            ph["LiF"]["Cij_111_oriented_GPa"],
            ph["beta_Li3N"]["Cij_GPa"],
            sheath_cij,
        ], dtype=np.float64)
        for f_beta in (0.08, 0.10, 0.125, 0.15, 0.175):
            for f_sheath in (0.0, 0.04, 0.0625, 0.09, 0.125):
                mask = build_coreshell_hourglass(n, f_beta, f_sheath, 0.25)
                use_tensors = tensors[:2] if f_sheath == 0.0 else tensors
                use_sigmas = [1.0e-9, 2.085e-4] if f_sheath == 0.0 else [1.0e-9, 2.085e-4, sheath_sig]
                res = evaluate_film_transport_and_mechanics(mask, use_sigmas, use_tensors, device)
                rows.append(dict(
                    sheath_phase=sheath_name,
                    target_beta_fraction=f_beta,
                    target_sheath_fraction=f_sheath,
                    actual_fractions=[float((mask == i).mean()) for i in range(len(use_sigmas))],
                    Li2O_to_Li3N_volume_ratio=(f_sheath / f_beta) if sheath_name.startswith("Li2O") else None,
                    metrics_48cube_occ25pct=res,
                ))

    out = dict(wave=3, shard=1, gpu=parity, elapsed_sec=time.time() - t0, count=len(rows), results=rows)
    (out_dir / "wave3_shard1_ternary_pareto_48cube.json").write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")


def wave3_shard_2(inputs: dict, out_dir: Path) -> None:
    """GPU 2: 1,000-Model 3D FVM Global Sensitivity & Experimental EIS Calibration Inversion Atlas (48^3)."""
    device = "cuda:2"
    t0 = time.time()
    parity = verify_gpu_parity(inputs, device)
    n = 48
    dz_cm = 80.0 * 1.0e-7 / n

    occ_grid = (0.0, 0.15, 0.25, 0.35, 0.50)
    out_grid = (5.0e-7, 1.0e-6, 1.5e-6, 2.0e-6, 4.0e-6)
    beta_grid = (2.0e-5, 5.0e-5, 1.0e-4, 2.085e-4, 5.0e-4)
    rint_grid = (0.02, 0.10, 0.25, 0.50)

    atlas_by_topo = {}
    for topo in ("standard_pillars_8", "hourglass_dual_flared_4x4"):
        records = []
        for occ in occ_grid:
            mask = build_nextgen_topology(topo, n, 0.125, occ)
            film = np.concatenate((mask, np.full((12, n, n), 2, dtype=np.int64)), axis=0)
            for out_s in out_grid:
                for beta_s in beta_grid:
                    for r_int in rint_grid:
                        s_arr = np.array([1.0e-9, beta_s, out_s], dtype=np.float64)
                        eff_s, inlet, _ = solve_conduction_3d_torch(
                            s_arr[film], 0, phase_np=film, voxel_cm=dz_cm,
                            terminal_asr=(r_int * (mask[0] == 1), 0.0),
                            interface_pairs_asr={(1, 2): r_int},
                            device=device, return_flux=True,
                        )
                        asr = float(film.shape[0] * dz_cm / eff_s + 2.0)
                        records.append(dict(
                            occ=occ,
                            sigma_outer_S_cm=out_s,
                            sigma_beta_S_cm=beta_s,
                            r_int_ohm_cm2=r_int,
                            ASR_ohm_cm2=asr,
                            passes_10ohm_cm2=asr <= 10.0,
                            Li_pk_mean=float(inlet.max() / inlet.mean()),
                        ))

        # Variance-based main-effect decomposition (1st-order Sobol / ANOVA share on ASR)
        all_asr = np.array([r["ASR_ohm_cm2"] for r in records], dtype=np.float64)
        total_var = float(np.var(all_asr))
        main_effects = {}
        for key, vals in (
            ("occ", occ_grid),
            ("sigma_outer_S_cm", out_grid),
            ("sigma_beta_S_cm", beta_grid),
            ("r_int_ohm_cm2", rint_grid),
        ):
            cond_means = [np.mean([r["ASR_ohm_cm2"] for r in records if r[key] == v]) for v in vals]
            main_effects[key] = float(np.var(cond_means) / total_var)

        atlas_by_topo[topo] = dict(
            model_count=len(records),
            pass_10ohm_rate=float(np.mean(all_asr <= 10.0)),
            ASR_quantiles_p05_p50_p95=[float(np.quantile(all_asr, q)) for q in (0.05, 0.50, 0.95)],
            first_order_variance_share=main_effects,
            records=records,
        )

    out = dict(wave=3, shard=2, gpu=parity, elapsed_sec=time.time() - t0, topologies=atlas_by_topo)
    (out_dir / "wave3_shard2_experimental_calibration_atlas.json").write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--inputs", type=Path, required=True)
    parser.add_argument("--out-dir", type=Path, required=True)
    args = parser.parse_args()

    args.out_dir.mkdir(parents=True, exist_ok=True)
    inputs = json.loads(args.inputs.read_bytes())
    ctx = mp.get_context("spawn")
    procs = [
        ctx.Process(target=fn, args=(inputs, args.out_dir))
        for fn in (wave3_shard_0, wave3_shard_1, wave3_shard_2)
    ]
    for p in procs:
        p.start()
    for p in procs:
        p.join()
        if p.exitcode != 0:
            raise RuntimeError(f"Wave 3 V100 worker failed with exit code {p.exitcode}")
    print("All 3 Wave-3 V100 shards completed successfully.")


if __name__ == "__main__":
    main()
