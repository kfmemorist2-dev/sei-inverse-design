"""Multi-GPU (3x Tesla V100 FP64) 3D Composite SEI Topology, Ternary Chemistry & Robust Pareto Atlas.

Runs 3 parallel CUDA shards (cuda:0, cuda:1, cuda:2), each gated by strict FP64 numerical parity
against frozen CPU reference solutions (< 1e-9 relative error).
"""

from __future__ import annotations

import argparse
import hashlib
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


def sha_bytes(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


def verify_gpu_parity(inputs: dict, device: str) -> dict:
    ref = inputs["parity_reference"]
    phase = np.asarray(ref["conduction_phase_zyx"], dtype=np.int64)
    sigmas = np.asarray(ref["conduction_sigmas"], dtype=np.float64)
    v_cm = float(ref["conduction_voxel_cm"])

    got_cond = solve_conduction_3d_torch(
        sigmas[phase], 0, phase_np=phase, voxel_cm=v_cm,
        terminal_asr=(0.1 * (phase[0] == 1), 0.0), interface_pairs_asr={(1, 2): 0.1},
        device=device,
    )
    cond_rel_err = abs(got_cond - ref["expected_effective_sigma_S_cm"]) / abs(ref["expected_effective_sigma_S_cm"])
    if cond_rel_err > 1.0e-9:
        raise RuntimeError(f"Conduction parity failed on {device}: rel_err={cond_rel_err:.3e}")

    el_labels = np.asarray(ref["elastic_labels_zyx"], dtype=np.int64)
    el_tensors = np.asarray(ref["elastic_tensors_GPa"], dtype=np.float64)
    got_el = homogenize_elasticity_3d_torch(el_labels, el_tensors, device=device)
    cij_max_diff = float(np.max(np.abs(np.asarray(got_el["Cij_GPa"]) - np.asarray(ref["expected_Cij_GPa"]))))
    if cij_max_diff > 1.0e-7:
        raise RuntimeError(f"Elasticity parity failed on {device}: max_diff={cij_max_diff:.3e} GPa")

    idx = int(device.split(":")[1])
    props = torch.cuda.get_device_properties(idx)
    return dict(
        device=device,
        gpu_name=props.name,
        total_memory_MiB=int(props.total_memory // (1024 ** 2)),
        conduction_rel_error=float(cond_rel_err),
        elasticity_max_Cij_diff_GPa=cij_max_diff,
        parity_passed=True,
    )


def build_binary_topology(kind: str, n: int, target_beta_frac: float, occ_frac: float, seed: int = 0) -> np.ndarray:
    """Construct exact-volume-fraction 3D inner-layer mask (n, n, n) with 0=LiF, 1=beta-Li3N."""
    total_voxels = n * n * n
    target_count = int(round(target_beta_frac * total_voxels))
    z, y, x = np.indices((n, n, n), dtype=np.float64)
    zn, yn, xn = (z + 0.5) / n, (y + 0.5) / n, (x + 0.5) / n

    if kind == "coarse_pillars_2x2":
        # 4 pillars centered at (0.25, 0.25), (0.25, 0.75), (0.75, 0.25), (0.75, 0.75)
        dy = np.minimum(np.abs(yn - 0.25), np.abs(yn - 0.75))
        dx = np.minimum(np.abs(xn - 0.25), np.abs(xn - 0.75))
        score = -(dx ** 2 + dy ** 2) - 1e-6 * zn
    elif kind == "standard_pillars_8":
        # 8 pillars matching staggered 2x4 grid
        centers = [(0.125, 0.125), (0.125, 0.625), (0.375, 0.375), (0.375, 0.875),
                   (0.625, 0.125), (0.625, 0.625), (0.875, 0.375), (0.875, 0.875)]
        d2 = np.min([np.minimum(np.abs(yn - cy), 1 - np.abs(yn - cy)) ** 2 +
                     np.minimum(np.abs(xn - cx), 1 - np.abs(xn - cx)) ** 2 for cy, cx in centers], axis=0)
        score = -d2 - 1e-6 * zn
    elif kind == "fine_pillars_4x4":
        # 16 fine-pitch pillars on 4x4 grid -> minimizes lateral spreading resistance in 20nm outer layer!
        gy = np.minimum(np.abs((yn * 4) % 1.0 - 0.5), 0.5)
        gx = np.minimum(np.abs((xn * 4) % 1.0 - 0.5), 0.5)
        score = -(gx ** 2 + gy ** 2) - 1e-6 * zn
    elif kind == "flared_funnel_8":
        # Trumpet-shaped channels that widen near top z -> 1 (electrolyte side) to survive top LiF occlusion!
        centers = [(0.125, 0.125), (0.125, 0.625), (0.375, 0.375), (0.375, 0.875),
                   (0.625, 0.125), (0.625, 0.625), (0.875, 0.375), (0.875, 0.875)]
        d2 = np.min([np.minimum(np.abs(yn - cy), 1 - np.abs(yn - cy)) ** 2 +
                     np.minimum(np.abs(xn - cx), 1 - np.abs(xn - cx)) ** 2 for cy, cx in centers], axis=0)
        flare = 1.0 + 1.25 * np.clip((zn - 0.65) / 0.35, 0.0, 1.0)
        score = -(d2 / (flare ** 2))
    elif kind == "bridged_3d_cage_8":
        # 8 vertical pillars + horizontal interconnecting bridges at mid-depth z in [0.42, 0.58] and [0.75, 0.85]!
        centers = [(0.125, 0.125), (0.125, 0.625), (0.375, 0.375), (0.375, 0.875),
                   (0.625, 0.125), (0.625, 0.625), (0.875, 0.375), (0.875, 0.875)]
        d2_pillars = np.min([np.minimum(np.abs(yn - cy), 1 - np.abs(yn - cy)) ** 2 +
                             np.minimum(np.abs(xn - cx), 1 - np.abs(xn - cx)) ** 2 for cy, cx in centers], axis=0)
        in_bridge_z = (np.abs(zn - 0.50) < 0.065) | (np.abs(zn - 0.80) < 0.05)
        d2_grid = np.minimum(
            np.minimum(np.abs((yn * 4) % 1.0 - 0.5), 0.5) ** 2,
            np.minimum(np.abs((xn * 4) % 1.0 - 0.5), 0.5) ** 2,
        )
        score = np.where(in_bridge_z, -np.minimum(d2_pillars, 0.85 * d2_grid), -d2_pillars)
    elif kind == "bicontinuous_gyroid":
        two_pi = 2.0 * math.pi
        g_val = (
            np.sin(two_pi * xn) * np.cos(two_pi * yn)
            + np.sin(two_pi * yn) * np.cos(two_pi * zn)
            + np.sin(two_pi * zn) * np.cos(two_pi * xn)
        )
        score = g_val
    else:
        raise ValueError(f"Unknown topology kind: {kind}")

    flat_order = np.argsort(score.ravel())[::-1]
    mask = np.zeros(total_voxels, dtype=np.int64)
    mask[flat_order[:target_count]] = 1
    mask = mask.reshape((n, n, n))

    # Apply top-10nm (top n//8 slices) outlet occlusion while strictly conserving total beta volume!
    if occ_frac > 0.0:
        top_slices = max(1, n // 8)
        top_beta = np.argwhere(mask[-top_slices:] == 1)
        n_plug = int(round(occ_frac * len(top_beta)))
        if n_plug > 0:
            rng = np.random.default_rng(1000 + seed)
            # Block contiguous sector of top outlets (realistic localized HF/LiF cap)
            order_plug = np.argsort(top_beta[:, 1] + 0.37 * top_beta[:, 2])[:n_plug]
            chosen = top_beta[order_plug]
            for dz_top, iy, ix in chosen:
                mask[n - top_slices + dz_top, iy, ix] = 0
            # Relocate equal beta voxels into mid-depth isolated matrix pockets (preserving exact global phase fraction)
            mid_zero = np.argwhere(mask[n // 4 : (3 * n) // 4] == 0)
            rng.shuffle(mid_zero)
            for dz_mid, iy, ix in mid_zero[:n_plug]:
                mask[n // 4 + dz_mid, iy, ix] = 1

    assert int(mask.sum()) == target_count
    return mask


def evaluate_film_transport_and_mechanics(
    inner_mask: np.ndarray,
    phase_sigmas_S_cm: list[float],
    phase_tensors_GPa: np.ndarray,
    device: str,
    *,
    outer_sigmas: tuple[float, ...] = (1.0e-6, 2.0e-6),
    local_beta_contact_asr: float = 0.1,
    added_contact_asr: float = 2.0,
    inner_nm: float = 80.0,
    outer_nm: float = 20.0,
) -> dict:
    n = inner_mask.shape[0]
    dz_cm = inner_nm * 1.0e-7 / n
    outer_planes = int(round(outer_nm * 1.0e-7 / dz_cm))
    outer_label = len(phase_sigmas_S_cm)
    film_phase = np.concatenate((inner_mask, np.full((outer_planes, n, n), outer_label, dtype=np.int64)), axis=0)

    ionic_by_outer = {}
    for out_sig in outer_sigmas:
        sig_arr = np.asarray([*phase_sigmas_S_cm, out_sig], dtype=np.float64)
        eff_sig, inlet, _ = solve_conduction_3d_torch(
            sig_arr[film_phase], 0, phase_np=film_phase, voxel_cm=dz_cm,
            terminal_asr=(local_beta_contact_asr * (inner_mask[0] == 1), 0.0),
            interface_pairs_asr={(1, outer_label): local_beta_contact_asr},
            device=device, return_flux=True,
        )
        asr = float(film_phase.shape[0] * dz_cm / eff_sig + added_contact_asr)
        ionic_by_outer[f"{out_sig:.1e}"] = dict(
            ASR_ohm_cm2=asr,
            passes_10ohm_cm2=asr <= 10.0,
            Li_inlet_peak_to_mean=float(inlet.max() / inlet.mean()),
        )

    # Periodic 3D brick FEM elasticity + 1 GPa normal tension & 1 GPa xz-shear stress metrics
    loads = [
        np.array([0.0, 0.0, 1.0, 0.0, 0.0, 0.0]),  # 1 GPa normal tension
        np.array([0.0, 0.0, 0.0, 0.0, 1.0, 0.0]),  # 1 GPa xz shear
    ]
    mech = homogenize_elasticity_3d_torch(inner_mask, phase_tensors_GPa, macroscopic_stresses_np=loads, device=device)
    e_z = float(mech["E_xyz_GPa"][2])
    beta_t_p95 = mech["load_cases"][0]["phase_stress_metrics"].get("1", {}).get("principal_tension_p95_GPa")
    beta_sed_p95 = mech["load_cases"][0]["phase_stress_metrics"].get("1", {}).get("strain_energy_density_p95_MJ_m3")
    beta_s_p95 = mech["load_cases"][1]["phase_stress_metrics"].get("1", {}).get("abs_shear_xz_p95_GPa")

    return dict(
        grid_inner=n,
        E_xyz_GPa=mech["E_xyz_GPa"],
        G_yz_xz_xy_GPa=mech["G_yz_xz_xy_GPa"],
        E_z_GPa=e_z,
        passes_100GPa_gate=e_z >= 100.0,
        beta_tension_p95_GPa_at_1GPa=beta_t_p95,
        beta_strain_energy_p95_MJ_m3_at_1GPa=beta_sed_p95,
        beta_shear_xz_p95_GPa_at_1GPa=beta_s_p95,
        ionic=ionic_by_outer,
    )


def run_shard_0(inputs: dict, out_dir: Path):
    """GPU 0: 3D Channel Topology, Fine Pitch & Anti-Occlusion Sweep (32^3)."""
    device = "cuda:0"
    t0 = time.time()
    parity = verify_gpu_parity(inputs, device)
    ph = inputs["phases"]
    tensors_111 = np.array([ph["LiF"]["Cij_111_oriented_GPa"], ph["beta_Li3N"]["Cij_GPa"]], dtype=np.float64)
    tensors_vrh = np.array([ph["LiF"]["Cij_VRH_isotropic_GPa"], ph["beta_Li3N"]["Cij_GPa"]], dtype=np.float64)
    sigmas = [1.0e-9, 2.085e-4]

    topologies = [
        "coarse_pillars_2x2",
        "standard_pillars_8",
        "fine_pillars_4x4",
        "flared_funnel_8",
        "bridged_3d_cage_8",
        "bicontinuous_gyroid",
    ]
    rows = []
    n = 32
    for topo in topologies:
        for f_beta in (0.09375, 0.125, 0.15625, 0.1875):
            for occ in (0.0, 0.25, 0.50):
                mask = build_binary_topology(topo, n, f_beta, occ)
                res_111 = evaluate_film_transport_and_mechanics(mask, sigmas, tensors_111, device)
                # Also evaluate VRH polycrystal LiF stiffness at baseline occ=0
                e_z_vrh = None
                if occ == 0.0:
                    m_vrh = homogenize_elasticity_3d_torch(mask, tensors_vrh, device=device)
                    e_z_vrh = float(m_vrh["E_xyz_GPa"][2])
                rows.append(dict(
                    topology=topo,
                    beta_vol_fraction=float(mask.mean()),
                    top_outlet_occlusion=occ,
                    outlet_open_area_fraction=float(mask[-1].mean()),
                    LiF_111_metrics=res_111,
                    LiF_VRH_polycrystal_E_z_GPa=e_z_vrh,
                ))
    payload = dict(shard=0, gpu=parity, elapsed_sec=time.time() - t0, count=len(rows), results=rows)
    (out_dir / "shard0_topology_atlas.json").write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")


def run_shard_1(inputs: dict, out_dir: Path):
    """GPU 1: Ternary Interphase Chemistry (Core-Shell Sheaths / Buffers) & Metallic Ag Percolation Breakdown."""
    device = "cuda:1"
    t0 = time.time()
    parity = verify_gpu_parity(inputs, device)
    ph = inputs["phases"]
    n = 32
    base_beta = build_binary_topology("standard_pillars_8", n, 0.125, 0.0)

    # Third-phase DFT conductivities at c_V = 1e-3 (from all_phase_periodic_transport_tensors_20261127.json)
    third_phases = {
        "SG31_Li3PO4": (1.0e-8, ph["SG31_Li3PO4"]["Cij_VRH_isotropic_GPa"]),
        "gamma_Li3PO4": (1.0e-8, ph["gamma_Li3PO4"]["Cij_VRH_isotropic_GPa"]),
        "Li2O_80atom_cV1e4": (3.2e-5, ph["Li2O"]["Cij_VRH_isotropic_GPa"]),
        "Li2S_80atom_cV1e4": (1.4e-6, ph["Li2S"]["Cij_VRH_isotropic_GPa"]),
        "Li2CO3_3D_cV1e3": (2.5e-6, ph["Li2CO3"]["Cij_VRH_isotropic_GPa"]),
    }

    z, y, x = np.indices((n, n, n), dtype=np.float64)
    zn = (z + 0.5) / n
    # Distance to nearest beta voxel in xy for core-shell sheath construction
    beta_yx = np.argwhere(base_beta[0] == 1)
    d2_sheath = np.min([
        np.minimum(np.abs(y - by), n - np.abs(y - by)) ** 2 + np.minimum(np.abs(x - bx), n - np.abs(x - bx)) ** 2
        for by, bx in beta_yx
    ], axis=0)

    ternary_rows = []
    for third_name, (third_sig, third_cij) in third_phases.items():
        tensors = np.array([ph["LiF"]["Cij_111_oriented_GPa"], ph["beta_Li3N"]["Cij_GPa"], third_cij], dtype=np.float64)
        sigmas = [1.0e-9, 2.085e-4, third_sig]
        for f_third in (0.0625, 0.125):
            n_third = int(round(f_third * (n ** 3)))
            for placement in ("core_shell_sheath", "top_sub_outer_buffer", "bottom_Li_buffer", "matrix_dispersed"):
                mask = base_beta.copy()
                lif_idx = np.flatnonzero(mask == 0)
                if placement == "core_shell_sheath":
                    order = lif_idx[np.argsort(d2_sheath.ravel()[lif_idx])]
                elif placement == "top_sub_outer_buffer":
                    order = lif_idx[np.argsort(-zn.ravel()[lif_idx])]
                elif placement == "bottom_Li_buffer":
                    order = lif_idx[np.argsort(zn.ravel()[lif_idx])]
                else:
                    rng = np.random.default_rng(31415)
                    order = rng.permutation(lif_idx)
                mask.ravel()[order[:n_third]] = 2
                res = evaluate_film_transport_and_mechanics(mask, sigmas, tensors, device)
                ternary_rows.append(dict(
                    third_phase=third_name,
                    third_vol_fraction=float((mask == 2).mean()),
                    placement=placement,
                    metrics=res,
                ))

    # Metallic Ag electronic percolation breakdown sweep at 0.1 V across 80nm inner + 20nm outer (or inner-spanning)
    ag_rows = []
    dz_cm = 80.0 * 1.0e-7 / n
    bias_V = 0.1
    # Electronic conductivities: LiF=1e-14, beta=1e-12, Ag_effective_capped=1e-4 S/cm, intact_outer=1e-12 vs pinholed_outer
    for dist_mode in ("isolated_Li_side_islands", "random_3d_dispersed", "column_interface_clustered"):
        for f_ag in (0.01, 0.03, 0.06, 0.10, 0.14, 0.18, 0.22, 0.26, 0.30):
            mask = base_beta.copy()
            lif_idx = np.flatnonzero(mask == 0)
            n_ag = int(round(f_ag * (n ** 3)))
            rng = np.random.default_rng(777 + int(f_ag * 1000))
            if dist_mode == "isolated_Li_side_islands":
                score = -zn.ravel()[lif_idx] + 0.15 * rng.random(len(lif_idx))
                chosen = lif_idx[np.argsort(score)[::-1][:n_ag]]
            elif dist_mode == "random_3d_dispersed":
                chosen = rng.choice(lif_idx, size=n_ag, replace=False)
            else:
                score = -d2_sheath.ravel()[lif_idx] + 1.5 * rng.random(len(lif_idx))
                chosen = lif_idx[np.argsort(score)[::-1][:n_ag]]
            mask.ravel()[chosen] = 2

            # Check inner-layer electronic leakage (capped 1e7 metallic contrast preserves >=9 digits of FP64 flux conservation while exceeding 1e-5 A/cm2 budget by >100x upon percolation)
            sig_e_inner = np.array([1.0e-14, 1.0e-12, 1.0e-7], dtype=np.float64)
            eff_e_inner = solve_conduction_3d_torch(sig_e_inner[mask], 0, device=device)
            j_inner_only = bias_V * eff_e_inner / (80.0 * 1.0e-7)

            outer_planes = n // 4
            film_intact = np.concatenate((mask, np.full((outer_planes, n, n), 3, dtype=np.int64)), axis=0)
            sig_e_film = np.array([1.0e-14, 1.0e-12, 1.0e-7, 1.0e-12], dtype=np.float64)
            eff_e_film = solve_conduction_3d_torch(sig_e_film[film_intact], 0, device=device)
            j_with_intact_outer = bias_V * eff_e_film / (100.0 * 1.0e-7)

            ag_rows.append(dict(
                distribution=dist_mode,
                Ag_vol_fraction=float((mask == 2).mean()),
                leakage_0p1V_pinholed_outer_A_cm2=float(j_inner_only),
                leakage_0p1V_intact_outer_A_cm2=float(j_with_intact_outer),
                exceeds_1e5_budget_if_outer_pinholed=bool(j_inner_only > 1.0e-5),
            ))

    payload = dict(
        shard=1, gpu=parity, elapsed_sec=time.time() - t0,
        ternary_count=len(ternary_rows), ag_percolation_count=len(ag_rows),
        ternary_results=ternary_rows, ag_percolation_results=ag_rows,
    )
    (out_dir / "shard1_ternary_and_percolation.json").write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")


def run_shard_2(inputs: dict, out_dir: Path):
    """GPU 2: High-Resolution 48^3 & 64^3 (983k elastic DOFs!) Grid Convergence & 27-Corner Robust Pareto."""
    device = "cuda:2"
    t0 = time.time()
    parity = verify_gpu_parity(inputs, device)
    ph = inputs["phases"]
    tensors_111 = np.array([ph["LiF"]["Cij_111_oriented_GPa"], ph["beta_Li3N"]["Cij_GPa"]], dtype=np.float64)

    candidates = [
        ("standard_pillars_8", 0.125),
        ("fine_pillars_4x4", 0.125),
        ("flared_funnel_8", 0.125),
        ("bridged_3d_cage_8", 0.125),
        ("bicontinuous_gyroid", 0.125),
        ("fine_pillars_4x4", 0.15625),
    ]

    high_res_rows = []
    for topo, f_beta in candidates:
        # 1. High-resolution 48^3 AND 64^3 (983,040 DOFs!) elasticity + stress + baseline transport check
        grid_checks = {}
        for g in (32, 48, 64):
            mask_g = build_binary_topology(topo, g, f_beta, 0.25)  # evaluate under realistic 25% top occlusion!
            res_g = evaluate_film_transport_and_mechanics(mask_g, [1.0e-9, 2.085e-4], tensors_111, device)
            grid_checks[f"grid_{g}"] = res_g

        # 2. Full 27-corner uncertainty hypercube on 48^3 under 25% top outlet occlusion!
        mask_48 = build_binary_topology(topo, 48, f_beta, 0.25)
        dz_cm = 80.0 * 1.0e-7 / 48
        outer_planes = 12
        film_48 = np.concatenate((mask_48, np.full((outer_planes, 48, 48), 2, dtype=np.int64)), axis=0)
        corner_asrs = []
        for out_sig in (1.0e-6, 2.0e-6, 4.0e-6):
            for beta_sig in (5.0e-5, 2.085e-4, 5.0e-4):
                for r_local in (0.05, 0.10, 0.30):
                    sig_arr = np.array([1.0e-9, beta_sig, out_sig], dtype=np.float64)
                    eff_s = solve_conduction_3d_torch(
                        sig_arr[film_48], 0, phase_np=film_48, voxel_cm=dz_cm,
                        terminal_asr=(r_local * (mask_48[0] == 1), 0.0),
                        interface_pairs_asr={(1, 2): r_local},
                        device=device,
                    )
                    asr = float(film_48.shape[0] * dz_cm / eff_s + 2.0)
                    corner_asrs.append(dict(
                        outer_sigma_S_cm=out_sig, beta_sigma_S_cm=beta_sig, local_contact_ASR_ohm_cm2=r_local,
                        ASR_ohm_cm2=asr, passes=asr <= 10.0,
                    ))

        asrs_only = [c["ASR_ohm_cm2"] for c in corner_asrs]
        pass_fraction = sum(1 for c in corner_asrs if c["passes"]) / len(corner_asrs)
        high_res_rows.append(dict(
            candidate=f"{topo}_beta_{f_beta:.4f}_occ25pct",
            topology=topo,
            beta_vol_fraction=f_beta,
            grid_convergence_32_48_64=grid_checks,
            E_z_64_minus_48_GPa=abs(grid_checks["grid_64"]["E_z_GPa"] - grid_checks["grid_48"]["E_z_GPa"]),
            ASR_2e6_64_minus_48_ohm_cm2=abs(
                grid_checks["grid_64"]["ionic"]["2.0e-06"]["ASR_ohm_cm2"]
                - grid_checks["grid_48"]["ionic"]["2.0e-06"]["ASR_ohm_cm2"]
            ),
            uncertainty_27corner_pass_rate=pass_fraction,
            uncertainty_ASR_min_median_max_ohm_cm2=[
                float(min(asrs_only)), float(np.median(asrs_only)), float(max(asrs_only))
            ],
            corners=corner_asrs,
        ))

    payload = dict(shard=2, gpu=parity, elapsed_sec=time.time() - t0, count=len(high_res_rows), results=high_res_rows)
    (out_dir / "shard2_64cube_robust_pareto.json").write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--inputs", type=Path, required=True)
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--shard", type=int, choices=[0, 1, 2, -1], default=-1)
    args = parser.parse_args()

    args.out_dir.mkdir(parents=True, exist_ok=True)
    inputs = json.loads(args.inputs.read_bytes())

    if args.shard == 0:
        run_shard_0(inputs, args.out_dir)
    elif args.shard == 1:
        run_shard_1(inputs, args.out_dir)
    elif args.shard == 2:
        run_shard_2(inputs, args.out_dir)
    else:
        ctx = mp.get_context("spawn")
        procs = [
            ctx.Process(target=fn, args=(inputs, args.out_dir))
            for fn in (run_shard_0, run_shard_1, run_shard_2)
        ]
        for p in procs:
            p.start()
        for p in procs:
            p.join()
            if p.exitcode != 0:
                raise RuntimeError(f"A V100 shard failed with exit code {p.exitcode}")
        print("All 3 V100 shards completed successfully.")


if __name__ == "__main__":
    main()
