"""Wave 2 on 3x Tesla V100 GPUs (64^3 983k-DOF): Next-Gen Hybrid Hourglass/Fine-Flared Topologies, Anisotropic Tensor Coupling & Core-Shell Protection."""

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
    build_binary_topology,
    evaluate_film_transport_and_mechanics,
    verify_gpu_parity,
)


def build_nextgen_topology(kind: str, n: int, target_beta_frac: float, occ_frac: float) -> np.ndarray:
    total = n * n * n
    target_count = int(round(target_beta_frac * total))
    z, y, x = np.indices((n, n, n), dtype=np.float64)
    zn, yn, xn = (z + 0.5) / n, (y + 0.5) / n, (x + 0.5) / n

    gy = np.minimum(np.abs((yn * 4) % 1.0 - 0.5), 0.5)
    gx = np.minimum(np.abs((xn * 4) % 1.0 - 0.5), 0.5)
    d2_4x4 = gx ** 2 + gy ** 2

    if kind == "fine_flared_4x4":
        # 16 fine-pitch pillars + top flared trumpet mouths (z > 0.65)
        flare = 1.0 + 1.25 * np.clip((zn - 0.65) / 0.35, 0.0, 1.0)
        score = -(d2_4x4 / (flare ** 2))
    elif kind == "hourglass_dual_flared_4x4":
        # Symmetric dual flare at BOTH bottom Li contact (z < 0.25 -> crushes Li dendrite hotspot pk/mean!)
        # AND top outer-layer interface (z > 0.70 -> defeats 50% HF/LiF occlusion & spreading resistance!)
        top_flare = 1.15 * np.clip((zn - 0.68) / 0.32, 0.0, 1.0)
        bot_flare = 0.85 * np.clip((0.25 - zn) / 0.25, 0.0, 1.0)
        flare = 1.0 + top_flare + bot_flare
        score = -(d2_4x4 / (flare ** 2))
    else:
        return build_binary_topology(kind, n, target_beta_frac, occ_frac)

    flat_order = np.argsort(score.ravel())[::-1]
    mask = np.zeros(total, dtype=np.int64)
    mask[flat_order[:target_count]] = 1
    mask = mask.reshape((n, n, n))

    if occ_frac > 0.0:
        top_slices = max(1, n // 8)
        top_beta = np.argwhere(mask[-top_slices:] == 1)
        n_plug = int(round(occ_frac * len(top_beta)))
        if n_plug > 0:
            rng = np.random.default_rng(2026)
            order_plug = np.argsort(top_beta[:, 1] + 0.37 * top_beta[:, 2])[:n_plug]
            for dz_top, iy, ix in top_beta[order_plug]:
                mask[n - top_slices + dz_top, iy, ix] = 0
            mid_zero = np.argwhere(mask[n // 4 : (3 * n) // 4] == 0)
            rng.shuffle(mid_zero)
            for dz_mid, iy, ix in mid_zero[:n_plug]:
                mask[n // 4 + dz_mid, iy, ix] = 1

    assert int(mask.sum()) == target_count
    return mask


def wave2_shard_0(inputs: dict, out_dir: Path):
    """GPU 0: 64^3 (983k DOFs!) Next-Gen Fine-Flared & Dual-Flared Hourglass Blueprints + 27-Corner Pareto."""
    device = "cuda:0"
    t0 = time.time()
    parity = verify_gpu_parity(inputs, device)
    ph = inputs["phases"]
    tensors_111 = np.array([ph["LiF"]["Cij_111_oriented_GPa"], ph["beta_Li3N"]["Cij_GPa"]], dtype=np.float64)
    tensors_vrh = np.array([ph["LiF"]["Cij_VRH_isotropic_GPa"], ph["beta_Li3N"]["Cij_GPa"]], dtype=np.float64)

    rows = []
    for kind in ("fine_flared_4x4", "hourglass_dual_flared_4x4"):
        for f_beta in (0.125, 0.150):
            for occ in (0.0, 0.25, 0.50):
                mask64 = build_nextgen_topology(kind, 64, f_beta, occ)
                res64 = evaluate_film_transport_and_mechanics(mask64, [1.0e-9, 2.085e-4], tensors_111, device)
                vrh_ez = None
                if occ == 0.25:
                    m_vrh = homogenize_elasticity_3d_torch(mask64, tensors_vrh, device=device)
                    vrh_ez = float(m_vrh["E_xyz_GPa"][2])

                # 27-corner uncertainty hypercube on 48^3 at occ=0.25 and 0.50
                pass_27 = None
                q_stats = None
                if occ in (0.25, 0.50):
                    m48 = build_nextgen_topology(kind, 48, f_beta, occ)
                    dz_cm = 80.0 * 1.0e-7 / 48
                    film48 = np.concatenate((m48, np.full((12, 48, 48), 2, dtype=np.int64)), axis=0)
                    asrs = []
                    for out_s in (1.0e-6, 2.0e-6, 4.0e-6):
                        for beta_s in (5.0e-5, 2.085e-4, 5.0e-4):
                            for r_loc in (0.05, 0.10, 0.30):
                                s_arr = np.array([1.0e-9, beta_s, out_s], dtype=np.float64)
                                eff = solve_conduction_3d_torch(
                                    s_arr[film48], 0, phase_np=film48, voxel_cm=dz_cm,
                                    terminal_asr=(r_loc * (m48[0] == 1), 0.0),
                                    interface_pairs_asr={(1, 2): r_loc}, device=device,
                                )
                                asrs.append(float(film48.shape[0] * dz_cm / eff + 2.0))
                    pass_27 = sum(1 for a in asrs if a <= 10.0) / len(asrs)
                    q_stats = [float(min(asrs)), float(np.median(asrs)), float(max(asrs))]

                rows.append(dict(
                    topology=kind,
                    beta_vol_fraction=float(mask64.mean()),
                    top_outlet_occlusion=occ,
                    open_outlet_area_fraction=float(mask64[-1].mean()),
                    open_Li_inlet_area_fraction=float(mask64[0].mean()),
                    metrics_64cube_LiF111=res64,
                    E_z_64cube_LiF_VRH_GPa=vrh_ez,
                    uncertainty_27corner_pass_rate=pass_27,
                    uncertainty_ASR_min_median_max_ohm_cm2=q_stats,
                ))

    out = dict(wave=2, shard=0, gpu=parity, elapsed_sec=time.time() - t0, results=rows)
    (out_dir / "wave2_shard0_hourglass_64cube.json").write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")


def wave2_shard_1(inputs: dict, out_dir: Path):
    """GPU 1: 48^3 Directional Anisotropic Tensor Transport Coupling (beta-Li3N ab/c ratio & Li2CO3 2D sheet diffuser)."""
    device = "cuda:1"
    t0 = time.time()
    parity = verify_gpu_parity(inputs, device)

    n = 48
    dz_cm = 80.0 * 1.0e-7 / n
    rows = []
    # Test directional conductivity field (nz, ny, nx, 3) -> [sigma_z, sigma_y, sigma_x]
    for kind in ("standard_pillars_8", "flared_funnel_8", "hourglass_dual_flared_4x4"):
        for occ in (0.0, 0.25, 0.50):
            mask = build_nextgen_topology(kind, n, 0.125, occ)
            film_phase = np.concatenate((mask, np.full((12, n, n), 2, dtype=np.int64)), axis=0)
            for ab_over_c in (0.05, 0.20, 1.0, 5.0):
                sig_c = 2.085e-4
                sig_ab = sig_c * ab_over_c
                # Phase directional conductivities in (z, y, x) order
                dir_table = np.array([
                    [1.0e-9, 1.0e-9, 1.0e-9],      # LiF
                    [sig_c, sig_ab, sig_ab],        # anisotropic beta-Li3N
                    [2.0e-6, 2.0e-6, 2.0e-6],      # wet outer layer
                ], dtype=np.float64)
                eff_s, inlet, _ = solve_conduction_3d_torch(
                    dir_table[film_phase], 0, phase_np=film_phase, voxel_cm=dz_cm,
                    terminal_asr=(0.1 * (mask[0] == 1), 0.0),
                    interface_pairs_asr={(1, 2): 0.1},
                    device=device, return_flux=True,
                )
                asr = float(film_phase.shape[0] * dz_cm / eff_s + 2.0)
                rows.append(dict(
                    topology=kind,
                    top_outlet_occlusion=occ,
                    beta_sigma_ab_over_c_ratio=ab_over_c,
                    ASR_at_outer_2e6_ohm_cm2=asr,
                    Li_inlet_peak_to_mean=float(inlet.max() / inlet.mean()),
                ))

    out = dict(wave=2, shard=1, gpu=parity, elapsed_sec=time.time() - t0, results=rows)
    (out_dir / "wave2_shard1_anisotropic_coupling.json").write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")


def wave2_shard_2(inputs: dict, out_dir: Path):
    """GPU 2: 64^3 Synergistic Ternary Core-Shell Hourglass (LiF + 12.5% Hourglass beta-Li3N + 6.25% SG31-Li3PO4 Sheath)."""
    device = "cuda:2"
    t0 = time.time()
    parity = verify_gpu_parity(inputs, device)
    ph = inputs["phases"]
    tensors = np.array([
        ph["LiF"]["Cij_111_oriented_GPa"],
        ph["beta_Li3N"]["Cij_GPa"],
        ph["SG31_Li3PO4"]["Cij_VRH_isotropic_GPa"],
    ], dtype=np.float64)
    tensors_vrh = np.array([
        ph["LiF"]["Cij_VRH_isotropic_GPa"],
        ph["beta_Li3N"]["Cij_GPa"],
        ph["SG31_Li3PO4"]["Cij_VRH_isotropic_GPa"],
    ], dtype=np.float64)

    n = 64
    z, y, x = np.indices((n, n, n), dtype=np.float64)
    yn, xn = (y + 0.5) / n, (x + 0.5) / n
    gy = np.minimum(np.abs((yn * 4) % 1.0 - 0.5), 0.5)
    gx = np.minimum(np.abs((xn * 4) % 1.0 - 0.5), 0.5)
    d2_4x4 = gx ** 2 + gy ** 2

    rows = []
    for occ in (0.0, 0.25, 0.50):
        mask = build_nextgen_topology("hourglass_dual_flared_4x4", n, 0.125, occ)
        # Wrap hourglass channels with 6.25 vol% SG31-Li3PO4 protective sheath (chemical HF shield + elastic buffer)
        lif_idx = np.flatnonzero(mask == 0)
        n_sheath = int(round(0.0625 * (n ** 3)))
        sheath_order = lif_idx[np.argsort(d2_4x4.ravel()[lif_idx])]
        mask.ravel()[sheath_order[:n_sheath]] = 2

        res_111 = evaluate_film_transport_and_mechanics(mask, [1.0e-9, 2.085e-4, 1.0e-8], tensors, device)
        mech_vrh = homogenize_elasticity_3d_torch(mask, tensors_vrh, device=device)
        rows.append(dict(
            blueprint="hourglass_4x4_beta12p5_SG31Li3PO4_sheath6p25",
            grid=n,
            top_outlet_occlusion=occ,
            phase_fractions=[float((mask == i).mean()) for i in range(3)],
            metrics_64cube_LiF111=res_111,
            E_z_64cube_LiF_VRH_GPa=float(mech_vrh["E_xyz_GPa"][2]),
        ))

    out = dict(wave=2, shard=2, gpu=parity, elapsed_sec=time.time() - t0, results=rows)
    (out_dir / "wave2_shard2_synergistic_coreshell_64cube.json").write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--inputs", type=Path, required=True)
    parser.add_argument("--out-dir", type=Path, required=True)
    args = parser.parse_args()

    args.out_dir.mkdir(parents=True, exist_ok=True)
    inputs = json.loads(args.inputs.read_bytes())
    ctx = mp.get_context("spawn")
    procs = [
        ctx.Process(target=fn, args=(inputs, args.out_dir))
        for fn in (wave2_shard_0, wave2_shard_1, wave2_shard_2)
    ]
    for p in procs:
        p.start()
    for p in procs:
        p.join()
        if p.exitcode != 0:
            raise RuntimeError(f"Wave 2 V100 worker failed with exit code {p.exitcode}")
    print("All 3 Wave-2 V100 shards completed successfully.")


if __name__ == "__main__":
    main()
