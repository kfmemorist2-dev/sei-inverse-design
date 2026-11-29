"""Wave 4 on 3x Tesla V100 GPUs:
  - Shard 0 (cuda:0): 64^3 (983,040 DOFs) Non-Lithographic Self-Assembled Disordered Poisson-Disk, Polycrystalline Voronoi Triple-Junction & Tilted/Tortuous Channel Tolerance
  - Shard 1 (cuda:1): 270-Realization 3D (48^3) Monte Carlo Random Spatial Outlet-Plugging Ensemble (p05 / median / p95 / worst-case ASR & hotspot distributions)
  - Shard 2 (cuda:2): 2D (h_inner x h_outer) Film Thickness, Flexural Buckling Rigidity & First-Cycle Irreversible Li Capacity Loss (mAh/cm^2) Co-Design Phase Diagram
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


def _apply_random_occlusion(mask: np.ndarray, occ_frac: float, seed: int) -> np.ndarray:
    out = mask.copy()
    n = out.shape[0]
    target_count = int(out.sum())
    if occ_frac > 0.0:
        top_slices = max(1, n // 8)
        top_beta = np.argwhere(out[-top_slices:] == 1)
        n_plug = int(round(occ_frac * len(top_beta)))
        if n_plug > 0:
            rng = np.random.default_rng(seed)
            # Random spatially correlated circular/patchy HF corrosion cap centered at random (cy, cx)
            cy, cx = rng.uniform(0, n, size=2)
            dy = np.minimum(np.abs(top_beta[:, 1] - cy), n - np.abs(top_beta[:, 1] - cy))
            dx = np.minimum(np.abs(top_beta[:, 2] - cx), n - np.abs(top_beta[:, 2] - cx))
            jitter = rng.normal(0.0, 0.08 * n, size=len(top_beta))
            order_plug = np.argsort(np.hypot(dy, dx) + jitter)[:n_plug]
            for dz_top, iy, ix in top_beta[order_plug]:
                out[n - top_slices + dz_top, iy, ix] = 0
            mid_zero = np.argwhere(out[n // 4 : (3 * n) // 4] == 0)
            rng.shuffle(mid_zero)
            for dz_mid, iy, ix in mid_zero[:n_plug]:
                out[n // 4 + dz_mid, iy, ix] = 1
    assert int(out.sum()) == target_count
    return out


def build_self_assembled_morphology(
    family: str,
    n: int,
    target_beta_frac: float,
    *,
    dual_flare: bool,
    occ_frac: float = 0.25,
    n_seeds: int = 16,
    tilt_deg: float = 0.0,
    seed: int = 42,
) -> np.ndarray:
    """Construct realistic self-assembled disordered/Voronoi/tilted 3D inner SEI morphologies."""
    rng = np.random.default_rng(seed)
    total = n * n * n
    target_count = int(round(target_beta_frac * total))
    z, y, x = np.indices((n, n, n), dtype=np.float64)
    zn, yn, xn = (z + 0.5) / n, (y + 0.5) / n, (x + 0.5) / n

    flare = (
        1.0
        + 1.15 * np.clip((zn - 0.68) / 0.32, 0.0, 1.0)
        + 0.85 * np.clip((0.25 - zn) / 0.25, 0.0, 1.0)
        if dual_flare
        else np.ones_like(zn)
    )

    # Lateral drift for tilted channels: dx_shift = zn * (80nm / 80nm) * tan(theta)
    shift = zn * math.tan(math.radians(tilt_deg))
    xs = (xn - shift) % 1.0
    ys = (yn - 0.35 * shift) % 1.0

    if family == "poisson_disordered":
        # Poisson-disk-like repulsive random nucleation centers with polydisperse weights
        centers = []
        min_dist = 0.62 / math.sqrt(n_seeds)
        for _ in range(5000):
            cand = rng.uniform(0.0, 1.0, size=2)
            if all(
                math.hypot(min(abs(cand[0] - c[0]), 1.0 - abs(cand[0] - c[0])),
                           min(abs(cand[1] - c[1]), 1.0 - abs(cand[1] - c[1]))) >= min_dist
                for c in centers
            ):
                centers.append(cand)
                if len(centers) == n_seeds:
                    break
        while len(centers) < n_seeds:
            centers.append(rng.uniform(0.0, 1.0, size=2))
        weights = rng.lognormal(mean=0.0, sigma=0.22, size=len(centers))
        d2_scaled = np.min([
            (
                np.minimum(np.abs(ys - cy), 1.0 - np.abs(ys - cy)) ** 2
                + np.minimum(np.abs(xs - cx), 1.0 - np.abs(xs - cx)) ** 2
            ) / (w ** 2)
            for (cy, cx), w in zip(centers, weights)
        ], axis=0)
        score = -(d2_scaled / (flare ** 2))
    elif family == "voronoi_triple_junction":
        # Polycrystalline columnar LiF grains -> beta-Li3N segregates at Voronoi grain boundaries & triple junctions!
        grains = rng.uniform(0.0, 1.0, size=(n_seeds, 2))
        dists = np.stack([
            np.hypot(
                np.minimum(np.abs(ys - gy), 1.0 - np.abs(ys - gy)),
                np.minimum(np.abs(xs - gx), 1.0 - np.abs(xs - gx)),
            )
            for gy, gx in grains
        ], axis=0)
        dists_sorted = np.partition(dists, kth=2, axis=0)
        # Triple junction score: small (d1 - d0) AND small (d2 - d0) -> concentrates at grain triple lines, flaring into grain boundaries near top/bottom!
        gb_dist = 0.65 * (dists_sorted[1] - dists_sorted[0]) + 0.35 * (dists_sorted[2] - dists_sorted[0])
        score = -(gb_dist / flare)
    else:
        raise ValueError(f"Unknown self-assembled family: {family}")

    order = np.argsort(score.ravel())[::-1]
    mask = np.zeros(total, dtype=np.int64)
    mask[order[:target_count]] = 1
    mask = mask.reshape((n, n, n))
    return _apply_random_occlusion(mask, occ_frac, seed + 100)


def wave4_shard_0(inputs: dict, out_dir: Path) -> None:
    """GPU 0: 64^3 (983k DOFs) Self-Assembled Disordered, Voronoi Grain-Boundary & Tilted Channel Manufacturing Tolerance."""
    device = "cuda:0"
    t0 = time.time()
    parity = verify_gpu_parity(inputs, device)
    ph = inputs["phases"]
    tensors_111 = np.array([ph["LiF"]["Cij_111_oriented_GPa"], ph["beta_Li3N"]["Cij_GPa"]], dtype=np.float64)

    cases = [
        ("poisson_16seeds_straight", "poisson_disordered", False, 16, 0.0, 101),
        ("poisson_16seeds_hourglass", "poisson_disordered", True, 16, 0.0, 101),
        ("poisson_16seeds_hourglass_seedB", "poisson_disordered", True, 16, 0.0, 202),
        ("poisson_10seeds_coarse_hourglass", "poisson_disordered", True, 10, 0.0, 303),
        ("voronoi_12grains_straight_triplejunction", "voronoi_triple_junction", False, 12, 0.0, 404),
        ("voronoi_12grains_hourglass_triplejunction", "voronoi_triple_junction", True, 12, 0.0, 404),
        ("voronoi_18grains_hourglass_triplejunction", "voronoi_triple_junction", True, 18, 0.0, 505),
        ("tilted_20deg_straight", "poisson_disordered", False, 16, 20.0, 101),
        ("tilted_20deg_hourglass", "poisson_disordered", True, 16, 20.0, 101),
        ("tilted_35deg_straight", "poisson_disordered", False, 16, 35.0, 101),
        ("tilted_35deg_hourglass", "poisson_disordered", True, 16, 35.0, 101),
    ]

    rows = []
    for label, fam, dual, n_seeds, tilt, sd in cases:
        mask64 = build_self_assembled_morphology(
            fam, 64, 0.125, dual_flare=dual, occ_frac=0.25, n_seeds=n_seeds, tilt_deg=tilt, seed=sd
        )
        res = evaluate_film_transport_and_mechanics(mask64, [1.0e-9, 2.085e-4], tensors_111, device)
        rows.append(dict(
            case=label,
            family=fam,
            dual_flared_hourglass=dual,
            n_seeds_or_grains=n_seeds,
            tilt_deg=tilt,
            top_outlet_occlusion=0.25,
            open_outlet_area_fraction=float(mask64[-1].mean()),
            open_Li_inlet_area_fraction=float(mask64[0].mean()),
            metrics_64cube_LiF111=res,
        ))

    out = dict(wave=4, shard=0, gpu=parity, elapsed_sec=time.time() - t0, count=len(rows), results=rows)
    (out_dir / "wave4_shard0_disordered_selfassembly_64cube.json").write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")


def wave4_shard_1(inputs: dict, out_dir: Path) -> None:
    """GPU 1: 270-Model Monte Carlo Spatial HF-Plugging Ensemble (30 random patches x 3 occ x 3 architectures, 48^3)."""
    device = "cuda:1"
    t0 = time.time()
    parity = verify_gpu_parity(inputs, device)
    n = 48
    dz_cm = 80.0 * 1.0e-7 / n

    summary = {}
    for topo in ("standard_pillars_8", "flared_funnel_8", "hourglass_dual_flared_4x4"):
        base_mask = build_nextgen_topology(topo, n, 0.125, 0.0)
        by_occ = {}
        for occ in (0.15, 0.25, 0.40):
            asr_1e6, asr_2e6, pks = [], [], []
            for trial in range(30):
                m_occ = _apply_random_occlusion(base_mask, occ, seed=5000 + 100 * int(occ * 100) + trial)
                film = np.concatenate((m_occ, np.full((12, n, n), 2, dtype=np.int64)), axis=0)
                for out_s, bucket in ((1.0e-6, asr_1e6), (2.0e-6, asr_2e6)):
                    s_arr = np.array([1.0e-9, 2.085e-4, out_s], dtype=np.float64)
                    eff_s, inlet, _ = solve_conduction_3d_torch(
                        s_arr[film], 0, phase_np=film, voxel_cm=dz_cm,
                        terminal_asr=(0.1 * (m_occ[0] == 1), 0.0),
                        interface_pairs_asr={(1, 2): 0.1},
                        device=device, return_flux=True,
                    )
                    bucket.append(float(film.shape[0] * dz_cm / eff_s + 2.0))
                    if out_s == 1.0e-6:
                        pks.append(float(inlet.max() / inlet.mean()))
            a1 = np.array(asr_1e6)
            a2 = np.array(asr_2e6)
            pk = np.array(pks)
            by_occ[f"occ_{int(occ*100)}pct"] = dict(
                trials=30,
                ASR_1e6_mean_std=[float(a1.mean()), float(a1.std())],
                ASR_1e6_p05_p50_p95_max=[float(np.quantile(a1, q)) for q in (0.05, 0.50, 0.95)] + [float(a1.max())],
                pass_rate_at_1e6=float(np.mean(a1 <= 10.0)),
                ASR_2e6_p05_p50_p95_max=[float(np.quantile(a2, q)) for q in (0.05, 0.50, 0.95)] + [float(a2.max())],
                pass_rate_at_2e6=float(np.mean(a2 <= 10.0)),
                Li_pk_mean_p50_p95=[float(np.median(pk)), float(np.quantile(pk, 0.95))],
            )
        summary[topo] = by_occ

    out = dict(wave=4, shard=1, gpu=parity, elapsed_sec=time.time() - t0, ensemble_summary=summary)
    (out_dir / "wave4_shard1_montecarlo_occlusion_ensemble.json").write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")


def wave4_shard_2(inputs: dict, out_dir: Path) -> None:
    """GPU 2: 2D (h_inner x h_outer) Thickness, Flexural Rigidity & First-Cycle Irreversible Li Inventory Phase Diagram."""
    device = "cuda:2"
    t0 = time.time()
    parity = verify_gpu_parity(inputs, device)

    # Crystallographic Li molar density:
    # LiF: V_m = 9.83 cm^3/mol (1 mol Li / mol LiF -> 0.10173 mol Li / cm^3)
    # beta-Li3N: V_m = 26.86 cm^3/mol (3 mol Li / mol Li3N -> 0.11169 mol Li / cm^3)
    # Organic polymeric outer layer (e.g. LiEDC / poly-VC): ~0.025 mol Li / cm^3
    # Faraday constant F = 96485.3321 C/mol -> 1 mol Li = 26801.48 mAh!
    c_li_lif = 1.0 / 9.83
    c_li_beta = 3.0 / 26.86
    c_li_outer = 0.025
    faraday_mah_per_mol = 96485.3321 / 3.6

    n = 48
    e_z_gpa = 143.79
    nu_eff = 0.25

    rows = []
    for topo in ("standard_pillars_8", "hourglass_dual_flared_4x4"):
        mask = build_nextgen_topology(topo, n, 0.125, 0.25)
        for h_in_nm in (35.0, 50.0, 65.0, 80.0, 100.0, 120.0):
            dz_cm = h_in_nm * 1.0e-7 / n
            for h_out_nm in (5.0, 10.0, 15.0, 20.0, 30.0, 40.0):
                out_planes = max(2, int(round(h_out_nm * 1.0e-7 / dz_cm)))
                actual_h_out_nm = out_planes * dz_cm * 1.0e7
                film = np.concatenate((mask, np.full((out_planes, n, n), 2, dtype=np.int64)), axis=0)

                ion_metrics = {}
                for out_s in (1.0e-6, 2.0e-6):
                    s_arr = np.array([1.0e-9, 2.085e-4, out_s], dtype=np.float64)
                    eff_s, inlet, _ = solve_conduction_3d_torch(
                        s_arr[film], 0, phase_np=film, voxel_cm=dz_cm,
                        terminal_asr=(0.1 * (mask[0] == 1), 0.0),
                        interface_pairs_asr={(1, 2): 0.1},
                        device=device, return_flux=True,
                    )
                    asr = float(film.shape[0] * dz_cm / eff_s + 2.0)
                    ion_metrics[f"{out_s:.1e}"] = dict(
                        ASR_ohm_cm2=asr,
                        passes_10ohm_cm2=asr <= 10.0,
                        Li_pk_mean=float(inlet.max() / inlet.mean()),
                    )

                # Plate flexural rigidity D = E * h^3 / (12 * (1 - nu^2)) in eV (1 J = 6.2415e18 eV; GPa * nm^3 = 1e9 * 1e-27 J = 1e-18 J)
                d_flex_1e_18_J = (e_z_gpa * (h_in_nm ** 3)) / (12.0 * (1.0 - nu_eff ** 2))
                # Irreversible Li consumption per cm^2
                mol_li_cm2 = (
                    (0.875 * c_li_lif + 0.125 * c_li_beta) * (h_in_nm * 1.0e-7)
                    + c_li_outer * (actual_h_out_nm * 1.0e-7)
                )
                mah_cm2 = mol_li_cm2 * faraday_mah_per_mol

                rows.append(dict(
                    topology=topo,
                    inner_thickness_nm=h_in_nm,
                    outer_thickness_nm=round(actual_h_out_nm, 2),
                    flexural_rigidity_aJ=d_flex_1e_18_J,
                    first_cycle_Li_consumption_nmol_cm2=mol_li_cm2 * 1.0e9,
                    first_cycle_capacity_loss_uAh_cm2=mah_cm2 * 1000.0,
                    ionic_occ25pct=ion_metrics,
                ))

    out = dict(wave=4, shard=2, gpu=parity, elapsed_sec=time.time() - t0, count=len(rows), results=rows)
    (out_dir / "wave4_shard2_thickness_li_budget_diagram.json").write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")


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
        for fn in (wave4_shard_0, wave4_shard_1, wave4_shard_2)
    ]
    for p in procs:
        p.start()
    for p in procs:
        p.join()
        if p.exitcode != 0:
            raise RuntimeError(f"Wave 4 V100 worker failed with exit code {p.exitcode}")
    print("All 3 Wave-4 V100 shards completed successfully.")


if __name__ == "__main__":
    main()
