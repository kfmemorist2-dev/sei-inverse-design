"""
Generate Nature-Standard V3 Main Figures 4, 5, 6 and SI Plates S1 & S2
with High-Quality Pure-Python 3D Studio Rendering.

Upgrades included:
  - Figure 4a: 3x 2x-SSAA Ambient-Occlusion 3D cutaway composite blocks + smooth 3D cylindrical/cone streamlines
  - Figure 5b: 2,340-atom 3D periodic LiFSI/DME MD box + 2x-SSAA solvation clusters + box RDF + speciation
  - Figure 5d: 4x 3D isometric ray-casted synthesis stage blocks (Step I -> Step II -> Step III vs Control)
  - Figure 6:  Top 3-state Python-3D architectural comparison (Spontaneous vs Control vs Target SEI1) + 4-panel validation matrix (zero simulated curves!)
  - Figure S1: 36-formula database completeness matrix
  - Figure S2: 24-crystal Python-3D Studio ordered crystal atlas across all SEI chemical families
"""
import json
import sqlite3
import sys
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import FancyBboxPatch, Rectangle
from pymatgen.core import Structure
from pymatgen.symmetry.analyzer import SpacegroupAnalyzer

FIG_DIR = Path(r"./figures_v3_nature")
ORIG_ROOT = Path(r"./workspace_sei_inverse_design")
REPO_ROOT = Path(r".")
RETRO_DIR = Path(r"./workspace_retro_synthesis")

sys.path.insert(0, str(FIG_DIR))
sys.path.insert(0, str(ORIG_ROOT / "scripts"))

from v3_nature_style import (
    ATOM_COLORS, COMPOSITE_COLORS, ACCENT, CMAP_FLUX, CMAP_PHASE_WINDOW,
    DOUBLE_COL_W, apply_v3_style, style_closed_2d_ax, panel_label, fmt_formula, save_v3_plate
)
from v3_python_3d_studio import (
    render_crystal_studio,
    render_voxel_composite_studio,
    render_md_cluster_studio,
    render_md_periodic_box_studio,
    render_sei_stage_block_studio,
)

apply_v3_style()


def trace_3d_streamlines(jx: np.ndarray, jy: np.ndarray, jz: np.ndarray) -> list[tuple[np.ndarray, str]]:
    N = jx.shape[0]
    Nz = jz.shape[2]
    seed_xy = [(x, y) for x in np.linspace(6, N - 7, 4) for y in np.linspace(6, N - 7, 4)]
    j_bot_mean = float(np.mean(np.abs(jz[:, :, 0]))) + 1e-30
    streams = []
    for sx, sy in seed_xy:
        px, py, pz = float(sx), float(sy), float(Nz - 0.5)
        traj = [(px, py, pz)]
        for _ in range(105):
            ix = int(np.clip(round(px), 0, N - 1))
            iy = int(np.clip(round(py), 0, N - 1))
            iz = int(np.clip(round(pz), 0, Nz - 1))
            vx, vy, vz = float(jx[ix, iy, iz]), float(jy[ix, iy, iz]), float(jz[ix, iy, iz])
            vm = np.sqrt(vx * vx + vy * vy + vz * vz) + 1e-30
            px = (px + 0.65 * vx / vm) % N
            py = (py + 0.65 * vy / vm) % N
            pz = pz + 0.65 * (vz / vm if vz < -0.05 * vm else -0.75)
            if abs(px - traj[-1][0]) > N * 0.4 or abs(py - traj[-1][1]) > N * 0.4:
                break
            traj.append((px, py, pz))
            if pz <= 0.4:
                break
        if len(traj) >= 6:
            tr = np.array(traj)
            local_ratio = float(np.abs(jz[int(np.clip(tr[-1, 0], 0, N - 1)), int(np.clip(tr[-1, 1], 0, N - 1)), 0])) / j_bot_mean
            col_s = "#EB6B56" if local_ratio > 8.0 else "#2346C8"
            streams.append((tr, col_s))
    return streams


# ==============================================================================
# FIGURE 4: 3D Mechanics, Ionic Transport and Structure–Property Relationships
# ==============================================================================
def build_figure_4():
    ad = REPO_ROOT / "data" / "v100_64cube_multiphysics_atlas"
    fvm_npz = np.load(FIG_DIR / "fig4_3d_fvm_fields.npz")
    v31_dir = ORIG_ROOT / "figures_publication_v3_1"

    fig = plt.figure(figsize=(DOUBLE_COL_W, 8.70))

    # --- Top Row (a): Left [0.025..0.535] = 3x Python-3D Studio Cutaways & Streamlines; Right [0.615..0.935] = Same-Composition Comparison ---
    ax_a_wrap = fig.add_axes([0.025, 0.682, 0.510, 0.280])
    ax_a_wrap.set_axis_off()
    panel_label(ax_a_wrap, "a", x=0.0, y=1.01)

    ax_a_wrap.text(0.50, 0.995, "Fixed 12.5 vol% β-Li$_3$N, 80/20 nm, 25% clogging  (blue: uniform; coral: >8× hotspot)",
                   ha="center", va="top", fontsize=5.55, color=ACCENT["slate"], transform=ax_a_wrap.transAxes)

    three_stream = [
        ("standard_pillars_8", "Straight\n(ASR 10.16)"),
        ("flared_funnel_8", "Top-funnel\n(crowded 16.8×)"),
        ("hourglass_dual_flared_4x4", "Dual-flared SEI1\n(6.48 Ω cm$^2$, 5.9×)"),
    ]
    for si, (k_name, s_lbl) in enumerate(three_stream):
        is_s1 = "SEI1" in s_lbl
        x0_s = si * 0.336
        ax_a_wrap.add_patch(FancyBboxPatch(
            (x0_s + 0.004, 0.01), 0.320, 0.91,
            boxstyle="round,pad=0.004,rounding_size=0.018",
            facecolor="#FBF9FF" if is_s1 else "#FFFFFF",
            edgecolor=ACCENT["nitride_dark"] if is_s1 else "#D5DFEA",
            lw=1.1 if is_s1 else 0.75, transform=ax_a_wrap.transAxes
        ))
        streams = trace_3d_streamlines(fvm_npz[f"{k_name}_Jx"], fvm_npz[f"{k_name}_Jy"], fvm_npz[f"{k_name}_Jz"])
        rgb_cut = render_voxel_composite_studio(
            fvm_npz[f"{k_name}_mask"], show_outer_layer=True, cutaway_front=True,
            streamlines_xyz=streams, clean_isolated_specks=True, width=340, height=340
        )
        sub_s = ax_a_wrap.inset_axes([x0_s + 0.012, 0.19, 0.304, 0.71])
        sub_s.imshow(rgb_cut)
        sub_s.set_axis_off()
        ax_a_wrap.text(x0_s + 0.164, 0.10, s_lbl, ha="center", va="center", fontsize=5.8,
                       linespacing=1.15, color=ACCENT["nitride_dark"] if is_s1 else ACCENT["ink"], transform=ax_a_wrap.transAxes)

    ax_a_cmp = fig.add_axes([0.615, 0.705, 0.315, 0.245])
    style_closed_2d_ax(ax_a_cmp)

    robust = json.loads((ad / "shard2_64cube_robust_pareto.json").read_text())["results"]
    wave2 = json.loads((ad / "wave2_shard0_hourglass_64cube.json").read_text())["results"]

    def get_s2(topo):
        r = next(x for x in robust if x["topology"] == topo and abs(x["beta_vol_fraction"] - 0.125) < 0.01)
        q = r["grid_convergence_32_48_64"]["grid_64"]["ionic"]["1.0e-06"]
        return q["ASR_ohm_cm2"], q["Li_inlet_peak_to_mean"]

    def get_w2(topo, occ=0.25):
        r = next(x for x in wave2 if x["topology"] == topo and abs(x["beta_vol_fraction"] - 0.125) < 0.01 and abs(x["top_outlet_occlusion"] - occ) < 0.01)
        q = r["metrics_64cube_LiF111"]["ionic"]["1.0e-06"]
        return q["ASR_ohm_cm2"], q["Li_inlet_peak_to_mean"]

    cmp_rows = [
        ("Gyroid", *get_s2("bicontinuous_gyroid")),
        ("Straight", *get_s2("standard_pillars_8")),
        ("Top-funnel", *get_s2("flared_funnel_8")),
        ("Fine-flared", *get_w2("fine_flared_4x4", 0.25)),
        ("SEI1 (dual)", *get_w2("hourglass_dual_flared_4x4", 0.25)),
    ]
    xc = np.arange(len(cmp_rows))
    b_asr = ax_a_cmp.bar(xc - 0.18, [r[1] for r in cmp_rows], width=0.35,
                         color=COMPOSITE_COLORS["lif_matrix"], edgecolor=ACCENT["ink"], lw=0.8)
    ax_a_cmp.axhline(10.0, color=ACCENT["lif_dark"], ls="--", lw=0.8)
    ax_a_cmp.set_ylabel("ASR (Ω cm$^2$)", color=ACCENT["lif_dark"], fontsize=7.6)
    ax_a_cmp.set_ylim(0, 19.8)
    ax_a_cmp.set_xticks(xc)
    ax_a_cmp.set_xticklabels([r[0] for r in cmp_rows], rotation=18, fontsize=5.9)

    ax_a_r = ax_a_cmp.twinx()
    ax_a_r.spines["top"].set_visible(False)
    ax_a_r.tick_params(direction="in", colors=ACCENT["nitride_dark"], labelsize=7.0)
    b_jpk = ax_a_r.bar(xc + 0.18, [r[2] for r in cmp_rows], width=0.35,
                       color=COMPOSITE_COLORS["beta_li3n"], edgecolor=ACCENT["ink"], lw=0.8)
    ax_a_r.axhline(7.0, color=ACCENT["coral_alert"], ls=":", lw=0.95)
    ax_a_r.set_ylabel("Li $J_{\\mathrm{peak}}/J_{\\mathrm{mean}}$", color=ACCENT["nitride_dark"], fontsize=7.4)
    ax_a_r.set_ylim(0, 24.0)
    ax_a_cmp.legend([b_asr, b_jpk], ["ASR (≤10)", "Li $J_{\\mathrm{pk}}/J_m$ (≤7)"], loc="upper right", fontsize=5.5, handlelength=1.1)

    # --- Middle Row (b): Left = Flux Hotspots; Right = Orientation Peel Mechanics ---
    ax_b_flux = fig.add_axes([0.045, 0.365, 0.420, 0.255])
    ax_b_flux.set_axis_off()
    panel_label(ax_b_flux, "b", x=-0.04, y=1.02)

    f_ff = np.load(v31_dir / "inlet_fine_flared_4x4.npz")["relative_Flux"]
    f_hg = np.load(v31_dir / "inlet_hourglass_dual_flared_4x4.npz")["relative_Flux"]
    vmax_f = float(max(f_ff.max(), f_hg.max()))

    for fi, (fld, f_lbl) in enumerate([(f_ff, "Top-flared (peak 18.8×)"), (f_hg, "Dual-flared SEI1 (peak 5.9×)")]):
        sub_f = ax_b_flux.inset_axes([fi * 0.515, 0.25, 0.475, 0.72])
        im = sub_f.imshow(fld, origin="lower", cmap=CMAP_FLUX, vmin=0, vmax=vmax_f, extent=(0, 80, 0, 80))
        style_closed_2d_ax(sub_f)
        sub_f.set_xticks([])
        sub_f.set_yticks([])
        sub_f.plot([6, 26], [7, 7], color=ACCENT["ink"], lw=2.1)
        sub_f.text(16, 10, "20 nm", ha="center", va="bottom", fontsize=5.6, color=ACCENT["ink"])
        ax_b_flux.text(fi * 0.515 + 0.237, 0.175, f_lbl, ha="center", va="center", fontsize=6.0, color=ACCENT["ink"], transform=ax_b_flux.transAxes)

    cax_f = ax_b_flux.inset_axes([0.08, 0.045, 0.84, 0.055])
    cb_f = fig.colorbar(im, cax=cax_f, orientation="horizontal")
    cb_f.set_ticks([0, 6, 12, 18])
    cb_f.ax.tick_params(labelsize=5.8, length=2, pad=1)
    cb_f.set_label("Li-contact flux $J_z / J_{\\mathrm{mean}}$", fontsize=6.1, labelpad=1)

    ax_b_peel = fig.add_axes([0.565, 0.375, 0.410, 0.245])
    style_closed_2d_ax(ax_b_peel)

    deb_data = json.loads((ad / "wave3_shard0_debonding_64cube.json").read_text())["results"]
    orient_cases = [
        ("hourglass_dual_flared_4x4_LiF_001", "SEI1\nLiF [001]", ACCENT["coral_alert"]),
        ("hourglass_dual_flared_4x4_LiF_VRH", "SEI1\nLiF VRH", COMPOSITE_COLORS["protective"]),
        ("hourglass_coreshell_SG31_6p25_LiF111", "Core–shell\nLiF [111]", COMPOSITE_COLORS["organic_outer"]),
        ("hourglass_dual_flared_4x4_LiF111", "SEI1\nLiF [111]", ACCENT["outer_dark"]),
    ]
    peel_vals, ez_vals = [], []
    for bp_key, _, _ in orient_cases:
        rec = next(x for x in deb_data if x["blueprint"] == bp_key)
        p95 = rec["load_cases"]["plating_compression_1GPa"]["interfacial_debonding"]["heterophase_pairs"]["0_1"]["peel_tension_p95_GPa"] * 1000.0
        peel_vals.append(p95)
        ez_vals.append(rec["E_xyz_GPa"][2])

    xo = np.arange(len(orient_cases))
    ax_b_peel.bar(xo, peel_vals, width=0.52, color=[c[2] for c in orient_cases], edgecolor=ACCENT["ink"], lw=0.85)
    ax_b_peel.axhline(50.0, color=ACCENT["outer_dark"], ls="--", lw=1.0)
    ax_b_peel.text(3.44, 54.5, "G6 gate (50 MPa)", ha="right", va="bottom", fontsize=5.7, color=ACCENT["outer_dark"])
    for xi, (pv, ev) in enumerate(zip(peel_vals, ez_vals)):
        if pv < 40.0:
            ax_b_peel.text(xi, pv * 0.48, f"{pv:.1f}\n($E_z$={ev:.0f})", ha="center", va="center", fontsize=5.4, color="white")
        else:
            ax_b_peel.text(xi, pv + 4.5, f"{pv:.1f}\n($E_z$={ev:.0f})", ha="center", va="bottom", fontsize=5.5, color=ACCENT["ink"])
    ax_b_peel.set_xticks(xo)
    ax_b_peel.set_xticklabels([c[1] for c in orient_cases], fontsize=6.0)
    ax_b_peel.set_ylim(0, 208)
    ax_b_peel.set_ylabel("Compressive peel $T_{\\mathrm{p95}}$ (MPa)")
    ax_b_peel.text(0.97, 0.94, "1 GPa stack compression", ha="right", va="top",
                   transform=ax_b_peel.transAxes, fontsize=5.6, color=ACCENT["slate"])

    # --- Bottom Row: c1 (Phase Diagram), c2 (Dimensionless Lambda), d (Sobol Variance Shares) ---
    ax_c = fig.add_axes([0.075, 0.065, 0.240, 0.235])
    style_closed_2d_ax(ax_c)
    panel_label(ax_c, "c", x=-0.22, y=1.03)

    cal = json.loads((ad / "wave3_shard2_experimental_calibration_atlas.json").read_text())["topologies"]
    hg_recs = cal["hourglass_dual_flared_4x4"]["records"]
    occs = sorted(set(r["occ"] for r in hg_recs))
    sigs = sorted(set(r["sigma_outer_S_cm"] for r in hg_recs))
    grid_asr = np.array([[np.median([r["ASR_ohm_cm2"] for r in hg_recs if r["sigma_outer_S_cm"] == sv and r["occ"] == cv])
                          for cv in occs] for sv in sigs])

    occ_pct = np.array(occs) * 100.0
    sig_uS = np.array(sigs) * 1e6
    ax_c.contourf(occ_pct, sig_uS, grid_asr, levels=np.linspace(3.5, 20.0, 14), cmap=CMAP_PHASE_WINDOW, extend="both")
    cs10 = ax_c.contour(occ_pct, sig_uS, grid_asr, levels=[10.0], colors=[ACCENT["ink"]], linewidths=1.5)
    ax_c.clabel(cs10, fmt="SEI1 10 Ω", fontsize=5.6)

    st_recs = cal["standard_pillars_8"]["records"]
    grid_st = np.array([[np.median([r["ASR_ohm_cm2"] for r in st_recs if r["sigma_outer_S_cm"] == sv and r["occ"] == cv])
                         for cv in occs] for sv in sigs])
    ax_c.contour(occ_pct, sig_uS, grid_st, levels=[10.0], colors=[ACCENT["lif_dark"]], linestyles="--", linewidths=1.25)
    ax_c.text(3, 3.1, "SEI1 feasible\n(ASR ≤ 10)", fontsize=5.6, color="white")
    ax_c.text(14, 2.05, "Dashed:\nStraight 10 Ω", fontsize=5.3, color=ACCENT["ink"],
              bbox=dict(boxstyle="round,pad=0.12", facecolor="white", alpha=0.75, edgecolor="none"))
    ax_c.set_xlabel("Outlet clogging (%)")
    ax_c.set_ylabel("Outer $\\sigma_{\\mathrm{wet}}$ ($10^{-6}$ S cm$^{-1}$)")

    ax_lam = fig.add_axes([0.405, 0.065, 0.235, 0.235])
    style_closed_2d_ax(ax_lam)

    for topo_k, disp_l, col_l, mk_l in [
        ("standard_pillars_8", "Straight pillars", COMPOSITE_COLORS["lif_matrix"], "o"),
        ("hourglass_dual_flared_4x4", "Dual-flared SEI1", COMPOSITE_COLORS["beta_li3n"], "^"),
    ]:
        recs_t = cal[topo_k]["records"]
        R_ch = 80e-7 / (0.125 * np.array([r["sigma_beta_S_cm"] for r in recs_t]))
        R_ex = 20e-7 / np.array([r["sigma_outer_S_cm"] for r in recs_t]) + 2.0 * np.array([r["r_int_ohm_cm2"] for r in recs_t])
        lam = R_ex / R_ch
        asr_norm = np.array([r["ASR_ohm_cm2"] for r in recs_t]) / R_ch
        bins_l = np.geomspace(lam.min() * 0.99, lam.max() * 1.01, 9)
        bx, by, blo, bhi = [], [], [], []
        for b0, b1 in zip(bins_l[:-1], bins_l[1:]):
            m_b = (lam >= b0) & (lam < b1)
            if np.sum(m_b) >= 3:
                bx.append(np.sqrt(b0 * b1))
                by.append(np.median(asr_norm[m_b]))
                blo.append(np.percentile(asr_norm[m_b], 25))
                bhi.append(np.percentile(asr_norm[m_b], 75))
        ax_lam.loglog(bx, by, marker=mk_l, color=ACCENT["nitride_dark"] if "SEI1" in disp_l else ACCENT["lif_dark"],
                      lw=1.35, ms=4.2, label=disp_l)
        ax_lam.fill_between(bx, blo, bhi, color=col_l, alpha=0.28)

    lam_ref = np.geomspace(0.3, 75, 50)
    ax_lam.loglog(lam_ref, 1.0 + lam_ref, "k:", lw=0.9, label="$1 + \\Lambda$ limit")
    ax_lam.axvline(3.0, color=ACCENT["ochre_dark"], ls="--", lw=0.85)
    ax_lam.text(3.5, 1.45, "$\\Lambda > 3$:\ninterface-limited", fontsize=5.3, color=ACCENT["ochre_dark"])
    ax_lam.set_xlabel("$\\Lambda = (R_{\\mathrm{outer}} + R_{\\mathrm{int}}) / R_{\\mathrm{ch}}$")
    ax_lam.set_ylabel("$\\mathrm{ASR} / R_{\\mathrm{ch}}$")
    ax_lam.legend(loc="upper left", fontsize=5.3, handlelength=1.2)

    ax_d = fig.add_axes([0.765, 0.065, 0.215, 0.235])
    style_closed_2d_ax(ax_d)
    panel_label(ax_d, "d", x=-0.38, y=1.03)

    factors = [
        ("r_int_ohm_cm2", "Contact $R_{\\mathrm{int}}$"),
        ("sigma_outer_S_cm", "Wet outer $\\sigma$"),
        ("occ", "Clogging"),
        ("sigma_beta_S_cm", "Channel $\\sigma_{\\beta}$"),
    ]
    yd = np.arange(len(factors))
    sh_st = [cal["standard_pillars_8"]["first_order_variance_share"][k] * 100.0 for k, _ in factors]
    sh_hg = [cal["hourglass_dual_flared_4x4"]["first_order_variance_share"][k] * 100.0 for k, _ in factors]

    ax_d.barh(yd - 0.18, sh_st, height=0.34, color=COMPOSITE_COLORS["lif_matrix"],
              edgecolor=ACCENT["ink"], lw=0.75, label="Straight (90.4% extr.)")
    ax_d.barh(yd + 0.18, sh_hg, height=0.34, color=COMPOSITE_COLORS["organic_outer"],
              edgecolor=ACCENT["ink"], lw=0.75, label="SEI1 (64.8% pass)")
    for yi, (vs, vh) in enumerate(zip(sh_st, sh_hg)):
        ax_d.text(vs + 0.8, yi - 0.18, f"{vs:.1f}%", va="center", fontsize=5.2, color=ACCENT["lif_dark"])
        ax_d.text(vh + 0.8, yi + 0.18, f"{vh:.1f}%", va="center", fontsize=5.2, color=ACCENT["outer_dark"])

    ax_d.set_yticks(yd)
    ax_d.set_yticklabels([lbl for _, lbl in factors], fontsize=5.9)
    ax_d.set_xlim(0, 62.0)
    ax_d.set_xlabel("ASR variance share (%)")
    ax_d.invert_yaxis()
    ax_d.legend(loc="upper right", bbox_to_anchor=(0.99, 0.42), fontsize=5.0, handlelength=0.95)

    save_v3_plate(fig, FIG_DIR, "Figure_4")
    print("Saved Python-3D Studio Figure_4")


# ==============================================================================
# FIGURE 5: Retrosynthetic Inference from Target SEI to Electrolyte & Formation
# ==============================================================================
def build_figure_5():
    retro_target = json.loads((RETRO_DIR / "spatial_retro_target_20261126.json").read_text(encoding="utf-8"))
    water_surv = json.loads((REPO_ROOT / "retrosynthesis" / "gassing_water_channel_survival_20261127.json").read_text(encoding="utf-8"))
    box_rdf = json.loads((FIG_DIR / "fig5_box_rdf.json").read_text(encoding="utf-8"))

    fig = plt.figure(figsize=(DOUBLE_COL_W, 8.65))

    # --- Panel a: 5-Level Retrosynthesis Framework ---
    ax_a = fig.add_axes([0.04, 0.858, 0.94, 0.115])
    ax_a.set_axis_off()
    panel_label(ax_a, "a", x=-0.02, y=1.02)

    retro_nodes = [
        ("1. Target SEI1", "80 nm inner + 20 nm outer\n87.5% LiF · 12.5% β-Li$_3$N", "#EDF4FA", ACCENT["lif_dark"]),
        ("2. Phase Inventory", "693.7 nmol cm$^{-2}$ LiF\n48.1 nmol cm$^{-2}$ β-Li$_3$N", "#F1EDF9", ACCENT["nitride_dark"]),
        ("3. Reaction Network", "FSI$^-$ / PF$_6^-$ / NO$_3^-$ / N-source\nCompeting Li$_2$O & HF paths", "#FBF2EA", ACCENT["ochre_dark"]),
        ("4. MILP Constraints", "Dense volume closure\nLi$_2$O ≤ 5 vol%; H$_2$O ≤ 10 ppm", "#FDECEC", ACCENT["coral_alert"]),
        ("5. Staged Route A", "Pre-anchored β-Li$_3$N →\nanion LiF infill → wet seal", "#EBF5F0", ACCENT["outer_dark"]),
    ]
    for ri, (rt, rb, rbg, rbd) in enumerate(retro_nodes):
        rx0 = ri * 0.203
        rw = 0.189
        ax_a.add_patch(FancyBboxPatch((rx0, 0.06), rw, 0.88, boxstyle="round,pad=0.008,rounding_size=0.02",
                                      facecolor=rbg, edgecolor=rbd, lw=1.0, transform=ax_a.transAxes))
        ax_a.text(rx0 + rw * 0.5, 0.72, rt, ha="center", va="center", fontsize=6.5, color=rbd, transform=ax_a.transAxes)
        ax_a.text(rx0 + rw * 0.5, 0.33, rb, ha="center", va="center", fontsize=5.5, color=ACCENT["ink"],
                  linespacing=1.18, transform=ax_a.transAxes)
        if ri < 4:
            ax_a.annotate("", xy=((ri + 1) * 0.203 - 0.002, 0.50), xytext=(rx0 + rw + 0.002, 0.50),
                          xycoords="axes fraction", arrowprops=dict(arrowstyle="-|>,head_width=0.18,head_length=0.28", color=ACCENT["ink"], lw=1.0))

    # --- Panel b: 3D MD Periodic Box + Solvation Shells + Box RDF + Speciation ---
    ax_b_md = fig.add_axes([0.025, 0.560, 0.415, 0.255])
    ax_b_md.set_axis_off()
    panel_label(ax_b_md, "b", x=-0.02, y=1.02)

    pdb_dir = REPO_ROOT / "structures" / "md_solvation_benchmarks"
    box_rgb, box_px = render_md_periodic_box_studio(pdb_dir / "lifsi_dme_B02_box.xyz", width=340, height=310)
    c1_rgb, c1_px = render_md_cluster_studio(pdb_dir / "lifsi_dme_cluster_f90000.pdb", width=290, height=290, span_A=11.8)
    c2_rgb, c2_px = render_md_cluster_studio(pdb_dir / "lipf6_ecdmc_cluster_f90000.pdb", width=290, height=290, span_A=11.8)

    md_cards = [
        (0.0, 0.375, box_rgb, box_px, 340.0, "5 Å", 5.0, "Periodic MD Box\n(2,340 atoms)"),
        (0.388, 0.298, c1_rgb, c1_px, 290.0, "2 Å", 2.0, "LiFSI / DME\n(CIP / AGG)"),
        (0.698, 0.298, c2_rgb, c2_px, 290.0, "2 Å", 2.0, "LiPF$_6$ / EC–DMC\n(SSIP shell)"),
    ]
    for mx0, mw0, m_img, m_px, m_wpx, s_txt, s_A, m_lbl in md_cards:
        ax_b_md.add_patch(FancyBboxPatch((mx0, 0.02), mw0, 0.95, boxstyle="round,pad=0.004,rounding_size=0.018",
                                         facecolor="#FFFFFF", edgecolor="#D5DFEA", lw=0.8, transform=ax_b_md.transAxes))
        sub_m = ax_b_md.inset_axes([mx0 + 0.01, 0.24, mw0 - 0.02, 0.71])
        sub_m.imshow(m_img)
        sub_m.set_axis_off()
        bf = min(0.36, (s_A * m_px) / m_wpx)
        ax_b_md.plot([mx0 + 0.025, mx0 + 0.025 + bf * (mw0 - 0.04)], [0.20, 0.20], color=ACCENT["ink"], lw=2.0, transform=ax_b_md.transAxes)
        ax_b_md.text(mx0 + 0.025, 0.22, s_txt, fontsize=5.3, color=ACCENT["ink"], transform=ax_b_md.transAxes)
        ax_b_md.text(mx0 + mw0 * 0.5, 0.095, m_lbl, ha="center", va="center", fontsize=5.35, linespacing=1.14, color=ACCENT["ink"], transform=ax_b_md.transAxes)

    ax_b_rdf = fig.add_axes([0.505, 0.575, 0.205, 0.230])
    style_closed_2d_ax(ax_b_rdf)
    r_A = np.array(box_rdf["r_A"])
    ax_b_rdf.plot(r_A, box_rdf["g_Li_O_DME"], "-", color=ACCENT["lif_dark"], lw=1.45, label="Li–O (DME)")
    ax_b_rdf.plot(r_A, box_rdf["g_Li_O_FSI"], "-", color=ACCENT["coral_alert"], lw=1.45, label="Li–O (FSI$^-$)")
    ax_b_rdf.plot(r_A, box_rdf["g_Li_F_FSI"], "--", color=ACCENT["nitride_dark"], lw=1.2, label="Li–F (FSI$^-$)")
    ax_b_rdf.axvline(2.80, color=ACCENT["slate"], ls=":", lw=0.85)
    ax_b_rdf.set_xlim(1.5, 5.8)
    ax_b_rdf.set_ylim(0, 4.1)
    ax_b_rdf.set_xlabel("$r$ (Å)")
    ax_b_rdf.set_ylabel("Box $g(r)$")
    ax_b_rdf.legend(loc="upper right", fontsize=5.1, handlelength=1.1)

    ax_b_sp = fig.add_axes([0.785, 0.575, 0.195, 0.230])
    style_closed_2d_ax(ax_b_sp)
    solv_sys = [
        ("LiPF$_6$\nEC-DMC", 83.5, 16.5, 0.0),
        ("Dilute\nether", 73.9, 26.1, 0.0),
        ("Conc.\nLiFSI", 15.1, 36.5, 48.4),
        ("LHCE\nLiFSI", 14.2, 28.5, 57.3),
    ]
    xs_s = np.arange(len(solv_sys))
    ssip_v = np.array([s[1] for s in solv_sys])
    cip_v = np.array([s[2] for s in solv_sys])
    agg_v = np.array([s[3] for s in solv_sys])
    ax_b_sp.bar(xs_s, ssip_v, width=0.56, color=COMPOSITE_COLORS["lif_matrix"], edgecolor=ACCENT["ink"], lw=0.7, label="SSIP")
    ax_b_sp.bar(xs_s, cip_v, bottom=ssip_v, width=0.56, color=COMPOSITE_COLORS["protective"], edgecolor=ACCENT["ink"], lw=0.7, label="CIP")
    ax_b_sp.bar(xs_s, agg_v, bottom=ssip_v + cip_v, width=0.56, color=COMPOSITE_COLORS["beta_li3n"], edgecolor=ACCENT["ink"], lw=0.7, label="AGG")
    ax_b_sp.set_xticks(xs_s)
    ax_b_sp.set_xticklabels([s[0] for s in solv_sys], fontsize=5.1)
    ax_b_sp.set_ylim(0, 118)
    ax_b_sp.set_ylabel("Solvation (%)")
    ax_b_sp.legend(loc="upper center", ncol=3, fontsize=4.9, columnspacing=0.4, handlelength=0.8, bbox_to_anchor=(0.5, 1.01))

    # --- Panel c: MILP Volume Budget & H2O Channel Survival ---
    ax_c_vol = fig.add_axes([0.080, 0.285, 0.385, 0.215])
    style_closed_2d_ax(ax_c_vol)
    panel_label(ax_c_vol, "c", x=-0.16, y=1.03)

    rt_c = retro_target["routes"]["C"]
    h_lif, h_beta = 70.0, 10.0
    h_li2o_nitrate = rt_c["nominal_Li2O_nmol_cm2"] * 14.8966 * 0.01

    routes_cmp = ["Target SEI1\nbudget", "Nitrate-only\n(all retained)", "Staged Route A\n(≤5% byproduct)"]
    xr = np.arange(3)
    lif_h = [h_lif, h_lif, h_lif - 2.0]
    beta_h = [h_beta, h_beta, h_beta]
    ox_h = [0.0, h_li2o_nitrate, 2.0]

    ax_c_vol.bar(xr, lif_h, width=0.48, color=COMPOSITE_COLORS["lif_matrix"], edgecolor=ACCENT["ink"], lw=0.8, label="LiF (693.7 nmol cm$^{-2}$)")
    ax_c_vol.bar(xr, beta_h, bottom=lif_h, width=0.48, color=COMPOSITE_COLORS["beta_li3n"], edgecolor=ACCENT["ink"], lw=0.8, label="β-Li$_3$N (48.1 nmol cm$^{-2}$)")
    ax_c_vol.bar(xr, ox_h, bottom=np.array(lif_h) + np.array(beta_h), width=0.48, color=ATOM_COLORS["O"], edgecolor=ACCENT["ink"], lw=0.8, label="Li$_2$O coproduct")
    ax_c_vol.axhline(84.0, color=ACCENT["coral_alert"], ls="--", lw=1.0)
    ax_c_vol.text(2.38, 86.2, "80 nm + 5% cap", ha="right", fontsize=5.4, color=ACCENT["coral_alert"])
    ax_c_vol.annotate(f"144.2 nmol cm$^{{-2}}$ Li$_2$O\n(+{h_li2o_nitrate:.1f} nm excess!)",
                      xy=(1, 101.5), xytext=(1.32, 107.0),
                      arrowprops=dict(arrowstyle="->", color=ACCENT["coral_alert"], lw=0.9),
                      fontsize=5.4, color=ACCENT["coral_alert"])
    ax_c_vol.set_xlim(-0.52, 2.52)
    ax_c_vol.set_xticks(xr)
    ax_c_vol.set_xticklabels(routes_cmp, fontsize=5.8)
    ax_c_vol.set_ylim(0, 128)
    ax_c_vol.set_ylabel("Dense film thickness (nm)")
    ax_c_vol.legend(loc="upper left", fontsize=5.2, handlelength=1.1)

    ax_c_h2o = fig.add_axes([0.575, 0.285, 0.405, 0.215])
    style_closed_2d_ax(ax_c_h2o)

    ceil_rows = water_surv["critical_water_ceilings_by_electrolyte_loading"]
    el_load = np.array([r["electrolyte_uL_cm2"] for r in ceil_rows])
    ppm_hf = np.array([r["max_water_ppm_against_25pct_HF_outlet_plugging"] for r in ceil_rows])
    ppm_ox = np.array([r["max_water_ppm_against_5volpct_Li2O_LiH_accumulation"] for r in ceil_rows])
    ppm_dir = np.array([r["max_water_ppm_against_25pct_direct_H2O_hydrolysis"] for r in ceil_rows])

    ax_c_h2o.fill_between(el_load, 0, ppm_ox, color="#EBF5F0", alpha=0.68, label="Safe survival window")
    ax_c_h2o.plot(el_load, ppm_dir, "s--", color=ACCENT["lif_dark"], lw=1.2, ms=3.6, label="25% hydrolysis limit")
    ax_c_h2o.plot(el_load, ppm_hf, "^-", color=ACCENT["ochre_dark"], lw=1.3, ms=3.8, label="25% HF plugging limit")
    ax_c_h2o.plot(el_load, ppm_ox, "o-", color=ACCENT["coral_alert"], lw=1.5, ms=4.0, label="Strict 5 vol% Li$_2$O/LiH")
    ax_c_h2o.axvline(25.0, color=ACCENT["ink"], ls=":", lw=0.9)
    ax_c_h2o.scatter([25.0], [9.79], s=50, color=ACCENT["coral_alert"], edgecolors=ACCENT["ink"], zorder=5)
    ax_c_h2o.annotate("25 μL cm$^{-2}$ cell:\nH$_2$O ≤ 9.8 ppm", xy=(25.0, 9.79), xytext=(26.8, 62.0),
                      arrowprops=dict(arrowstyle="->", color=ACCENT["ink"], lw=0.9),
                      fontsize=5.6, color=ACCENT["ink"])
    ax_c_h2o.set_xlim(2, 42)
    ax_c_h2o.set_ylim(0, 192)
    ax_c_h2o.set_xlabel("Electrolyte loading (μL cm$^{-2}$)")
    ax_c_h2o.set_ylabel("Max allowable H$_2$O (ppm)")
    ax_c_h2o.legend(loc="upper right", fontsize=5.2, handlelength=1.2)

    # --- Panel d: 4x Python-3D Studio Ray-Casted Stepwise Synthesis vs Matched Control Blocks ---
    ax_d = fig.add_axes([0.04, 0.025, 0.94, 0.215])
    ax_d.set_axis_off()
    panel_label(ax_d, "d", x=-0.02, y=1.02)

    steps_5d = [
        ("Step I: Controlled Nitridation", "Clean Li$^0$ + N-source (≤10 ppm H$_2$O)", "48.1 nmol cm$^{-2}$ anchored β-Li$_3$N", "step1_nitride"),
        ("Step II: Selective Fluorination", "AGG-rich LiFSI/ether lateral infill", "693.7 nmol cm$^{-2}$ [111]-enriched LiF", "step2_infill"),
        ("Step III: Compliant Outer Seal", "In-situ oligomer/polymer top coat", "10–20 nm wet seal (σ ≥ 10$^{-6}$ S cm$^{-1}$)", "step3_full"),
        ("Matched Control (No Scaffold)", "Identical fluorination + outer coat", "Dense LiF without β-Li$_3$N channels", "control_dense"),
    ]
    for si, (st_h, st_mid, st_bot, mode_k) in enumerate(steps_5d):
        x0 = si * 0.253
        cw = 0.238
        is_ctrl = (mode_k == "control_dense")
        ax_d.add_patch(FancyBboxPatch((x0, 0.01), cw, 0.97, boxstyle="round,pad=0.006,rounding_size=0.02",
                                      facecolor="#FFF8F6" if is_ctrl else "#FFFFFF",
                                      edgecolor=ACCENT["coral_alert"] if is_ctrl else ACCENT["lif_dark"],
                                      lw=0.95, transform=ax_d.transAxes))
        ax_d.text(x0 + cw * 0.5, 0.91, st_h, ha="center", va="center",
                  fontsize=5.85, color=ACCENT["coral_alert"] if is_ctrl else ACCENT["ink"], transform=ax_d.transAxes)

        st_rgb = render_sei_stage_block_studio(mode_k, width=340, height=240, elev=22.0, azim=-46.0)
        sub_st = ax_d.inset_axes([x0 + 0.014, 0.24, cw - 0.028, 0.61])
        sub_st.imshow(st_rgb)
        sub_st.set_axis_off()

        ax_d.text(x0 + cw * 0.5, 0.165, st_mid, ha="center", va="center", fontsize=5.15, color=ACCENT["slate"], transform=ax_d.transAxes)
        ax_d.text(x0 + cw * 0.5, 0.068, st_bot, ha="center", va="center", fontsize=5.2,
                  color=ACCENT["coral_alert"] if is_ctrl else ACCENT["outer_dark"], transform=ax_d.transAxes)
        if si < 2:
            ax_d.annotate("", xy=((si + 1) * 0.253 - 0.002, 0.54), xytext=(x0 + cw + 0.002, 0.54),
                          xycoords="axes fraction", arrowprops=dict(arrowstyle="-|>,head_width=0.18,head_length=0.26", color=ACCENT["ink"], lw=1.05))

    save_v3_plate(fig, FIG_DIR, "Figure_5")
    print("Saved Python-3D Studio Figure_5")


# ==============================================================================
# FIGURE 6: Experimental Realization and Electrochemical Validation Blueprint
# ==============================================================================
def build_figure_6():
    fig = plt.figure(figsize=(DOUBLE_COL_W, 7.55))

    fig.text(0.515, 0.972,
             "Planned Experimental Realization & Validation Blueprint  ·  Zero Simulated Data Curves Shown",
             ha="center", va="center", fontsize=7.4, color=ACCENT["ink"])

    # --- Top Row (a): Three-State Python-3D Architectural Comparison (Spontaneous vs Control vs Staged SEI1) ---
    ax_top = fig.add_axes([0.045, 0.695, 0.930, 0.245])
    ax_top.set_axis_off()
    panel_label(ax_top, "a", x=-0.02, y=1.00)

    three_states = [
        ("State 1: Spontaneous Mosaic SEI", "Random electrolyte decomposition\nLi$_2$O chunks · high peel · Li$^0$ dendrites", "spontaneous", ACCENT["coral_alert"], "#FFF8F6"),
        ("State 2: Scaffold-Free Control", "Co-processed fluorination + wet coat\nDense LiF without β-Li$_3$N channels (high ASR)", "control_dense", ACCENT["ochre_dark"], "#FBF6F0"),
        ("State 3: Staged Target SEI1", "Pre-anchored β-Li$_3$N + [111]-LiF + wet seal\nSatisfies all XSEI gates G1–G7", "step3_full", ACCENT["outer_dark"], "#F3FAF7"),
    ]
    for idx_s, (st_title, st_sub, st_mode, bd_c, bg_c) in enumerate(three_states):
        sx0 = idx_s * 0.338
        sw0 = 0.322
        ax_top.add_patch(FancyBboxPatch((sx0, 0.02), sw0, 0.95, boxstyle="round,pad=0.005,rounding_size=0.02",
                                        facecolor=bg_c, edgecolor=bd_c, lw=1.05, transform=ax_top.transAxes))
        ax_top.text(sx0 + sw0 * 0.5, 0.90, st_title, ha="center", va="center", fontsize=6.2, color=bd_c, transform=ax_top.transAxes)
        s_rgb = render_sei_stage_block_studio(st_mode, width=360, height=250, elev=22.0, azim=-46.0)
        sub_3 = ax_top.inset_axes([sx0 + 0.02, 0.24, sw0 - 0.04, 0.60])
        sub_3.imshow(s_rgb)
        sub_3.set_axis_off()
        ax_top.text(sx0 + sw0 * 0.5, 0.12, st_sub, ha="center", va="center", fontsize=5.2,
                    linespacing=1.16, color=ACCENT["ink"], transform=ax_top.transAxes)

    # --- Bottom 2x2 Grid: Panels a, b, c, d Validation Protocol Matrix ---
    gs = fig.add_gridspec(
        2, 2,
        left=0.055, right=0.975, top=0.655, bottom=0.065,
        hspace=0.26, wspace=0.20
    )

    panels_6 = [
        ("b", "3D Architecture & Cryo-EM Verification", "#EDF4FA", ACCENT["lif_dark"], [
            ("Characterization:", "Cryo-FIB cross-section + Cryo-HRTEM / EELS mapping"),
            ("Target SEI1 observables:", "70–85 nm LiF inner + 10–20 nm organic outer; spanning β-Li$_3$N"),
            ("Orientation check:", "SAED / FFT indexing of [111] vs random LiF grain texture"),
            ("3-State comparison:", "Spontaneous SEI  vs  Scaffold-free control  vs  Staged SEI1"),
        ]),
        ("c", "Depth-Resolved Phase & Byproduct Inventory", "#F1EDF9", ACCENT["nitride_dark"], [
            ("Characterization:", "Ar$^+$-sputtered XPS depth profiling (F 1s, N 1s, O 1s, Li 1s) + GIXRD"),
            ("Stoichiometric check:", "Retained β-Li$_3$N (~12.5 vol%) without top-crown LiF capping"),
            ("Byproduct gate (G7):", "Verify O 1s Li$_2$O / LiOH fraction ≤ 5 vol% (vs LiNO$_3$ excess)"),
            ("Moisture QC log:", "Karl Fischer electrolyte H$_2$O ≤ 10 ppm before & after assembly"),
        ]),
        ("d", "Quantitative XSEI Property Acceptance (G1–G6)", "#EBF5F0", ACCENT["outer_dark"], [
            ("G1 Ionic transport:", "Symmetric blocking/Li EIS → interphase ASR ≤ 10 Ω cm$^2$"),
            ("G2 & G3 Mechanics:", "Liquid-cell peak-force AFM → $E_{\\mathrm{wet}}$ ≤ 55 GPa, $E_{\\mathrm{inner}}$ ≥ 100 GPa"),
            ("G4 Electronic block:", "Potentiostatic polarization (0.1 V) → $J_e$ ≤ 10$^{-5}$ A cm$^{-2}$"),
            ("G5 & G6 Integrity:", "Post-plating cryo-SEM Li flatness & scratch/peel resistance"),
        ]),
        ("e", "Electrochemical Cell Validation Matrix", "#FBF2EA", ACCENT["ochre_dark"], [
            ("Coulombic efficiency:", "Li || Cu modified Aurbach protocol (1 & 3 mA cm$^{-2}$, 1 mAh cm$^{-2}$)"),
            ("Critical current & η:", "Li || Li symmetric stepped-$J$ & long-term overpotential stability"),
            ("Lean-electrolyte full cell:", "Li (50 μm) || NMC811 at 25 μL cm$^{-2}$ (N/P ≤ 2.5) cycle retention"),
            ("Statistical rigor:", "n ≥ 4 independent coin cells per group (Target SEI1 vs Control)"),
        ]),
    ]

    for idx, (let, heading, bg_hex, bd_hex, rows_txt) in enumerate(panels_6):
        ax = fig.add_subplot(gs[idx // 2, idx % 2])
        style_closed_2d_ax(ax)
        ax.set_xticks([])
        ax.set_yticks([])
        ax.set_facecolor(bg_hex)
        for s in ax.spines.values():
            s.set_color(bd_hex)
            s.set_linewidth(1.15)
        panel_label(ax, let, x=-0.06, y=1.02)

        ax.add_patch(Rectangle((0.0, 0.81), 1.0, 0.19, facecolor=bd_hex, transform=ax.transAxes))
        ax.text(0.035, 0.905, heading, color="white", fontsize=6.9, va="center", transform=ax.transAxes)

        for ri, (k_bold, v_desc) in enumerate(rows_txt):
            yy = 0.66 - ri * 0.195
            ax.add_patch(FancyBboxPatch((0.03, yy - 0.065), 0.94, 0.155,
                                        boxstyle="round,pad=0.004,rounding_size=0.018",
                                        facecolor="white", edgecolor="#D5DFEA", lw=0.65, transform=ax.transAxes))
            ax.text(0.05, yy + 0.038, k_bold, color=bd_hex, fontsize=5.85, va="center", transform=ax.transAxes)
            ax.text(0.05, yy - 0.025, v_desc, color=ACCENT["ink"], fontsize=5.45, va="center", transform=ax.transAxes)

    fig.text(0.515, 0.020,
             "Planned measurements  ·  Target staged SEI1 process vs. single co-processed scaffold-free control",
             ha="center", va="center", fontsize=6.6, color=ACCENT["slate"])

    save_v3_plate(fig, FIG_DIR, "Figure_6")
    print("Saved Python-3D Studio Figure_6")


# ==============================================================================
# SI FIGURE S1: 36-Formula Database Completeness Matrix
# ==============================================================================
def build_si_figure_s1():
    db = sqlite3.connect(str(REPO_ROOT / "data" / "sei_crystal_phases.sqlite"))
    formulas_36 = [r[0] for r in db.execute("SELECT formula FROM target_formula ORDER BY category, formula").fetchall()]

    cols = [
        "Ordered CIF\nadmitted",
        "Level-1 parent\nrelaxation",
        "Electronic\nband gap",
        "6×6 Elastic\ntensor C$_{ij}$",
        "Vacancy /\nCI-NEB path",
        "Surface /\nLi reaction",
    ]
    mat = np.zeros((len(formulas_36), len(cols)), dtype=int)

    for fi, form in enumerate(formulas_36):
        sps = db.execute("SELECT id, status FROM single_phase WHERE formula = ?", (form,)).fetchall()
        sp_ids = [s[0] for s in sps]
        if any(s[1] == "ordered_level0_only" for s in sps):
            mat[fi, 0] = 3
        elif sps:
            mat[fi, 0] = -1

        if not sp_ids:
            continue
        ph = ",".join("?" * len(sp_ids))
        reqs = db.execute(f"SELECT level, status FROM calculation_request WHERE single_phase_id IN ({ph})", sp_ids).fetchall()
        recs = db.execute(f"SELECT id, calculation_type FROM calculation_record WHERE single_phase_id IN ({ph})", sp_ids).fetchall()
        obs = db.execute(f"""
            SELECT o.quantity, o.multiobjective_ranking_admitted, o.quality_scope
            FROM property_observation o JOIN calculation_record c ON o.calculation_id = c.id
            WHERE c.single_phase_id IN ({ph})
        """, sp_ids).fetchall()

        if any("closed_Level1" in r[1] for r in reqs) or any("Level1" in r[1] for r in recs):
            mat[fi, 1] = 3
        elif any("submitted" in r[1] or "prepared" in r[1] for r in reqs):
            mat[fi, 1] = 1

        if any(o[0] == "integer_filling_indirect_gap_eV" for o in obs):
            mat[fi, 2] = 3 if any("HSE06" in (o[2] or "") for o in obs if o[0] == "integer_filling_indirect_gap_eV") else 2
        elif form in ("Li", "Ag", "Cu", "Li3P"):
            mat[fi, 2] = 2

        if any(o[0] == "Cij" for o in obs):
            mat[fi, 3] = 3
        elif any("Born_unstable" in r[1] for r in reqs) or any(o[0].startswith("AgF_xy") for o in obs):
            mat[fi, 3] = -1

        if any("barrier" in o[0] for o in obs):
            mat[fi, 4] = 2

        if any("separation" in o[0] or "reduction" in o[0] for o in obs):
            mat[fi, 5] = 3

    fig, ax = plt.subplots(figsize=(DOUBLE_COL_W, 8.6))
    fig.subplots_adjust(left=0.18, right=0.96, top=0.91, bottom=0.07)
    style_closed_2d_ax(ax)

    cmap_mat = ListedColormap(["#EB6B56", "#F1F5F9", "#F7DF86", "#B9D2E8", "#8EB5A5"])
    ax.imshow(mat + 1, aspect="auto", cmap=cmap_mat, vmin=0, vmax=4)

    for r_i in range(len(formulas_36) + 1):
        ax.axhline(r_i - 0.5, color="white", lw=1.1)
    for c_i in range(len(cols) + 1):
        ax.axvline(c_i - 0.5, color="white", lw=1.4)

    status_sym = {3: "●", 2: "▲", 1: "○", 0: "–", -1: "×"}
    for r_i in range(len(formulas_36)):
        for c_i in range(len(cols)):
            v = int(mat[r_i, c_i])
            ax.text(c_i, r_i, status_sym[v], ha="center", va="center", fontsize=6.6, color=ACCENT["ink"])

    ax.set_xticks(np.arange(len(cols)))
    ax.set_xticklabels(cols, fontsize=6.9)
    ax.xaxis.tick_top()
    ax.set_yticks(np.arange(len(formulas_36)))
    ax.set_yticklabels([fmt_formula(f) for f in formulas_36], fontsize=6.5)
    ax.tick_params(length=0)

    leg_items = [
        ("● Audited / closed", "#8EB5A5"),
        ("▲ Scoped / sampled", "#B9D2E8"),
        ("○ Queued / active", "#F7DF86"),
        ("× Unstable / quarantined", "#EB6B56"),
        ("– Uncomputed", "#F1F5F9"),
    ]
    handles = [Rectangle((0, 0), 1, 1, facecolor=c, edgecolor=ACCENT["ink"], lw=0.6, label=l) for l, c in leg_items]
    ax.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, -0.015), ncol=5, fontsize=6.1, handlelength=1.1)

    db.close()
    save_v3_plate(fig, FIG_DIR, "Figure_S1_Database_Completeness_Matrix")
    print("Saved Figure_S1_Database_Completeness_Matrix")


# ==============================================================================
# SI FIGURE S2: 24-Structure Ordered SEI Crystal Python-3D Studio Atlas
# ==============================================================================
def build_si_figure_s2():
    db = sqlite3.connect(str(REPO_ROOT / "data" / "sei_crystal_phases.sqlite"))
    atlas_24 = [
        "LiF", "LiCl", "LiBr", "LiI",
        "Li2O", "Li2S", "Li3N", "Li3P",
        "Li3PO4", "Li2CO3", "Li2SO4", "Li2C2O4",
        "LiOH", "AgF", "Ag2S", "Ag2O",
        "MgF2", "MgO", "AlF3", "Al2O3",
        "AlN", "ZnF2", "SnF2", "BiF3",
    ]

    fig = plt.figure(figsize=(DOUBLE_COL_W, 9.65))
    ax = fig.add_axes([0.025, 0.020, 0.950, 0.935])
    ax.set_axis_off()

    fig.text(0.50, 0.975,
             "Supplementary Atlas of 24 Ordered SEI & Functional Interphase Crystal Structures (Python 3D Studio)",
             ha="center", va="center", fontsize=7.5, color=ACCENT["ink"])

    n_cols, n_rows = 4, 6
    cw, ch = 0.238, 0.156
    xgap, ygap = 0.254, 0.166

    for idx, form in enumerate(atlas_24):
        col = idx % n_cols
        row = idx // n_cols
        x0 = col * xgap
        y0 = (n_rows - 1 - row) * ygap

        ax.add_patch(FancyBboxPatch(
            (x0, y0), cw, ch,
            boxstyle="round,pad=0.003,rounding_size=0.012",
            facecolor="#FFFFFF", edgecolor="#D4DCE6", lw=0.8, transform=ax.transAxes
        ))

        # Prefer VASP-relaxed geometry if present, else standardized Level-0 CIF
        g_row = db.execute("""
            SELECT g.structure_json FROM calculation_geometry g
            JOIN calculation_record c ON g.calculation_id = c.id
            JOIN single_phase s ON c.single_phase_id = s.id
            WHERE s.formula = ? AND g.role IN ('undisplaced_relaxed_parent', 'actual_relaxed_parent', 'reactants:AgF')
            ORDER BY CASE WHEN s.id LIKE '%beta_Li3N%' THEN 0 ELSE 1 END, g.id LIMIT 1
        """, (form,)).fetchone()

        if g_row:
            sdict = json.loads(g_row[0])
            st_obj = Structure.from_dict(sdict)
        else:
            p_rows = db.execute("""
                SELECT normalized_path FROM single_phase
                WHERE formula = ? AND status = 'ordered_level0_only' AND near_equivalent_to IS NULL
                ORDER BY id
            """, (form,)).fetchall()
            # Pick compact ordered polymorph (<= 36 sites) for clearest unit-cell visualization
            st_obj = None
            for (np_str,) in p_rows:
                cand = Structure.from_file(str(ORIG_ROOT / np_str))
                if st_obj is None or len(cand) < len(st_obj):
                    st_obj = cand
            sdict = st_obj.as_dict()

        try:
            import re as _re
            spg_raw = SpacegroupAnalyzer(st_obj, symprec=0.1).get_space_group_symbol()
            spg_sym = _re.sub(r"_(\d)", r"$_{\1}$", spg_raw)
        except Exception:
            spg_sym = ""

        rgb, px_A = render_crystal_studio(sdict, width=320, height=220, show_polyhedra=True, show_axes_triad=True)
        sub_c = ax.inset_axes([x0 + 0.008, y0 + 0.032, cw - 0.016, ch - 0.038])
        sub_c.imshow(rgb)
        sub_c.set_axis_off()

        bf = min(0.24, (2.0 * px_A) / 320.0)
        ax.plot([x0 + 0.014, x0 + 0.014 + bf * (cw - 0.03)], [y0 + 0.028, y0 + 0.028],
                color=ACCENT["ink"], lw=1.9, transform=ax.transAxes, zorder=10)
        ax.text(x0 + 0.014, y0 + 0.032, "2 Å", fontsize=5.1, color=ACCENT["ink"],
                ha="left", va="bottom", transform=ax.transAxes, zorder=10)

        disp_f = "β-Li$_3$N" if form == "Li3N" else ("γ-Li$_3$PO$_4$" if form == "Li3PO4" else fmt_formula(form))
        ax.text(x0 + cw * 0.54, y0 + 0.014, f"{disp_f} ({spg_sym})",
                ha="center", va="center", fontsize=5.7, color=ACCENT["ink"], transform=ax.transAxes)

    db.close()
    save_v3_plate(fig, FIG_DIR, "Figure_S2_Ordered_Crystals_Python_3D_Atlas")
    print("Saved Figure_S2_Ordered_Crystals_Python_3D_Atlas")


if __name__ == "__main__":
    build_figure_4()
    build_figure_5()
    build_figure_6()
    build_si_figure_s1()
    build_si_figure_s2()
