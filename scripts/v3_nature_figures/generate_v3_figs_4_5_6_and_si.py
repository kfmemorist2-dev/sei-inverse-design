"""
Generate Refined Nature-Standard V3 Main Figures 4, 5, 6 and SI Figure S1
from Real Project Data.
All pixel-level self-audit fixes applied:
  - Vertical Z-oriented 3D cutaways & real FVM streamlines in Fig 4a
  - Explicit axes gutters eliminating ALL axis-label & legend collisions
  - Native Arial Bold glyphs across all formulas, ticks, and SI matrix symbols
"""
import json
import sqlite3
import sys
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, to_rgb
from matplotlib.patches import FancyBboxPatch, Rectangle, Polygon
from mpl_toolkits.mplot3d.art3d import Poly3DCollection

FIG_DIR = Path(r"d:\博士课题\SEI\figures_v3_nature")
ORIG_ROOT = Path(r"<USER_HOME>\Documents\电解液筛选\sei_inverse_design")
REPO_ROOT = Path(r"d:\博士课题\SEI\SEI-Inverse-Design-Reproducibility")
RETRO_DIR = Path(r"<USER_HOME>\Documents\电解液筛选\sei_retro_synthesis_review")

sys.path.insert(0, str(FIG_DIR))
sys.path.insert(0, str(ORIG_ROOT / "scripts"))

from v3_nature_style import (
    ATOM_COLORS, COMPOSITE_COLORS, ACCENT, CMAP_FLUX, CMAP_PHASE_WINDOW,
    DOUBLE_COL_W, apply_v3_style, style_closed_2d_ax, panel_label, fmt_formula, save_v3_plate
)
from blinn_phong_3d_engine import ELEMENT_STYLE, render_scene

apply_v3_style()
for el, hex_col in ATOM_COLORS.items():
    old_rad = ELEMENT_STYLE.get(el, ((0.7, 0.7, 0.7), 0.85))[1]
    ELEMENT_STYLE[el] = (to_rgb(hex_col), old_rad)


def parse_pdb_simple(pdb_path: Path):
    atoms = []
    for ln in pdb_path.read_text(encoding="utf-8", errors="ignore").splitlines():
        if ln.startswith(("ATOM", "HETATM")):
            x, y, z = float(ln[30:38]), float(ln[38:46]), float(ln[46:54])
            el = ln[76:78].strip()
            if not el:
                tok = ln[12:16].strip()
                el = "".join(c for c in tok if c.isalpha())[:2].capitalize()
            atoms.append((el, np.array([x, y, z])))
    if atoms:
        ctr = np.mean([p for _, p in atoms], axis=0)
        atoms = [(e, p - ctr) for e, p in atoms]
    bonds = []
    for i in range(len(atoms)):
        for j in range(i + 1, len(atoms)):
            ei, pi = atoms[i]
            ej, pj = atoms[j]
            if "Li" in (ei, ej):
                continue
            d = np.linalg.norm(pi - pj)
            cut = 1.25 if "H" in (ei, ej) else 1.82
            if 0.65 < d <= cut:
                bonds.append((pi, pj, (0.50, 0.55, 0.64), 0.10))
    return atoms, bonds


# ==============================================================================
# FIGURE 4: 3D Mechanics, Ionic Transport and Structure–Property Relationships
# ==============================================================================
def render_3d_cutaway_and_streamlines(ax, mask: np.ndarray, jx: np.ndarray, jy: np.ndarray, jz: np.ndarray, title_lbl: str):
    N = mask.shape[0]
    Nz = jz.shape[2]
    ax.set_axis_off()

    li_faces = [
        [[0, 0, -4], [N, 0, -4], [N, N, -4], [0, N, -4]],
        [[0, 0, 0],  [N, 0, 0],  [N, N, 0],  [0, N, 0]],
        [[0, 0, -4], [N, 0, -4], [N, 0, 0],  [0, 0, 0]],
        [[0, 0, -4], [0, N, -4], [0, N, 0],  [0, 0, 0]],
    ]
    ax.add_collection3d(Poly3DCollection(li_faces, facecolors=COMPOSITE_COLORS["li_metal"],
                                         edgecolors=ACCENT["ink"], linewidths=0.35, alpha=0.90))

    cut_mask = mask.copy().astype(bool)
    cut_mask[:, :N//3, :] = False
    padded = np.pad(cut_mask, 1)
    faces, cols = [], []
    shifts = np.array([[0, 0], [1, 0], [1, 1], [0, 1]])
    shades = ("#AE90D4", "#9472BD", "#6B4A96")
    for dim in range(3):
        axes = [i for i in range(3) if i != dim]
        for side in (-1, 1):
            sl = [slice(1, -1)] * 3
            sl[dim] = slice(None, -2) if side == -1 else slice(2, None)
            idx = np.argwhere(cut_mask & ~padded[tuple(sl)])
            if not len(idx):
                continue
            verts = np.repeat(idx[:, None, :], 4, axis=1)
            verts[:, :, dim] += int(side > 0)
            verts[:, :, axes] += shifts
            faces.extend(verts)
            cols.extend([shades[dim]] * len(verts))
    if faces:
        ax.add_collection3d(Poly3DCollection(faces, facecolors=cols, edgecolors="none", alpha=0.84, rasterized=True))

    y_cut = N // 2
    outer_faces = [
        [[0, y_cut, N], [N, y_cut, N], [N, N, N], [0, N, N]],
        [[0, y_cut, Nz], [N, y_cut, Nz], [N, N, Nz], [0, N, Nz]],
        [[0, y_cut, N], [N, y_cut, N], [N, y_cut, Nz], [0, y_cut, Nz]],
        [[N, y_cut, N], [N, N, N], [N, N, Nz], [N, y_cut, Nz]],
    ]
    ax.add_collection3d(Poly3DCollection(outer_faces, facecolors=COMPOSITE_COLORS["organic_outer"],
                                         edgecolors=ACCENT["outer_dark"], linewidths=0.35, alpha=0.48))

    seed_xy = [(x, y) for x in np.linspace(4, N - 5, 4) for y in np.linspace(4, N - 5, 4)]
    j_mag = np.sqrt(jx**2 + jy**2 + jz**2) + 1e-30
    j_bot_mean = float(np.mean(np.abs(jz[:, :, 0]))) + 1e-30
    for sx, sy in seed_xy:
        px, py, pz = float(sx), float(sy), float(Nz - 0.5)
        traj = [(px, py, pz)]
        for _ in range(95):
            ix = int(np.clip(round(px), 0, N - 1))
            iy = int(np.clip(round(py), 0, N - 1))
            iz = int(np.clip(round(pz), 0, Nz - 1))
            vx, vy, vz = float(jx[ix, iy, iz]), float(jy[ix, iy, iz]), float(jz[ix, iy, iz])
            vm = np.sqrt(vx*vx + vy*vy + vz*vz) + 1e-30
            px = (px + 0.65 * vx / vm) % N
            py = (py + 0.65 * vy / vm) % N
            pz = pz + 0.65 * (vz / vm if vz < -0.05 * vm else -0.75)
            if abs(px - traj[-1][0]) > N * 0.4 or abs(py - traj[-1][1]) > N * 0.4:
                break
            traj.append((px, py, pz))
            if pz <= 0.4:
                break
        if len(traj) >= 5:
            tr = np.array(traj)
            local_ratio = float(np.abs(jz[int(np.clip(tr[-1, 0], 0, N-1)), int(np.clip(tr[-1, 1], 0, N-1)), 0])) / j_bot_mean
            col_s = "#EB6B56" if local_ratio > 8.0 else "#2346C8"
            ax.plot(tr[:, 0], tr[:, 1], tr[:, 2], color=col_s, lw=1.0, alpha=0.90)

    ax.plot([0, N, N, 0, 0], [0, 0, N, N, 0], [0]*5, color="#8DA9C4", lw=0.5)
    ax.plot([0, N, N, 0, 0], [0, 0, N, N, 0], [Nz]*5, color="#8DA9C4", lw=0.5)
    ax.set_xlim(0, N)
    ax.set_ylim(0, N)
    ax.set_zlim(-4, Nz + 1)
    ax.set_box_aspect((1, 1, 1.22))
    ax.view_init(elev=21, azim=-55)
    ax.text2D(0.5, -0.05, title_lbl, ha="center", va="top", fontsize=6.0, color=ACCENT["ink"], transform=ax.transAxes)


def build_figure_4():
    ad = REPO_ROOT / "data" / "v100_64cube_multiphysics_atlas"
    fvm_npz = np.load(FIG_DIR / "fig4_3d_fvm_fields.npz")
    v31_dir = ORIG_ROOT / "figures_publication_v3_1"

    fig = plt.figure(figsize=(DOUBLE_COL_W, 8.65))

    # --- Top Row (a): Left [0.02..0.525] = 3D Cutaways & Streamlines; Right [0.615..0.935] = Same-Composition Comparison ---
    ax_a_wrap = fig.add_axes([0.020, 0.685, 0.505, 0.275])
    ax_a_wrap.set_axis_off()
    panel_label(ax_a_wrap, "a", x=0.01, y=1.01)

    three_stream = [
        ("standard_pillars_8", "Straight\n(ASR 10.16)"),
        ("flared_funnel_8", "Top-funnel\n(crowded 16.8×)"),
        ("hourglass_dual_flared_4x4", "Dual-flared SEI1\n(6.48 Ω cm$^2$, 5.9×)"),
    ]
    for si, (k_name, s_lbl) in enumerate(three_stream):
        sub_s = ax_a_wrap.inset_axes([si * 0.335, 0.11, 0.33, 0.84], projection="3d")
        render_3d_cutaway_and_streamlines(
            sub_s, fvm_npz[f"{k_name}_mask"], fvm_npz[f"{k_name}_Jx"],
            fvm_npz[f"{k_name}_Jy"], fvm_npz[f"{k_name}_Jz"], s_lbl
        )
    ax_a_wrap.text(0.50, 0.99, "Fixed 12.5 vol% β-Li$_3$N, 80/20 nm, 25% clogging",
                   ha="center", va="top", fontsize=6.0, color=ACCENT["slate"], transform=ax_a_wrap.transAxes)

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

    # --- Middle Row (b): Left [0.045..0.465] = Flux Hotspots; Right [0.565..0.975] = Orientation Peel Mechanics ---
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
        sub_f.plot([6, 26], [7, 7], color=ACCENT["ink"], lw=2.0)
        sub_f.text(16, 10, "20 nm", ha="center", va="bottom", fontsize=5.5, color=ACCENT["ink"])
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
            # Place inside dark-green bar in white so dashed 50 MPa line above is completely clear!
            ax_b_peel.text(xi, pv * 0.48, f"{pv:.1f}\n($E_z$={ev:.0f})", ha="center", va="center", fontsize=5.4, color="white")
        else:
            ax_b_peel.text(xi, pv + 4.5, f"{pv:.1f}\n($E_z$={ev:.0f})", ha="center", va="bottom", fontsize=5.5, color=ACCENT["ink"])
    ax_b_peel.set_xticks(xo)
    ax_b_peel.set_xticklabels([c[1] for c in orient_cases], fontsize=6.0)
    ax_b_peel.set_ylim(0, 208)
    ax_b_peel.set_ylabel("Compressive peel $T_{\\mathrm{p95}}$ (MPa)")
    ax_b_peel.text(0.97, 0.94, "1 GPa stack compression", ha="right", va="top",
                   transform=ax_b_peel.transAxes, fontsize=5.6, color=ACCENT["slate"])

    # --- Bottom Row: c1 [0.075..0.315], c2 [0.405..0.645], d [0.755..0.980] — clean wide gutters! ---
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

    # Sub-panel c2: Dimensionless Bottleneck Ratio Lambda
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
        bins_l = np.geomspace(lam.min()*0.99, lam.max()*1.01, 9)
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

    # Panel d: First-order variance shares [right: 0.765..0.980 — wide left margin for y-tick labels!]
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
    print("Saved refined Figure_4")


# ==============================================================================
# FIGURE 5: Retrosynthetic Inference from Target SEI to Electrolyte & Formation
# ==============================================================================
def build_figure_5():
    retro_target = json.loads((RETRO_DIR / "spatial_retro_target_20261126.json").read_text(encoding="utf-8"))
    water_surv = json.loads((REPO_ROOT / "retrosynthesis" / "gassing_water_channel_survival_20261127.json").read_text(encoding="utf-8"))
    box_rdf = json.loads((FIG_DIR / "fig5_box_rdf.json").read_text(encoding="utf-8"))

    fig = plt.figure(figsize=(DOUBLE_COL_W, 8.25))

    # --- Panel a: 5-Level Retrosynthesis Framework ---
    ax_a = fig.add_axes([0.04, 0.835, 0.94, 0.13])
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
        ax_a.text(rx0 + rw*0.5, 0.72, rt, ha="center", va="center", fontsize=6.6, color=rbd, transform=ax_a.transAxes)
        ax_a.text(rx0 + rw*0.5, 0.33, rb, ha="center", va="center", fontsize=5.55, color=ACCENT["ink"],
                  linespacing=1.18, transform=ax_a.transAxes)
        if ri < 4:
            ax_a.annotate("", xy=((ri + 1)*0.203 - 0.002, 0.50), xytext=(rx0 + rw + 0.002, 0.50),
                          xycoords="axes fraction", arrowprops=dict(arrowstyle="-|>,head_width=0.18,head_length=0.28", color=ACCENT["ink"], lw=1.0))

    # --- Panel b: Left [0.03..0.38] = MD Snapshots; Middle [0.455..0.695] = Box RDF; Right [0.785..0.980] = SSIP/CIP/AGG ---
    ax_b_md = fig.add_axes([0.030, 0.535, 0.350, 0.245])
    ax_b_md.set_axis_off()
    panel_label(ax_b_md, "b", x=-0.03, y=1.03)

    pdb_dir = REPO_ROOT / "structures" / "md_solvation_benchmarks"
    for pi, (pdb_fn, pdb_lbl) in enumerate([
        ("lifsi_dme_cluster_f90000.pdb", "LiFSI / DME\n(CIP/AGG anion shell)"),
        ("lipf6_ecdmc_cluster_f90000.pdb", "LiPF$_6$ / EC–DMC\n(SSIP solvent shell)"),
    ]):
        atoms_m, bonds_m = parse_pdb_simple(pdb_dir / pdb_fn)
        rgb_m, px_m = render_scene(atoms_m, bonds=bonds_m, width=360, height=320, fixed_angstrom_span=12.8)
        sub_m = ax_b_md.inset_axes([pi * 0.505, 0.23, 0.485, 0.75])
        sub_m.imshow(rgb_m)
        sub_m.set_axis_off()
        bar_f = min(0.30, (2.0 * px_m) / 360.0)
        ax_b_md.plot([pi * 0.505 + 0.03, pi * 0.505 + 0.03 + bar_f * 0.485],
                     [0.21, 0.21], color=ACCENT["ink"], lw=2.0, transform=ax_b_md.transAxes)
        ax_b_md.text(pi * 0.505 + 0.03, 0.23, "2 Å", fontsize=5.7, color=ACCENT["ink"], transform=ax_b_md.transAxes)
        ax_b_md.text(pi * 0.505 + 0.242, 0.08, pdb_lbl, ha="center", va="center", fontsize=5.85, color=ACCENT["ink"], transform=ax_b_md.transAxes)

    ax_b_rdf = fig.add_axes([0.455, 0.545, 0.235, 0.235])
    style_closed_2d_ax(ax_b_rdf)
    r_A = np.array(box_rdf["r_A"])
    ax_b_rdf.plot(r_A, box_rdf["g_Li_O_DME"], "-", color=ACCENT["lif_dark"], lw=1.5, label="Li–O (DME)")
    ax_b_rdf.plot(r_A, box_rdf["g_Li_O_FSI"], "-", color=ACCENT["coral_alert"], lw=1.5, label="Li–O (FSI$^-$)")
    ax_b_rdf.plot(r_A, box_rdf["g_Li_F_FSI"], "--", color=ACCENT["nitride_dark"], lw=1.25, label="Li–F (FSI$^-$)")
    ax_b_rdf.axvline(2.80, color=ACCENT["slate"], ls=":", lw=0.85)
    ax_b_rdf.text(2.88, 3.25, "2.8 Å\ncutoff", fontsize=5.3, color=ACCENT["slate"])
    ax_b_rdf.set_xlim(1.5, 5.8)
    ax_b_rdf.set_ylim(0, 4.1)
    ax_b_rdf.set_xlabel("$r$ (Å)")
    ax_b_rdf.set_ylabel("Box $g(r)$ (LiFSI/DME)")
    ax_b_rdf.legend(loc="upper right", fontsize=5.3, handlelength=1.2)

    ax_b_sp = fig.add_axes([0.780, 0.545, 0.200, 0.235])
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
    ax_b_sp.set_xticklabels([s[0] for s in solv_sys], fontsize=5.3)
    ax_b_sp.set_ylim(0, 118)
    ax_b_sp.set_ylabel("Solvation (%)")
    ax_b_sp.legend(loc="upper center", ncol=3, fontsize=5.0, columnspacing=0.45, handlelength=0.85, bbox_to_anchor=(0.5, 1.01))

    # --- Panel c: Left [0.08..0.465] = MILP Volume Budget; Right [0.575..0.980] = H2O Channel Survival ---
    ax_c_vol = fig.add_axes([0.080, 0.235, 0.385, 0.225])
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
    ax_c_vol.bar(xr, ox_h, bottom=np.array(lif_h)+np.array(beta_h), width=0.48, color=ATOM_COLORS["O"], edgecolor=ACCENT["ink"], lw=0.8, label="Li$_2$O coproduct")
    ax_c_vol.axhline(84.0, color=ACCENT["coral_alert"], ls="--", lw=1.0)
    ax_c_vol.text(2.40, 86.0, "80 nm + 5% cap", ha="right", fontsize=5.5, color=ACCENT["coral_alert"])
    ax_c_vol.annotate(f"144.2 nmol cm$^{{-2}}$ Li$_2$O\n(+{h_li2o_nitrate:.1f} nm excess!)",
                      xy=(1, 101.5), xytext=(1.35, 107.0),
                      arrowprops=dict(arrowstyle="->", color=ACCENT["coral_alert"], lw=0.9),
                      fontsize=5.4, color=ACCENT["coral_alert"])
    ax_c_vol.set_xticks(xr)
    ax_c_vol.set_xticklabels(routes_cmp, fontsize=5.8)
    ax_c_vol.set_ylim(0, 126)
    ax_c_vol.set_ylabel("Dense film thickness (nm)")
    ax_c_vol.legend(loc="upper left", fontsize=5.3, handlelength=1.1)

    ax_c_h2o = fig.add_axes([0.575, 0.235, 0.405, 0.225])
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

    # --- Panel d: Stepwise Construction vs Co-Processed Control ---
    ax_d = fig.add_axes([0.04, 0.030, 0.94, 0.150])
    ax_d.set_axis_off()
    panel_label(ax_d, "d", x=-0.02, y=1.03)

    steps_5d = [
        ("Step I: Controlled Nitridation", "Clean Li$^0$ + N-precursor (≤10 ppm H$_2$O)", "48.1 nmol cm$^{-2}$ anchored β-Li$_3$N", "nitride"),
        ("Step II: Selective Fluorination", "AGG-rich LiFSI/ether infill", "693.7 nmol cm$^{-2}$ [111]-enriched LiF", "infill"),
        ("Step III: Compliant Outer Seal", "In-situ oligomer/polymer top coat", "10–20 nm wet layer (σ ≥ 10$^{-6}$ S cm$^{-1}$)", "full"),
        ("Matched Control (No Scaffold)", "Identical fluorination + outer coat", "Dense LiF without β-Li$_3$N channels", "control"),
    ]
    for si, (st_h, st_mid, st_bot, mode) in enumerate(steps_5d):
        x0 = si * 0.253
        cw = 0.238
        is_ctrl = (mode == "control")
        ax_d.add_patch(FancyBboxPatch((x0, 0.02), cw, 0.94, boxstyle="round,pad=0.006,rounding_size=0.02",
                                      facecolor="#FFF8F6" if is_ctrl else "#F7FAFC",
                                      edgecolor=ACCENT["coral_alert"] if is_ctrl else ACCENT["lif_dark"],
                                      lw=0.95, transform=ax_d.transAxes))
        ax_d.text(x0 + cw*0.5, 0.87, st_h, ha="center", va="center",
                  fontsize=6.1, color=ACCENT["coral_alert"] if is_ctrl else ACCENT["ink"], transform=ax_d.transAxes)

        mx, mw = x0 + 0.022, cw - 0.044
        ax_d.add_patch(Rectangle((mx, 0.35), mw, 0.10, facecolor=COMPOSITE_COLORS["li_metal"], edgecolor=ACCENT["ink"], lw=0.6, transform=ax_d.transAxes))
        if mode in ("infill", "full", "control"):
            ax_d.add_patch(Rectangle((mx, 0.45), mw, 0.21, facecolor=COMPOSITE_COLORS["lif_matrix"], edgecolor=ACCENT["ink"], lw=0.6, transform=ax_d.transAxes))
        if mode in ("nitride", "infill", "full"):
            for cx_rel in (0.22, 0.50, 0.78):
                cx = mx + mw * cx_rel
                pts = [(cx-0.015, 0.66), (cx+0.015, 0.66), (cx+0.007, 0.555), (cx+0.014, 0.45), (cx-0.014, 0.45), (cx-0.007, 0.555)]
                ax_d.add_patch(Polygon(pts, closed=True, facecolor=COMPOSITE_COLORS["beta_li3n"], edgecolor=ACCENT["ink"], lw=0.55, transform=ax_d.transAxes))
        if mode in ("full", "control"):
            ax_d.add_patch(Rectangle((mx, 0.66), mw, 0.08, facecolor=COMPOSITE_COLORS["organic_outer"], edgecolor=ACCENT["ink"], lw=0.6, transform=ax_d.transAxes))

        ax_d.text(x0 + cw*0.5, 0.23, st_mid, ha="center", va="center", fontsize=5.4, color=ACCENT["slate"], transform=ax_d.transAxes)
        ax_d.text(x0 + cw*0.5, 0.095, st_bot, ha="center", va="center", fontsize=5.5,
                  color=ACCENT["coral_alert"] if is_ctrl else ACCENT["outer_dark"], transform=ax_d.transAxes)
        if si < 2:
            ax_d.annotate("", xy=((si+1)*0.253 - 0.003, 0.52), xytext=(x0 + cw + 0.003, 0.52),
                          xycoords="axes fraction", arrowprops=dict(arrowstyle="->", color=ACCENT["ink"], lw=1.0))

    save_v3_plate(fig, FIG_DIR, "Figure_5")
    print("Saved refined Figure_5")


# ==============================================================================
# FIGURE 6: Experimental Realization and Electrochemical Validation Blueprint
# ==============================================================================
def build_figure_6():
    fig = plt.figure(figsize=(DOUBLE_COL_W, 5.65))
    gs = fig.add_gridspec(
        2, 2,
        left=0.055, right=0.975, top=0.885, bottom=0.085,
        hspace=0.30, wspace=0.22
    )

    fig.text(0.515, 0.962,
             "Planned Experimental Realization & Validation Blueprint  ·  Zero Simulated Data Curves Shown",
             ha="center", va="center", fontsize=7.5, color=ACCENT["ink"])

    panels_6 = [
        ("a", "3D Architecture & Cryo-EM Verification", "#EDF4FA", ACCENT["lif_dark"], [
            ("Characterization:", "Cryo-FIB cross-section + Cryo-HRTEM / EELS mapping"),
            ("Target SEI1 observables:", "70–85 nm LiF inner + 10–20 nm organic outer; spanning β-Li$_3$N"),
            ("Orientation check:", "SAED / FFT indexing of [111] vs random LiF grain texture"),
            ("3-State comparison:", "Spontaneous SEI  vs  Scaffold-free control  vs  Staged SEI1"),
        ]),
        ("b", "Depth-Resolved Phase & Byproduct Inventory", "#F1EDF9", ACCENT["nitride_dark"], [
            ("Characterization:", "Ar$^+$-sputtered XPS depth profiling (F 1s, N 1s, O 1s, Li 1s) + GIXRD"),
            ("Stoichiometric check:", "Retained β-Li$_3$N (~12.5 vol%) without top-crown LiF capping"),
            ("Byproduct gate (G7):", "Verify O 1s Li$_2$O / LiOH fraction ≤ 5 vol% (vs LiNO$_3$ excess)"),
            ("Moisture QC log:", "Karl Fischer electrolyte H$_2$O ≤ 10 ppm before & after assembly"),
        ]),
        ("c", "Quantitative XSEI Property Acceptance (G1–G6)", "#EBF5F0", ACCENT["outer_dark"], [
            ("G1 Ionic transport:", "Symmetric blocking/Li EIS → interphase ASR ≤ 10 Ω cm$^2$"),
            ("G2 & G3 Mechanics:", "Liquid-cell peak-force AFM → $E_{\\mathrm{wet}}$ ≤ 55 GPa, $E_{\\mathrm{inner}}$ ≥ 100 GPa"),
            ("G4 Electronic block:", "Potentiostatic polarization (0.1 V) → $J_e$ ≤ 10$^{-5}$ A cm$^{-2}$"),
            ("G5 & G6 Integrity:", "Post-plating cryo-SEM Li flatness & scratch/peel resistance"),
        ]),
        ("d", "Electrochemical Cell Validation Matrix", "#FBF2EA", ACCENT["ochre_dark"], [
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
            s.set_linewidth(1.2)
        panel_label(ax, let, x=-0.06, y=1.03)

        ax.add_patch(Rectangle((0.0, 0.81), 1.0, 0.19, facecolor=bd_hex, transform=ax.transAxes))
        ax.text(0.035, 0.905, heading, color="white", fontsize=7.2, va="center", transform=ax.transAxes)

        for ri, (k_bold, v_desc) in enumerate(rows_txt):
            yy = 0.66 - ri * 0.195
            ax.add_patch(FancyBboxPatch((0.03, yy - 0.065), 0.94, 0.155,
                                        boxstyle="round,pad=0.004,rounding_size=0.018",
                                        facecolor="white", edgecolor="#D5DFEA", lw=0.65, transform=ax.transAxes))
            ax.text(0.05, yy + 0.038, k_bold, color=bd_hex, fontsize=6.0, va="center", transform=ax.transAxes)
            ax.text(0.05, yy - 0.025, v_desc, color=ACCENT["ink"], fontsize=5.6, va="center", transform=ax.transAxes)

    fig.text(0.515, 0.025,
             "Planned measurements  ·  Target staged SEI1 process vs. single co-processed scaffold-free control",
             ha="center", va="center", fontsize=6.8, color=ACCENT["slate"])

    save_v3_plate(fig, FIG_DIR, "Figure_6")
    print("Saved refined Figure_6")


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

    # All 5 status markers exist natively in Arial Bold!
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
    print("Saved refined Figure_S1_Database_Completeness_Matrix")


if __name__ == "__main__":
    build_figure_4()
    build_figure_5()
    build_figure_6()
    build_si_figure_s1()
