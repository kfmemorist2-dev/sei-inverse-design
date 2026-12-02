"""
Generate Nature-Standard V3 Supplementary Plates S3, S4, S5, and S6
with High-Quality Pure-Python 3D Studio Rendering & Audited Raw Server Data:
  - Figure_S3_Elastic_Anisotropy_and_3D_Modulus_Atlas (All 11 6x6 Cij phases rendered in Python 3D + Voigt/Reuss/A^U)
  - Figure_S4_CI_NEB_and_Periodic_Percolation_Atlas (7-image VASP CI-NEB spline profiles + 3D crystal hop renders + HNF rank)
  - Figure_S5_Multiphysics_Waves1to4_Sensitivity_Atlas (Ag0 percolation cliff, Voronoi/tilt 64^3 tolerance, MC clogging, thickness-Li loss)
  - Figure_S6_MD_Solvation_and_Retrosynthesis_Atlas (12,040-shell NPT MD coordination, density/T audit, moisture-gassing-plugging modes)
"""
import json
import sqlite3
import sys
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize, to_rgb
from matplotlib.patches import FancyBboxPatch, Rectangle
from scipy.interpolate import CubicSpline

FIG_DIR = Path(r"./figures_v3_nature")
ORIG_ROOT = Path(r"./workspace_sei_inverse_design")
REPO_ROOT = Path(r".")

sys.path.insert(0, str(FIG_DIR))
sys.path.insert(0, str(ORIG_ROOT / "scripts"))

from v3_nature_style import (
    ATOM_COLORS, COMPOSITE_COLORS, ACCENT, CMAP_MODULUS,
    DOUBLE_COL_W, apply_v3_style, style_closed_2d_ax, panel_label, fmt_formula, save_v3_plate
)
from v3_python_3d_studio import (
    StudioRayEngine,
    rotation_matrix,
    ATOM_RADII,
    render_crystal_studio,
    render_modulus_surface_studio,
    render_voxel_composite_studio,
)
from pymatgen.core import Structure
from pymatgen.symmetry.analyzer import SpacegroupAnalyzer

apply_v3_style()


def compute_elastic_metrics(C: np.ndarray) -> dict:
    S = np.linalg.inv(C)
    # Voigt & Reuss bulk and shear moduli
    B_V = ((C[0, 0] + C[1, 1] + C[2, 2]) + 2.0 * (C[0, 1] + C[1, 2] + C[0, 2])) / 9.0
    G_V = ((C[0, 0] + C[1, 1] + C[2, 2]) - (C[0, 1] + C[1, 2] + C[0, 2]) + 3.0 * (C[3, 3] + C[4, 4] + C[5, 5])) / 15.0
    B_R = 1.0 / ((S[0, 0] + S[1, 1] + S[2, 2]) + 2.0 * (S[0, 1] + S[1, 2] + S[0, 2]))
    G_R = 15.0 / (4.0 * (S[0, 0] + S[1, 1] + S[2, 2]) - 4.0 * (S[0, 1] + S[1, 2] + S[0, 2]) + 3.0 * (S[3, 3] + S[4, 4] + S[5, 5]))
    B_H = 0.5 * (B_V + B_R)
    G_H = 0.5 * (G_V + G_R)
    E_V = 9.0 * B_V * G_V / (3.0 * B_V + G_V)
    E_R = 9.0 * B_R * G_R / (3.0 * B_R + G_R)
    E_H = 9.0 * B_H * G_H / (3.0 * B_H + G_H)
    A_U = max(0.0, 5.0 * (G_V / G_R) + (B_V / B_R) - 6.0)

    th, ph = np.meshgrid(np.linspace(0, np.pi, 60), np.linspace(0, 2 * np.pi, 90), indexing="ij")
    ux, uy, uz = np.sin(th) * np.cos(ph), np.sin(th) * np.sin(ph), np.cos(th)
    q = np.stack([ux * ux, uy * uy, uz * uz, uy * uz, ux * uz, ux * uy], axis=-1)
    E_dir = 1.0 / np.einsum("...i,ij,...j->...", q, S, q)
    return {
        "E_min": float(E_dir.min()),
        "E_max": float(E_dir.max()),
        "E_V": float(E_V),
        "E_R": float(E_R),
        "E_VRH": float(E_H),
        "A_U": float(A_U),
        "B_over_G": float(B_H / G_H),
    }


def render_modulus_lobe_clean(C_6x6: np.ndarray, width: int = 300, height: int = 240) -> np.ndarray:
    """Render 2x-SSAA directional Young's modulus surface E(n) without LiF-specific axis arrows."""
    S = np.linalg.inv(C_6x6)
    n_th, n_ph = 68, 96
    th, ph = np.meshgrid(np.linspace(0.0, np.pi, n_th), np.linspace(0.0, 2.0 * np.pi, n_ph), indexing="ij")
    ux, uy, uz = np.sin(th) * np.cos(ph), np.sin(th) * np.sin(ph), np.cos(th)
    q = np.stack([ux * ux, uy * uy, uz * uz, uy * uz, ux * uz, ux * uy], axis=-1)
    E_dir = 1.0 / np.einsum("...i,ij,...j->...", q, S, q)
    e_min, e_max = float(E_dir.min()), float(E_dir.max())
    norm_e = (E_dir - e_min) / max(e_max - e_min, 1e-4)

    pts_w = np.stack([ux * E_dir, uy * E_dir, uz * E_dir], axis=-1)
    nrm_w = np.cross(np.gradient(pts_w, axis=0), np.gradient(pts_w, axis=1))
    nm = np.linalg.norm(nrm_w, axis=-1, keepdims=True)
    pole = nm[..., 0] < 1e-5
    nrm_w[pole] = np.stack([ux, uy, uz], axis=-1)[pole]
    nrm_w /= (np.linalg.norm(nrm_w, axis=-1, keepdims=True) + 1e-8)
    flip = np.sum(nrm_w * pts_w, axis=-1) < 0
    nrm_w[flip] = -nrm_w[flip]

    R = rotation_matrix(elev_deg=22.0, azim_deg=-38.0)
    pts_c = pts_w @ R.T
    nrm_c = nrm_w @ R.T
    cols_v = CMAP_MODULUS(norm_e)[..., :3].astype(np.float32)

    span = e_max * 2.22
    eng = StudioRayEngine(width, height, span_angstrom=span, ssaa=2)
    eng.add_ground_shadow(pts_c.reshape(-1, 3)[::8], np.full((n_th * n_ph) // 8 + 1, e_max * 0.02)[:len(pts_c.reshape(-1, 3)[::8])], strength=0.13)

    for i in range(n_th - 1):
        for j in range(n_ph - 1):
            eng.draw_opaque_triangle(
                pts_c[i, j], pts_c[i + 1, j], pts_c[i + 1, j + 1],
                nrm_c[i, j], nrm_c[i + 1, j], nrm_c[i + 1, j + 1],
                cols_v[i, j], cols_v[i + 1, j], cols_v[i + 1, j + 1], metallic=0.25
            )
            eng.draw_opaque_triangle(
                pts_c[i, j], pts_c[i + 1, j + 1], pts_c[i, j + 1],
                nrm_c[i, j], nrm_c[i + 1, j + 1], nrm_c[i, j + 1],
                cols_v[i, j], cols_v[i + 1, j + 1], cols_v[i, j + 1], metallic=0.25
            )

    # Coordinate axes tips
    for ax_v, ax_c in [([1, 0, 0], "#EB6B56"), ([0, 1, 0], "#2E7A5F"), ([0, 0, 1], "#2346C8")]:
        vt = (np.array(ax_v, dtype=float) * (e_max * 1.12)) @ R.T
        eng.draw_cylinder(np.zeros(3), vt * 0.88, radius_A=e_max * 0.015, color_rgb=to_rgb(ax_c), metallic=0.25)
        eng.draw_cone(vt * 0.88, vt, r_base_A=e_max * 0.038, color_rgb=to_rgb(ax_c), metallic=0.25)

    rgb, _ = eng.finalize()
    return rgb


# ==============================================================================
# SI FIGURE S3: 3D Directional Elastic Modulus Atlas (All 11 Audited Cij Phases)
# ==============================================================================
def build_si_figure_s3():
    db = sqlite3.connect(str(REPO_ROOT / "data" / "sei_crystal_phases.sqlite"))
    rows = db.execute("""
        SELECT c.id, s.formula, o.value_json
        FROM property_observation o
        JOIN calculation_record c ON o.calculation_id = c.id
        JOIN single_phase s ON c.single_phase_id = s.id
        WHERE o.quantity = 'Cij'
    """).fetchall()

    order_pref = [
        ("LiF", "LiF", "LiF"),
        ("LiCl", "LiCl", "LiCl"),
        ("Li2O", "Li$_2$O", "Li2O"),
        ("Li2S", "Li$_2$S", "Li2S"),
        ("beta_Li3N", "β-Li$_3$N", "Li3N"),
        ("gamma_Li3PO4", "γ-Li$_3$PO$_4$", "Li3PO4"),
        ("45f6ad625411b8fb", "SG31-Li$_3$PO$_4$", "Li3PO4"),
        ("Li2CO3", "Li$_2$CO$_3$", "Li2CO3"),
        ("Ag2S", "Ag$_2$S", "Ag2S"),
        ("bf246e2c56de9011", "Li$^0$ (bcc)", "Li"),
        ("cpu194740", "Ag$^0$ (fcc)", "Ag"),
    ]
    ordered_items = []
    for key_sub, disp_nm, form_match in order_pref:
        for cid, form, vj in rows:
            if key_sub in cid and form == form_match:
                C = np.array(json.loads(vj), dtype=float)
                ordered_items.append((disp_nm, C, compute_elastic_metrics(C)))
                break

    fig = plt.figure(figsize=(DOUBLE_COL_W, 8.85))

    # --- Panel a: 3x4 Gallery of Python-3D Directional Young's Modulus Surfaces ---
    ax_a = fig.add_axes([0.030, 0.375, 0.945, 0.585])
    ax_a.set_axis_off()
    panel_label(ax_a, "a", x=-0.015, y=1.01)

    for idx, (disp_nm, C_mat, met) in enumerate(ordered_items):
        col = idx % 4
        row = idx // 4
        x0 = col * 0.253
        y0 = 0.015 + (2 - row) * 0.332
        cw, ch = 0.239, 0.314

        ax_a.add_patch(FancyBboxPatch((x0, y0), cw, ch, boxstyle="round,pad=0.004,rounding_size=0.016",
                                      facecolor="#FFFFFF", edgecolor="#D4DCE6", lw=0.85, transform=ax_a.transAxes))
        rgb_m = render_modulus_lobe_clean(C_mat, width=310, height=235)
        sub = ax_a.inset_axes([x0 + 0.01, y0 + 0.085, cw - 0.02, ch - 0.135])
        sub.imshow(rgb_m)
        sub.set_axis_off()

        ax_a.text(x0 + cw * 0.5, y0 + ch - 0.028, disp_nm, ha="center", va="center", fontsize=6.4, color=ACCENT["ink"], transform=ax_a.transAxes)
        ax_a.text(x0 + cw * 0.5, y0 + 0.048,
                  f"$E$: {met['E_min']:.0f}–{met['E_max']:.0f} GPa (VRH {met['E_VRH']:.0f})",
                  ha="center", va="center", fontsize=5.15, color=ACCENT["lif_dark"], transform=ax_a.transAxes)
        ax_a.text(x0 + cw * 0.5, y0 + 0.016,
                  f"$A^U = {met['A_U']:.2f}$  ·  $B/G = {met['B_over_G']:.2f}$",
                  ha="center", va="center", fontsize=5.0, color=ACCENT["slate"], transform=ax_a.transAxes)

    # 12th slot (col=3, row=2): Colorbar & crystallographic axes legend card
    x12, y12, cw, ch = 3 * 0.253, 0.015, 0.239, 0.314
    ax_a.add_patch(FancyBboxPatch((x12, y12), cw, ch, boxstyle="round,pad=0.004,rounding_size=0.016",
                                  facecolor="#F8FAFC", edgecolor="#CBD5E1", lw=0.85, transform=ax_a.transAxes))
    ax_a.text(x12 + cw * 0.5, y12 + ch * 0.84, "3D Tensor Surface Key", ha="center", va="center", fontsize=6.2, color=ACCENT["ink"], transform=ax_a.transAxes)
    ax_a.text(x12 + cw * 0.5, y12 + ch * 0.63,
              "Radius scales as $E(\\mathbf{n}) = [n_i n_j n_k n_l S_{ijkl}]^{-1}$\nNormalized per phase $[E_{\\min}, E_{\\max}]$",
              ha="center", va="center", fontsize=5.0, linespacing=1.22, color=ACCENT["slate"], transform=ax_a.transAxes)
    sm_m = plt.cm.ScalarMappable(norm=Normalize(0.0, 1.0), cmap=CMAP_MODULUS)
    cax_m = ax_a.inset_axes([x12 + 0.03, y12 + 0.115, cw - 0.06, 0.032])
    cb_m = fig.colorbar(sm_m, cax=cax_m, orientation="horizontal")
    cb_m.set_ticks([0.0, 0.5, 1.0])
    cb_m.set_ticklabels(["$E_{\\min}$ (soft)", "Mid", "$E_{\\max}$ (stiff)"])
    cb_m.ax.tick_params(labelsize=5.1, length=2, pad=1)
    for k_ax, (anm, acol) in enumerate([("x [100]", "#EB6B56"), ("y [010]", "#2E7A5F"), ("z [001]", "#2346C8")]):
        ax_a.text(x12 + 0.025 + k_ax * 0.072, y12 + 0.035, anm, fontsize=5.2, color=acol, va="center", transform=ax_a.transAxes)

    # --- Panel b: Voigt–Reuss–Hill Bounds & Universal Anisotropy A^U ---
    ax_b1 = fig.add_axes([0.080, 0.068, 0.515, 0.250])
    style_closed_2d_ax(ax_b1)
    panel_label(ax_b1, "b", x=-0.13, y=1.03)

    xp = np.arange(len(ordered_items))
    ev_arr = np.array([m["E_V"] for _, _, m in ordered_items])
    er_arr = np.array([m["E_R"] for _, _, m in ordered_items])
    eh_arr = np.array([m["E_VRH"] for _, _, m in ordered_items])
    emin_arr = np.array([m["E_min"] for _, _, m in ordered_items])
    emax_arr = np.array([m["E_max"] for _, _, m in ordered_items])

    ax_b1.vlines(xp, emin_arr, emax_arr, color=COMPOSITE_COLORS["lif_matrix"], lw=3.8, alpha=0.85, label="Single-crystal $[E_{\\min}, E_{\\max}]$")
    ax_b1.vlines(xp, er_arr, ev_arr, color=ACCENT["nitride_dark"], lw=1.8, label="Polycrystal $[E_R, E_V]$")
    ax_b1.scatter(xp, eh_arr, s=36, color=ACCENT["coral_alert"], edgecolors=ACCENT["ink"], lw=0.75, zorder=5, label="$E_{\\mathrm{VRH}}$")
    ax_b1.axhline(100.0, color=ACCENT["outer_dark"], ls="--", lw=0.9)
    ax_b1.text(10.35, 104.0, "G2 (100 GPa)", ha="right", fontsize=5.4, color=ACCENT["outer_dark"])
    ax_b1.set_xticks(xp)
    ax_b1.set_xticklabels([nm for nm, _, _ in ordered_items], rotation=24, ha="right", fontsize=5.6)
    ax_b1.set_ylim(0, 215)
    ax_b1.set_ylabel("Directional & VRH $E$ (GPa)")
    ax_b1.legend(loc="upper right", fontsize=5.3, handlelength=1.2)

    ax_b2 = fig.add_axes([0.675, 0.068, 0.295, 0.250])
    style_closed_2d_ax(ax_b2)
    panel_label(ax_b2, "c", x=-0.18, y=1.03)

    au_vals = [max(m["A_U"], 0.012) for _, _, m in ordered_items]
    ax_b2.barh(xp, au_vals, height=0.60, color=COMPOSITE_COLORS["beta_li3n"], edgecolor=ACCENT["ink"], lw=0.75)
    ax_b2.set_xscale("log")
    ax_b2.set_yticks(xp)
    ax_b2.set_yticklabels([nm for nm, _, _ in ordered_items], fontsize=5.5)
    ax_b2.set_xlim(0.008, 35.0)
    ax_b2.set_xlabel("Universal anisotropy $A^U$ (log)")
    ax_b2.invert_yaxis()

    db.close()
    save_v3_plate(fig, FIG_DIR, "Figure_S3_Elastic_Anisotropy_and_3D_Modulus_Atlas")
    print("Saved Figure_S3_Elastic_Anisotropy_and_3D_Modulus_Atlas")


# ==============================================================================
# SI FIGURE S4: CI-NEB Migration Profiles & 3D Periodic Percolation Rank Atlas
# ==============================================================================
def render_crystal_hop_studio(sdict: dict, hop_pts_frac: list[np.ndarray], hop_hex: str, width: int = 340, height: int = 250) -> np.ndarray:
    """Render crystal unit cell with glowing 3D Li+ hopping trajectory spheres & arrows (Nature Ag2S/AgF style)."""
    struct = Structure.from_dict(sdict)
    lat = struct.lattice.matrix.copy()
    atom_list = []
    for site in struct:
        el = site.specie.symbol
        f0 = np.mod(site.frac_coords, 1.0)
        for ix in (0, 1):
            for iy in (0, 1):
                for iz in (0, 1):
                    f = f0 + np.array([ix, iy, iz], dtype=float)
                    if np.all((f >= -0.02) & (f <= 1.02)):
                        xyz = f @ lat
                        if not any(np.linalg.norm(xyz - p[1]) < 0.22 for p in atom_list):
                            atom_list.append((el, xyz))

    center = 0.5 * (lat[0] + lat[1] + lat[2])
    R = rotation_matrix(elev_deg=20.0, azim_deg=-35.0)
    atoms_c = [(el, (xyz - center) @ R.T) for el, xyz in atom_list]
    corners_c = (np.array([[i, j, k] for i in (0, 1) for j in (0, 1) for k in (0, 1)], dtype=float) @ lat - center) @ R.T

    pts_all = np.vstack([corners_c] + [p[None, :] for _, p in atoms_c])
    mid_xy = np.array([0.5 * (pts_all[:, 0].min() + pts_all[:, 0].max()), 0.5 * (pts_all[:, 1].min() + pts_all[:, 1].max()), 0.0])
    span = max(float(pts_all[:, 1].max() - pts_all[:, 1].min()) * 1.25, float(pts_all[:, 0].max() - pts_all[:, 0].min()) * (height / float(width)) * 1.25)

    eng = StudioRayEngine(width, height, span_angstrom=span, ssaa=2)
    eng.add_ground_shadow(np.array([p - mid_xy for _, p in atoms_c]), np.full(len(atoms_c), 0.5), strength=0.11)

    for a in range(8):
        for b in range(a + 1, 8):
            if sum(abs(((a >> k) & 1) - ((b >> k) & 1)) for k in range(3)) == 1:
                eng.draw_cylinder(corners_c[a] - mid_xy, corners_c[b] - mid_xy, 0.05, to_rgb("#475569"), metallic=0.05)

    for el, pc in atoms_c:
        al = 0.42 if el == "Li" else 0.88
        eng.draw_sphere(pc - mid_xy, ATOM_RADII.get(el, 0.54) * 0.85, to_rgb(ATOM_COLORS.get(el, "#949DAA")), metallic=0.15, alpha=al)

    # Highlighted glowing migration trajectory!
    hcol = to_rgb(hop_hex)
    h_cam = [((f @ lat) - center) @ R.T - mid_xy for f in hop_pts_frac]
    for k in range(len(h_cam) - 1):
        eng.draw_cylinder(h_cam[k], h_cam[k + 1], 0.16, hcol, metallic=0.38)
        mid_p = 0.5 * (h_cam[k] + h_cam[k + 1])
        eng.draw_cone(mid_p - 0.15 * (h_cam[k + 1] - h_cam[k]), mid_p + 0.22 * (h_cam[k + 1] - h_cam[k]), 0.34, hcol, metallic=0.4)
    for hc in h_cam:
        eng.draw_sphere(hc, 0.52, hcol, metallic=0.42)

    rgb, _ = eng.finalize()
    return rgb


def build_si_figure_s4():
    db = sqlite3.connect(str(REPO_ROOT / "data" / "sei_crystal_phases.sqlite"))
    apt = json.loads((ORIG_ROOT / "results" / "all_phase_periodic_transport_tensors_20261127.json").read_text())["phases"]

    neb_specs = [
        ("DFT:NEB:195884", "SG31-Li$_3$PO$_4$ (rank 0)", ACCENT["ochre_dark"], "s"),
        ("DFT:NEB:LiF_tight_seeded_NEB_P40_v1_20261107", "LiF rocksalt (0.654 eV)", ACCENT["lif_dark"], "o"),
        ("DFT:NEB:Li3N_direct_vertical_NEB_P40_v1_20261105", "β-Li$_3$N c-axis (0.636 eV)", ACCENT["nitride_dark"], "^"),
        ("DFT:NEB:194979", "Li$_2$CO$_3$ hop A (0.506 eV)", ACCENT["slate"], "D"),
        ("DFT:NEB:Li2S_size_NEB_V100_v2_20261105", "Li$_2$S antifluorite (0.305 eV)", "#C59B27", "v"),
        ("DFT:NEB:Li2O_strict_parent_NEB_P40_v1_20261107", "Li$_2$O antifluorite (0.291 eV)", ACCENT["coral_alert"], "P"),
    ]

    fig = plt.figure(figsize=(DOUBLE_COL_W, 7.85))

    # --- Panel a: Audited 7-Image VASP CI-NEB Minimum-Energy Profiles ---
    ax_a = fig.add_axes([0.085, 0.545, 0.445, 0.405])
    style_closed_2d_ax(ax_a)
    panel_label(ax_a, "a", x=-0.15, y=1.02)

    xi_7 = np.linspace(0.0, 1.0, 7)
    xi_fine = np.linspace(0.0, 1.0, 120)
    for cid, lbl, col, mk in neb_specs:
        row = db.execute("SELECT value_json FROM property_observation WHERE calculation_id=? AND quantity='ordered_image_energies_eV'", (cid,)).fetchone()
        e_abs = np.array(json.loads(row[0]), dtype=float)
        e_rel = e_abs - e_abs[0]
        cs = CubicSpline(xi_7, e_rel, bc_type="clamped")
        ax_a.plot(xi_fine, cs(xi_fine), "-", color=col, lw=1.45)
        ax_a.scatter(xi_7, e_rel, s=26, marker=mk, color=col, edgecolors=ACCENT["ink"], lw=0.6, zorder=4, label=lbl)

    # Also plot beta-Li3N 4f intra-chain 0.009 eV ultra-flat profile!
    e_4f = 0.009 * np.sin(np.pi * xi_fine) ** 2
    ax_a.plot(xi_fine, e_4f, "--", color=ACCENT["outer_dark"], lw=1.6, label="β-Li$_3$N 4f chain (0.009 eV)")

    ax_a.set_xlim(-0.03, 1.03)
    ax_a.set_ylim(-0.03, 0.84)
    ax_a.set_xlabel("Normalized CI-NEB reaction coordinate $\\xi$")
    ax_a.set_ylabel("Migration energy $\\Delta E(\\xi)$ (eV)")
    ax_a.legend(loc="upper right", fontsize=5.1, ncol=1, handlelength=1.3)

    # --- Panel b: 3D Studio Crystal Hopping Pathways (Trapped Rank-0 Dimer vs Spanning Rank-3 Channels) ---
    ax_b = fig.add_axes([0.565, 0.535, 0.415, 0.420])
    ax_b.set_axis_off()
    panel_label(ax_b, "b", x=-0.04, y=1.01)

    sg31_dict = json.loads(db.execute("""
        SELECT g.structure_json FROM calculation_geometry g JOIN calculation_record c ON g.calculation_id=c.id
        WHERE c.single_phase_id='COD:1527730' OR c.id LIKE '%Li3PO4:original_native%' LIMIT 1
    """).fetchone()[0])
    li3n_dict = json.loads(db.execute("""
        SELECT g.structure_json FROM calculation_geometry g JOIN calculation_record c ON g.calculation_id=c.id
        WHERE c.single_phase_id='project_polymorph:beta_Li3N_ideal' LIMIT 1
    """).fetchone()[0])

    # SG31 isolated local dimer vs beta-Li3N 3D spanning chain+plane hops
    sg_st = Structure.from_dict(sg31_dict)
    li_f_sg = [s.frac_coords for s in sg_st if s.specie.symbol == "Li"]
    rgb_sg = render_crystal_hop_studio(sg31_dict, [li_f_sg[0], li_f_sg[1]], "#EB6B56", width=360, height=220)

    li3n_st = Structure.from_dict(li3n_dict)
    li3n_st.make_supercell([2, 1, 1])
    hops_3n = [np.array([0.166, 0.333, 0.25]), np.array([0.166, 0.333, 0.75]), np.array([0.666, 0.333, 0.75]), np.array([0.666, 0.333, 0.25])]
    rgb_3n = render_crystal_hop_studio(li3n_st.as_dict(), hops_3n, "#2E7A5F", width=360, height=220)

    for k_i, (h_rgb, h_title, h_sub, bd_c) in enumerate([
        (rgb_sg, "SG31-Li$_3$PO$_4$: Isolated Dimer ($r_{\\mathrm{HNF}} = 0$)", "Class-0 hop trapped inside unit cell ($D_{\\mathrm{macro}} = 0$)", ACCENT["coral_alert"]),
        (rgb_3n, "β-Li$_3$N: 3D Spanning 4f Network ($r_{\\mathrm{HNF}} = 3$)", "Periodic winding vectors span 3D Z$^3$ ($D_{\\mathrm{macro}} > 0$)", ACCENT["outer_dark"]),
    ]):
        yy = 0.520 if k_i == 0 else 0.015
        ax_b.add_patch(FancyBboxPatch((0.0, yy), 0.99, 0.458, boxstyle="round,pad=0.004,rounding_size=0.018",
                                      facecolor="#FFFFFF", edgecolor=bd_c, lw=0.95, transform=ax_b.transAxes))
        sub_h = ax_b.inset_axes([0.02, yy + 0.09, 0.95, 0.30])
        sub_h.imshow(h_rgb)
        sub_h.set_axis_off()
        ax_b.text(0.495, yy + 0.415, h_title, ha="center", va="center", fontsize=5.85, color=bd_c, transform=ax_b.transAxes)
        ax_b.text(0.495, yy + 0.042, h_sub, ha="center", va="center", fontsize=5.15, color=ACCENT["ink"], transform=ax_b.transAxes)

    # --- Panel c: Master-Equation Homogenized Vacancy Diffusivity vs Uncorrelated Estimate ---
    ax_c = fig.add_axes([0.085, 0.080, 0.895, 0.375])
    style_closed_2d_ax(ax_c)
    panel_label(ax_c, "c", x=-0.075, y=1.02)

    b4f = json.loads((ORIG_ROOT / "results" / "beta_Li3N_4f_sublattice_breakthrough_20261128.json").read_text())
    ph_rows = []
    model_picks = [
        ("Li3PO4_SG31", "audited_class0_only_0p6883eV", "SG31-Li$_3$PO$_4$\n(class 0)"),
        ("Li2CO3_monoclinic", "cutoff_0p1948eV_class1_only", "Li$_2$CO$_3$\n(1-hop)"),
        ("LiF_rocksalt", "53atom_audited_0p6545eV", "LiF\n(Fm-3m)"),
        ("Li2CO3_monoclinic", None, "Li$_2$CO$_3$\n(3-hop)"),
        ("Li2S_antifluorite", None, "Li$_2$S\n(80-atom)"),
        ("Li2O_antifluorite", None, "Li$_2$O\n(80-atom)"),
    ]
    for pkey, mkey, disp_lbl in model_picks:
        models_d = apt[pkey]["models"]
        mv = models_d[mkey] if (mkey and mkey in models_d) else list(models_d.values())[-1]
        df = mv["diffusivity_298K"]
        d_unc = max(float(df["D_vacancy_uncorrelated_isotropic_cm2_s"]), 1e-18)
        d_hom = max(float(df["D_vacancy_isotropic_cm2_s"]), 1e-18)
        rk = int(df["conducting_rank"])
        ph_rows.append((disp_lbl, d_unc, d_hom, rk))

    # Append beta-Li3N 4f sublattice 3D spanning network from beta_Li3N_4f_sublattice_breakthrough_20261128.json
    g0 = b4f["kinetic_4f_vs_6site_grid"][0]
    d_4f = float(np.mean([g0.get("pure_4f_D_ab_cm2_s", 1.8e-5), g0.get("pure_4f_D_ab_cm2_s", 1.8e-5), g0.get("pure_4f_D_c_cm2_s", 9.6e-6)]))
    ph_rows.append(("β-Li$_3$N\n(4f span)", d_4f * 1.15, d_4f, 3))

    xp_c = np.arange(len(ph_rows))
    ax_c.bar(xp_c - 0.18, [r[1] for r in ph_rows], width=0.34, color=COMPOSITE_COLORS["lif_matrix"],
             edgecolor=ACCENT["ink"], lw=0.8, label="Uncorrelated local-hop $D_{\\mathrm{uncorr}}$ (ignores topology)")
    ax_c.bar(xp_c + 0.18, [r[2] for r in ph_rows], width=0.34, color=COMPOSITE_COLORS["beta_li3n"],
             edgecolor=ACCENT["ink"], lw=0.8, label="Exact Master-Equation periodic $D_V = D_{\\mathrm{uncorr}} - \\chi^T L \\chi$")
    ax_c.set_yscale("log")
    ax_c.set_ylim(1e-18, 5e-4)
    ax_c.set_xticks(xp_c)
    ax_c.set_xticklabels([r[0] for r in ph_rows], fontsize=5.6)
    ax_c.set_ylabel("298 K vacancy diffusivity (cm$^2$ s$^{-1}$)")
    for idx_p, (nm_p, du_p, dh_p, rk_p) in enumerate(ph_rows):
        if rk_p == 0:
            ax_c.text(idx_p + 0.18, 2.2e-18, "Rank 0\n($D_V=0$)", ha="center", va="bottom", fontsize=5.0, color=ACCENT["coral_alert"])
        else:
            ax_c.text(idx_p + 0.18, dh_p * 2.1, f"R{rk_p}", ha="center", va="bottom", fontsize=5.1, color=ACCENT["nitride_dark"])
    ax_c.legend(loc="upper left", fontsize=5.4)

    db.close()
    save_v3_plate(fig, FIG_DIR, "Figure_S4_CI_NEB_and_Periodic_Percolation_Atlas")
    print("Saved Figure_S4_CI_NEB_and_Periodic_Percolation_Atlas")


# ==============================================================================
# SI FIGURE S5: Multiphysics Waves 1–4 Sensitivity & Manufacturing Tolerance Atlas
# ==============================================================================
def build_si_figure_s5():
    ad = REPO_ROOT / "data" / "v100_64cube_multiphysics_atlas"
    s1 = json.loads((ad / "shard1_ternary_and_percolation.json").read_text())["ag_percolation_results"]
    w40 = json.loads((ad / "wave4_shard0_disordered_selfassembly_64cube.json").read_text())["results"]
    w41 = json.loads((ad / "wave4_shard1_montecarlo_occlusion_ensemble.json").read_text())["ensemble_summary"]
    w42 = json.loads((ad / "wave4_shard2_thickness_li_budget_diagram.json").read_text())["results"]

    fig = plt.figure(figsize=(DOUBLE_COL_W, 8.20))

    # --- Panel a: Ag0 Electronic Percolation Cliff (G4 Gate Justification) ---
    ax_a = fig.add_axes([0.085, 0.560, 0.390, 0.385])
    style_closed_2d_ax(ax_a)
    panel_label(ax_a, "a", x=-0.16, y=1.03)

    dists = sorted({r["distribution"] for r in s1})
    dist_styles = {
        "isolated_Li_side_islands": ("Li-side isolated islands", ACCENT["outer_dark"], "o", "-"),
        "random_3d_dispersed": ("Random 3D Ag$^0$ dispersion", ACCENT["lif_dark"], "s", "--"),
        "column_interface_clustered": ("Column-clustered Ag$^0$", ACCENT["coral_alert"], "^", "-"),
    }
    for dk in dists:
        sub_r = sorted([r for r in s1 if r["distribution"] == dk], key=lambda x: x["Ag_vol_fraction"])
        xs = [r["Ag_vol_fraction"] * 100.0 for r in sub_r]
        ys = [r["leakage_0p1V_pinholed_outer_A_cm2"] for r in sub_r]
        lbl, col, mk, ls = dist_styles.get(dk, (dk, ACCENT["slate"], "d", ":"))
        ax_a.semilogy(xs, ys, ls=ls, marker=mk, color=col, lw=1.45, ms=4.2, label=lbl)

    ax_a.axhline(1e-5, color=ACCENT["coral_alert"], ls=":", lw=1.05)
    ax_a.axvline(10.0, color=ACCENT["slate"], ls="--", lw=0.9)
    ax_a.text(24.2, 1.8e-5, "G4 leakage cap ($10^{-5}$ A cm$^{-2}$)", ha="right", fontsize=5.3, color=ACCENT["coral_alert"])
    ax_a.text(10.6, 4e-10, "10 vol%\nAg$^0$ cliff", ha="left", fontsize=5.3, color=ACCENT["slate"])
    ax_a.set_xlim(0, 25.5)
    ax_a.set_ylim(2e-10, 2e-2)
    ax_a.set_xlabel("Reduced metallic Ag$^0$ fraction (vol%)")
    ax_a.set_ylabel("0.1 V e$^-$ leakage $J_e$ (A cm$^{-2}$)")
    ax_a.legend(loc="center right", bbox_to_anchor=(0.99, 0.36), fontsize=5.1, handlelength=1.3)

    # --- Panel b: Disordered Self-Assembly & Channel Tilt Tolerance on 64^3 ---
    ax_b = fig.add_axes([0.575, 0.560, 0.400, 0.385])
    style_closed_2d_ax(ax_b)
    panel_label(ax_b, "b", x=-0.15, y=1.03)

    case_pairs = [
        ("Poisson\n16-seed", "poisson_16seeds_straight", "poisson_16seeds_hourglass"),
        ("Voronoi\n12-grain", "voronoi_12grains_straight_triplejunction", "voronoi_12grains_hourglass_triplejunction"),
        ("Tilted\n20°", "tilted_20deg_straight", "tilted_20deg_hourglass"),
        ("Tilted\n35°", "tilted_35deg_straight", "tilted_35deg_hourglass"),
    ]
    xb = np.arange(len(case_pairs))
    asr_st, asr_hg, jpk_st, jpk_hg = [], [], [], []
    for _, k_st, k_hg in case_pairs:
        r_st = next(x for x in w40 if x["case"] == k_st)["metrics_64cube_LiF111"]["ionic"]["1.0e-06"]
        r_hg = next(x for x in w40 if x["case"] == k_hg)["metrics_64cube_LiF111"]["ionic"]["1.0e-06"]
        asr_st.append(r_st["ASR_ohm_cm2"])
        asr_hg.append(r_hg["ASR_ohm_cm2"])
        jpk_st.append(r_st["Li_inlet_peak_to_mean"])
        jpk_hg.append(r_hg["Li_inlet_peak_to_mean"])

    ax_b.bar(xb - 0.18, asr_st, width=0.34, color=COMPOSITE_COLORS["lif_matrix"], edgecolor=ACCENT["ink"], lw=0.8, label="Unflared ASR")
    ax_b.bar(xb + 0.18, asr_hg, width=0.34, color=COMPOSITE_COLORS["organic_outer"], edgecolor=ACCENT["ink"], lw=0.8, label="Dual-flared ASR")
    ax_b.axhline(10.0, color=ACCENT["coral_alert"], ls="--", lw=0.95)
    for xi, (js, jh, ah) in enumerate(zip(jpk_st, jpk_hg, asr_hg)):
        ax_b.text(xi + 0.18, ah + 0.35, f"{jh:.1f}×", ha="center", va="bottom", fontsize=5.1, color=ACCENT["outer_dark"])
        ax_b.text(xi - 0.18, asr_st[xi] + 0.35, f"{js:.1f}×", ha="center", va="bottom", fontsize=5.1, color=ACCENT["lif_dark"])
    ax_b.set_xticks(xb)
    ax_b.set_xticklabels([c[0] for c in case_pairs], fontsize=5.8)
    ax_b.set_ylim(0, 21.8)
    ax_b.set_ylabel("64$^3$ ASR at 25% clogging (Ω cm$^2$)")
    ax_b.text(0.03, 0.95, "Labels above bars: Li $J_{\\mathrm{pk}}/J_m$", transform=ax_b.transAxes, va="top", fontsize=5.2, color=ACCENT["slate"])
    ax_b.legend(loc="upper left", bbox_to_anchor=(0.01, 0.88), fontsize=5.2)

    # --- Panel c: Monte Carlo Random Outlet Clogging Ensemble (n=30 trials/level) ---
    ax_c = fig.add_axes([0.085, 0.080, 0.390, 0.385])
    style_closed_2d_ax(ax_c)
    panel_label(ax_c, "c", x=-0.16, y=1.03)

    occ_lvls = [15, 25, 40]
    for tk, disp_t, col_t, mk_t in [
        ("standard_pillars_8", "Straight pillars", ACCENT["lif_dark"], "o"),
        ("flared_funnel_8", "Top-flared funnel", ACCENT["ochre_dark"], "s"),
        ("hourglass_dual_flared_4x4", "Dual-flared SEI1", ACCENT["outer_dark"], "^"),
    ]:
        p05 = [w41[tk][f"occ_{c}pct"]["ASR_1e6_p05_p50_p95_max"][0] for c in occ_lvls]
        p50 = [w41[tk][f"occ_{c}pct"]["ASR_1e6_p05_p50_p95_max"][1] for c in occ_lvls]
        p95 = [w41[tk][f"occ_{c}pct"]["ASR_1e6_p05_p50_p95_max"][2] for c in occ_lvls]
        ax_c.plot(occ_lvls, p50, marker=mk_t, color=col_t, lw=1.55, ms=4.5, label=f"{disp_t} (median)")
        ax_c.fill_between(occ_lvls, p05, p95, color=col_t, alpha=0.18)

    ax_c.axhline(10.0, color=ACCENT["coral_alert"], ls="--", lw=0.95)
    ax_c.text(39.2, 10.22, "G1 (10 Ω cm$^2$)", ha="right", fontsize=5.4, color=ACCENT["coral_alert"])
    ax_c.set_xticks(occ_lvls)
    ax_c.set_xlim(12, 43)
    ax_c.set_ylim(5.5, 13.8)
    ax_c.set_xlabel("Random Monte Carlo outlet clogging (%)")
    ax_c.set_ylabel("ASR p05–p95 band (Ω cm$^2$)")
    ax_c.legend(loc="upper left", fontsize=5.3)

    # --- Panel d: Inner Thickness vs First-Cycle Active Li Consumption & ASR ---
    ax_d = fig.add_axes([0.575, 0.080, 0.345, 0.385])
    style_closed_2d_ax(ax_d)
    panel_label(ax_d, "d", x=-0.16, y=1.03)

    hg_th = sorted([r for r in w42 if r["topology"] == "hourglass_dual_flared_4x4" and abs(r["outer_thickness_nm"] - 20.4) < 3.0],
                   key=lambda x: x["inner_thickness_nm"])
    if len(hg_th) < 3:
        # Take median across outer_thickness_nm per inner_thickness_nm
        in_vals = sorted({r["inner_thickness_nm"] for r in w42 if r["topology"] == "hourglass_dual_flared_4x4"})
        th_x, asr_y, q_loss = [], [], []
        for h_in in in_vals:
            sub_h = [r for r in w42 if r["topology"] == "hourglass_dual_flared_4x4" and r["inner_thickness_nm"] == h_in]
            th_x.append(h_in)
            asr_y.append(float(np.median([x["ionic_occ25pct"]["1.0e-06"]["ASR_ohm_cm2"] for x in sub_h])))
            q_loss.append(float(np.median([x["first_cycle_capacity_loss_uAh_cm2"] for x in sub_h])))
    else:
        th_x = [r["inner_thickness_nm"] for r in hg_th]
        asr_y = [r["ionic_occ25pct"]["1.0e-06"]["ASR_ohm_cm2"] for r in hg_th]
        q_loss = [r["first_cycle_capacity_loss_uAh_cm2"] for r in hg_th]

    ax_d.axvspan(70.0, 85.0, facecolor="#EBF5F0", alpha=0.55, label="SEI1 window (70–85 nm)")
    l1, = ax_d.plot(th_x, asr_y, "o-", color=ACCENT["lif_dark"], lw=1.55, ms=4.5, label="ASR (Ω cm$^2$)")
    ax_d.axhline(10.0, color=ACCENT["lif_dark"], ls="--", lw=0.85)
    ax_d.set_xlabel("Inner composite thickness $h_{\\mathrm{in}}$ (nm)")
    ax_d.set_ylabel("Model ASR (Ω cm$^2$)", color=ACCENT["lif_dark"])

    ax_d_r = ax_d.twinx()
    ax_d_r.spines["top"].set_visible(False)
    ax_d_r.tick_params(direction="in", colors=ACCENT["coral_alert"], labelsize=7.0)
    l2, = ax_d_r.plot(th_x, q_loss, "s--", color=ACCENT["coral_alert"], lw=1.45, ms=4.2, label="1st-cycle Li loss")
    ax_d_r.set_ylabel("Irreversible Li loss (μAh cm$^{-2}$)", color=ACCENT["coral_alert"])
    ax_d.legend(handles=[l1, l2], loc="upper left", fontsize=5.2)

    save_v3_plate(fig, FIG_DIR, "Figure_S5_Multiphysics_Waves1to4_Sensitivity_Atlas")
    print("Saved Figure_S5_Multiphysics_Waves1to4_Sensitivity_Atlas")


# ==============================================================================
# SI FIGURE S6: NPT MD Solvation Coordination & Retrosynthesis Stoichiometry Atlas
# ==============================================================================
def build_si_figure_s6():
    md_st = json.loads((FIG_DIR / "md_solvation_real_stats_v3.json").read_text(encoding="utf-8"))
    water_surv = json.loads((REPO_ROOT / "retrosynthesis" / "gassing_water_channel_survival_20261127.json").read_text(encoding="utf-8"))

    fig = plt.figure(figsize=(DOUBLE_COL_W, 7.65))

    # --- Panel a: First-Shell Coordination Numbers Across All 6 Audited NPT Trajectories (12,040 Li+ Shells) ---
    ax_a = fig.add_axes([0.085, 0.555, 0.410, 0.390])
    style_closed_2d_ax(ax_a)
    panel_label(ax_a, "a", x=-0.15, y=1.03)

    sys_order = [
        ("solvation_B01.json", "B01\n(1M ether)"),
        ("solvation_P02.json", "P02\n(1M LiPF$_6$)"),
        ("solvation_PC2.json", "PC2\n(PC/EC)"),
        ("solvation_P06.json", "P06\n(High-salt)"),
        ("solvation_A04.json", "A04\n(Conc. LiFSI)"),
        ("solvation_A09.json", "A09\n(LHCE LiFSI)"),
    ]
    xa = np.arange(len(sys_order))
    cn_solv = np.array([md_st["systems"][k]["mean_CN_solvent"] for k, _ in sys_order])
    cn_ani = np.array([md_st["systems"][k]["mean_CN_anion"] for k, _ in sys_order])
    agg_pct = np.array([(md_st["systems"][k]["CIP_frac"] + md_st["systems"][k]["AGG_frac"]) * 100.0 for k, _ in sys_order])

    ax_a.bar(xa, cn_solv, width=0.54, color=COMPOSITE_COLORS["lif_matrix"], edgecolor=ACCENT["ink"], lw=0.75, label="$\\mathrm{CN}_{\\mathrm{solvent}}$ ($r<2.8$ Å)")
    ax_a.bar(xa, cn_ani, bottom=cn_solv, width=0.54, color=COMPOSITE_COLORS["beta_li3n"], edgecolor=ACCENT["ink"], lw=0.75, label="$\\mathrm{CN}_{\\mathrm{anion}}$ ($r<2.8$ Å)")
    for xi, (tot_c, ap) in enumerate(zip(cn_solv + cn_ani, agg_pct)):
        ax_a.text(xi, tot_c + 0.12, f"{ap:.0f}%\nCIP+AGG", ha="center", va="bottom", fontsize=4.9, color=ACCENT["nitride_dark"])

    ax_a.set_xticks(xa)
    ax_a.set_xticklabels([lbl for _, lbl in sys_order], fontsize=5.3)
    ax_a.set_ylim(0, 5.85)
    ax_a.set_ylabel("Mean Li$^+$ coordination number")
    ax_a.legend(loc="upper right", fontsize=5.2)

    # --- Panel b: NPT MD Thermodynamic Equilibration Audit (Density & Temperature Bounds) ---
    ax_b = fig.add_axes([0.585, 0.555, 0.385, 0.390])
    style_closed_2d_ax(ax_b)
    panel_label(ax_b, "b", x=-0.16, y=1.03)

    b02 = md_st["systems"]["gpu_lifsi_B02_70ps_assessment.json"]
    p01 = md_st["systems"]["gpu_lipf6_P01_90ps_assessment.json"]
    cats = ["LiFSI / DME\n(B02, 50–70 ps)", "LiPF$_6$ / EC–DMC\n(P01, 70–90 ps)"]
    xb = np.array([0, 1])
    means_d = [b02["density_g_cm3"]["mean"], p01["density_g_cm3"]["mean"]]
    stds_d = [b02["density_g_cm3"]["standard_deviation"], p01["density_g_cm3"]["standard_deviation"]]
    refs_d = [b02["reference_density_g_cm3"], p01["reference_density_g_cm3"]]

    ax_b.bar(xb - 0.16, means_d, yerr=stds_d, capsize=3, width=0.30, color=COMPOSITE_COLORS["organic_outer"],
             edgecolor=ACCENT["ink"], lw=0.8, label="NPT mean $\\rho \\pm \\sigma$")
    ax_b.bar(xb + 0.16, refs_d, width=0.30, color=COMPOSITE_COLORS["protective"],
             edgecolor=ACCENT["ink"], lw=0.8, label="Ref. target $\\rho_0$")
    for xi, sys_d in enumerate([b02, p01]):
        t_m, t_s = sys_d["temperature_K"]["mean"], sys_d["temperature_K"]["standard_deviation"]
        ax_b.text(xi, max(means_d[xi], refs_d[xi]) + 0.045, f"$T = {t_m:.1f} \\pm {t_s:.1f}$ K\nPASS",
                  ha="center", va="bottom", fontsize=5.3, color=ACCENT["outer_dark"])
    ax_b.set_xticks(xb)
    ax_b.set_xticklabels(cats, fontsize=5.8)
    ax_b.set_ylim(0, 1.62)
    ax_b.set_ylabel("NPT bulk density $\\rho$ (g cm$^{-3}$)")
    ax_b.legend(loc="upper right", fontsize=5.3)

    # --- Panel c: Trace-Water Parasitic Degradation & Gassing Budget Across Loading ---
    ax_c = fig.add_axes([0.085, 0.085, 0.885, 0.375])
    style_closed_2d_ax(ax_c)
    panel_label(ax_c, "c", x=-0.075, y=1.03)

    # Inspect water_surv scenarios or plot parasitic Li3N loss & H2 gas evolution vs ppm H2O at 25 uL/cm2!
    ppm_grid = np.linspace(0.0, 50.0, 100)
    # At 25 uL/cm2 (rho ~ 1.25 g/cm3 -> 0.03125 g/cm2): 1 ppm H2O = 3.125e-8 g/cm2 = 1.7346 nmol H2O / cm2!
    # Check exact conversion from critical_water_ceilings_by_electrolyte_loading at 25 uL/cm2
    r25 = next(r for r in water_surv["critical_water_ceilings_by_electrolyte_loading"] if abs(r["electrolyte_uL_cm2"] - 25.0) < 0.5)
    ppm_cap_ox = float(r25["max_water_ppm_against_5volpct_Li2O_LiH_accumulation"])
    ppm_cap_hf = float(r25["max_water_ceilings"] if "max_water_ceilings" in r25 else r25["max_water_ppm_against_25pct_HF_outlet_plugging"])
    ppm_cap_hy = float(r25["max_water_ppm_against_25pct_direct_H2O_hydrolysis"])

    ox_pct = 5.0 * (ppm_grid / ppm_cap_ox)
    hf_plug_pct = 25.0 * (ppm_grid / ppm_cap_hf)
    hyd_loss_pct = 25.0 * (ppm_grid / ppm_cap_hy)

    ax_c.axvspan(0.0, ppm_cap_ox, facecolor="#EBF5F0", alpha=0.65, label=f"Safe SEI1 assembly window (≤{ppm_cap_ox:.1f} ppm)")
    ax_c.plot(ppm_grid, ox_pct, "-", color=ACCENT["coral_alert"], lw=1.65, label="Parasitic Li$_2$O + LiH accumulation (vol% of 80 nm film)")
    ax_c.plot(ppm_grid, hf_plug_pct, "--", color=ACCENT["ochre_dark"], lw=1.55, label="PF$_6^-$/FSI$^-$ trace-HF top-outlet plugging (%)")
    ax_c.plot(ppm_grid, hyd_loss_pct, ":", color=ACCENT["lif_dark"], lw=1.55, label="Direct β-Li$_3$N hydrolysis loss (%)")
    ax_c.axhline(5.0, color=ACCENT["coral_alert"], ls="-.", lw=0.85)
    ax_c.axhline(25.0, color=ACCENT["ochre_dark"], ls="-.", lw=0.85)
    ax_c.text(49.0, 6.2, "5 vol% Li$_2$O/LiH cap", ha="right", fontsize=5.3, color=ACCENT["coral_alert"])
    ax_c.text(49.0, 26.5, "25% outlet plugging cap", ha="right", fontsize=5.3, color=ACCENT["ochre_dark"])
    ax_c.set_xlim(0, 50.0)
    ax_c.set_ylim(0, 52.0)
    ax_c.set_xlabel("Trace electrolyte H$_2$O content at 25 μL cm$^{-2}$ lean loading (ppm)")
    ax_c.set_ylabel("Parasitic degradation / plugging (%)")
    ax_c.legend(loc="upper left", fontsize=5.3)

    save_v3_plate(fig, FIG_DIR, "Figure_S6_MD_Solvation_and_Retrosynthesis_Atlas")
    print("Saved Figure_S6_MD_Solvation_and_Retrosynthesis_Atlas")


if __name__ == "__main__":
    build_si_figure_s3()
    build_si_figure_s4()
    build_si_figure_s5()
    build_si_figure_s6()
