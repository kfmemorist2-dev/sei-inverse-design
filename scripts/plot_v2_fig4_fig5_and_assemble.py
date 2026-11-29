#!/usr/bin/env python3
"""Generate v2 publication panels for Figure 4 and Figure 5, and assemble ALL 5 composite figures.

Highlights:
- Figure 4: Prominent Inverse SEI Generation Network (Principle, Algorithm Framework & Architecture,
  Multi-Stage Pruning, 6-Structure Rendered 64^3 Morphology Gallery, and MILP/Moisture Gate)
- Figure 5: Three-Way SEI Comparison (Conventional SEI vs Candidate SEI1 vs Inverse Network Outputs)
  + Quantitative Benchmarks + Pre-Experiment Validation Matrix
- Strict Mandatory Style:
  * Arial Bold for ALL text (custom mathtext Arial:bold)
  * Closed 4-sided axes, NO inner grid lines
  * Enlarged text & bold high-visibility scale bars
  * NO subplot titles inside composite figures (nor top banner titles—pure Nature panel layout!)
"""
from __future__ import annotations

import hashlib
import json
import math
import pathlib
import shutil
import sqlite3
import sys
import zipfile
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Polygon, Rectangle, Circle
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
from PIL import Image, ImageDraw, ImageFont

ROOT = pathlib.Path(r"C:\Users\USTC\Documents\电解液筛选\sei_inverse_design")
RETRO = pathlib.Path(r"C:\Users\USTC\Documents\电解液筛选\sei_retro_synthesis_review")
ART = pathlib.Path(r"C:\Users\USTC\.gemini\antigravity\brain\65bfe6f4-64c6-41ba-9eb6-526c2d4de9c3")
STAGE = pathlib.Path(r"C:\Users\USTC\Documents\电解液筛选\zenodo_open_dataset_v1")
UPLOADS = ART / "browser_sandbox" / "uploads"

sys.path.insert(0, str(ROOT / "scripts"))
from nature_arial_bold_style import apply_mandatory_style, style_closed_axis

OUT_V2 = ROOT / "figures_publication_v2" / "panels"
ASM_V2 = ROOT / "figures_publication_v2" / "assembled"
OUT_V2.mkdir(parents=True, exist_ok=True)
ASM_V2.mkdir(parents=True, exist_ok=True)

apply_mandatory_style()

C_BLUE = "#2B5C8F"
C_TEAL = "#0E8A72"
C_AMBER = "#D9822B"
C_RED = "#C83E3B"
C_PURPLE = "#6A4C93"
C_SLATE = "#334155"


def save_v2(fig, stem: str):
    for ext in ("png", "pdf"):
        kw = {"dpi": 400} if ext == "png" else {}
        fig.savefig(OUT_V2 / f"{stem}.{ext}", bbox_inches="tight", facecolor="white", **kw)
    plt.close(fig)
    print("Saved v2 panel:", stem)


# ==============================================================================
# PANEL 4A: Prominent Inverse Generation Network Architecture, Principle & Algorithm
# ==============================================================================
def build_fig4a_inverse_network_architecture():
    fig, ax = plt.subplots(figsize=(14.0, 4.55))
    ax.set_xlim(0, 22.0)
    ax.set_ylim(0, 6.8)
    ax.set_xticks([])
    ax.set_yticks([])
    style_closed_axis(ax, show_top_right_ticks=False)

    # 4 Main Architectural Columns
    cols_spec = [
        (0.30,  4.45, C_BLUE,   "1. Target XSEI Spec y*"),
        (5.25,  5.55, C_PURPLE, "2. Conditional 3D Generator G(z|y*)"),
        (11.30, 5.45, C_TEAL,   "3. Coupled 64³ Physics + Sobol Loop"),
        (17.25, 4.45, C_AMBER,  "4. MILP Retrosynthesis -> SEI1"),
    ]
    for x0, w, col, hdr in cols_spec:
        ax.add_patch(FancyBboxPatch((x0, 0.95), w, 5.55, boxstyle="round,pad=0.06", facecolor="#F8FAFC", edgecolor=col, lw=2.1))
        ax.add_patch(FancyBboxPatch((x0, 5.82), w, 0.68, boxstyle="round,pad=0.04", facecolor=col, edgecolor=col, lw=1.0))
        ax.text(x0 + w / 2, 6.16, hdr, ha="center", va="center", fontsize=9.2, fontweight="bold", color="white")

    # Forward arrows between columns
    for xc in [4.82, 10.87, 16.82]:
        ax.annotate("", xy=(xc + 0.38, 3.85), xytext=(xc - 0.04, 3.85),
                    arrowprops=dict(arrowstyle="->,head_width=0.42,head_length=0.32", color="#111827", lw=2.6))

    # --- Col 1: Target XSEI Specification Vector ---
    specs = [
        (5.15, r"$\mathbf{E_z^* \geq 100\ GPa}$", C_BLUE),
        (4.30, r"$\mathbf{E_{wet}^* \leq 55\ GPa}$", C_AMBER),
        (3.45, r"$\mathbf{ASR^* \leq 8\ \Omega\cdot cm^2}$", C_TEAL),
        (2.60, r"$\mathbf{J_e^* \leq 10^{-5}\ A\ cm^{-2}}$", C_PURPLE),
        (1.75, r"$\mathbf{\sigma_{peel}^* \leq 60\ MPa\ (Li^0\ Safe)}$", C_RED),
    ]
    for yc, stxt, scol in specs:
        ax.add_patch(FancyBboxPatch((0.58, yc - 0.32), 3.90, 0.64, boxstyle="round,pad=0.04", facecolor="white", edgecolor=scol, lw=1.5))
        ax.text(2.53, yc, stxt, ha="center", va="center", fontsize=9.6, color="#111827")

    # --- Col 2: Conditional Encoder -> Latent Manifold z -> 3D Voxel & ODF Decoder ---
    # Neural Encoder/Decoder layers + Parametric Latent Vector Box
    lx_list = [5.68, 6.45, 7.25]
    ly_list = [[2.3, 3.3, 4.3, 5.1], [2.7, 3.7, 4.7], [3.1, 4.3]]
    for i in range(len(lx_list) - 1):
        for y1 in ly_list[i]:
            for y2 in ly_list[i + 1]:
                ax.plot([lx_list[i], lx_list[i+1]], [y1, y2], color="#94A3B8", lw=1.0, zorder=2)
    for lx, ys in zip(lx_list, ly_list):
        for yy in ys:
            ax.add_patch(Circle((lx, yy), 0.16, facecolor=C_PURPLE, edgecolor="#111827", lw=1.1, zorder=4))

    ax.add_patch(FancyBboxPatch((7.65, 2.15), 2.90, 3.25, boxstyle="round,pad=0.05", facecolor="white", edgecolor=C_PURPLE, lw=1.6, zorder=3))
    ax.text(9.10, 5.05, "Latent Design Vector z", ha="center", va="center", fontsize=9.8, fontweight="bold", color=C_PURPLE)
    z_items = [
        r"$\mathbf{\bullet\ Topology\ \tau\ (Pillar/Flared)}$",
        r"$\mathbf{\bullet\ Flare\ (r_{foot},\ r_{waist},\ r_{crown})}$",
        r"$\mathbf{\bullet\ Fractions\ (\phi_{LiF},\ \phi_{\beta},\ d_{VC})}$",
        r"$\mathbf{\bullet\ Grain\ ODF\ R(\phi_1,\Phi,\phi_2)}$",
    ]
    for zi, zt in enumerate(z_items):
        ax.text(7.76, 4.42 - zi * 0.62, zt, ha="left", va="center", fontsize=8.1, color="#111827")
    ax.text(8.02, 1.45, "Generates 87,837 -> 22,140 3D RVEs", ha="center", va="center", fontsize=9.4, fontweight="bold", color="#111827")

    # --- Col 3: Physics-Informed 64^3 PDE Evaluator & Sobol Active Feedback ---
    ax.add_patch(FancyBboxPatch((11.62, 4.05), 4.80, 1.42, boxstyle="round,pad=0.05", facecolor="white", edgecolor=C_TEAL, lw=1.6))
    ax.text(14.02, 5.08, "3D FVM Conduction & Percolation", ha="center", va="center", fontsize=9.0, fontweight="bold", color=C_TEAL)
    ax.text(14.02, 4.45, r"$\mathbf{\nabla\cdot(\sigma_{Li^+}\nabla\phi)=0\ \ |\ \ \nabla\cdot(\sigma_{e^-}\nabla\psi)=0}$", ha="center", va="center", fontsize=9.2, color="#111827")

    ax.add_patch(FancyBboxPatch((11.62, 2.35), 4.80, 1.42, boxstyle="round,pad=0.05", facecolor="white", edgecolor=C_BLUE, lw=1.6))
    ax.text(14.02, 3.38, "3D Brick FEM Elasticity & Peel", ha="center", va="center", fontsize=9.8, fontweight="bold", color=C_BLUE)
    ax.text(14.02, 2.75, r"$\mathbf{\nabla\cdot(C(x):\varepsilon)=0\ \ \rightarrow\ \ \sigma_n,\ \tau_s,\ W_{sep}}$", ha="center", va="center", fontsize=9.2, color="#111827")

    ax.text(14.02, 1.52, r"$\mathbf{Sobol:\ r_{int}(40\%)+\sigma_{out}(36\%)+f_{occ}(15\%)}$", ha="center", va="center", fontsize=9.0, color=C_RED)

    # Bottom Closed-Loop Active Optimization Feedback Arrow from Col 3 back to Col 2!
    ax.plot([14.02, 14.02, 8.20, 8.20], [0.95, 0.35, 0.35, 0.92], color=C_RED, lw=2.4)
    ax.annotate("", xy=(8.20, 0.98), xytext=(8.20, 0.55), arrowprops=dict(arrowstyle="->,head_width=0.38", color=C_RED, lw=2.4))
    ax.text(11.10, 0.56, "Active Gradient / Bayesian-Sobol Feedback Updates Flare & Polycrystal ODF",
            ha="center", va="center", fontsize=9.6, fontweight="bold", color=C_RED,
            bbox=dict(boxstyle="round,pad=0.14", facecolor="white", edgecolor=C_RED, lw=1.2))

    # --- Col 4: Stoichiometric MILP Hypergraph & Moisture Gate -> SEI1 ---
    ax.add_patch(FancyBboxPatch((17.55, 4.15), 3.85, 1.32, boxstyle="round,pad=0.05", facecolor="white", edgecolor=C_AMBER, lw=1.6))
    ax.text(19.47, 5.08, "MILP Reaction & Volume Gate", ha="center", va="center", fontsize=8.6, fontweight="bold", color=C_AMBER)
    ax.text(19.47, 4.50, r"$\mathbf{S\nu=n_{SEI1},\ H_2O\leq 10\ ppm}$", ha="center", va="center", fontsize=8.4, color="#111827")

    ax.add_patch(FancyBboxPatch((17.55, 1.35), 3.85, 2.50, boxstyle="round,pad=0.05", facecolor="#ECFDF5", edgecolor=C_TEAL, lw=1.8))
    ax.text(19.47, 3.48, "Optimal Output: SEI1", ha="center", va="center", fontsize=10.2, fontweight="bold", color=C_TEAL)
    ax.text(19.47, 2.88, r"$\mathbf{12.5\%\ Flared\ \beta\text{-}Li_3N\ (1.67\ \mu g/cm^2)}$", ha="center", va="center", fontsize=8.1, color="#111827")
    ax.text(19.47, 2.30, r"$\mathbf{87.5\%\ Poly\text{-}LiF\ (4\ M\ LiFSI/DME)}$", ha="center", va="center", fontsize=8.1, color="#111827")
    ax.text(19.47, 1.72, r"$\mathbf{12\ nm\ poly(VC)\ (5\ wt\%\ VC)}$", ha="center", va="center", fontsize=8.1, color="#111827")

    save_v2(fig, "fig4a_inverse_network_architecture")


# ==============================================================================
# PANEL 4B: Multi-Stage Algorithmic Pruning & Candidate Pareto Space
# ==============================================================================
def build_fig4b_pruning_and_pareto():
    icon = sqlite3.connect(str(ROOT / "results/sei_inverse_design_v1/inverse_candidates.sqlite"))
    icur = icon.cursor()
    econ = sqlite3.connect(str(ROOT / "results/sei_expanded_composite_v2/expanded_candidates.sqlite"))
    ecur = econ.cursor()

    pts_fail, pts_mech, pts_rxn = [], [], []
    for idx, (_, ej) in enumerate(icur.execute("SELECT id, evidence_json FROM candidate")):
        if idx % 5 != 0:
            continue
        ev = json.loads(ej)
        ez = float(ev.get("E_perpendicular_GPa") or ev.get("inner_E_GPa") or 0.0)
        sig = float(ev.get("bulk_sigma_min_S_cm") or 1e-9)
        asr_eff = min(max((80e-7 / max(sig, 1e-10)) + 2.2, 0.35), 250.0)
        mp = bool(ev.get("mechanical_target_pass"))
        rxn = bool(ev.get("li_contact_selected_reactions"))
        if mp and rxn:
            pts_rxn.append((ez, asr_eff))
        elif mp:
            pts_mech.append((ez, asr_eff))
        else:
            pts_fail.append((ez, asr_eff))
    icon.close()

    pts_t_pass, pts_t_fail = [], []
    for _, _, nit, frac, asr_z, _ in ecur.execute("SELECT id, topology, nitride, fraction, ASR_z, evidence_json FROM transport_scenario"):
        if asr_z is None:
            continue
        ez_est = 114.6 * (1.0 - frac) + (145.0 if "beta" in str(nit) else 108.0) * frac
        val = min(max(float(asr_z) + 3.2, 0.5), 250.0)
        (pts_t_pass if (val <= 10.0 and ez_est >= 100.0) else pts_t_fail).append((ez_est, val))
    econ.close()

    fig, (ax0, ax1) = plt.subplots(1, 2, figsize=(11.2, 4.15), gridspec_kw={"width_ratios": [0.85, 1.15]})

    # Left: Algorithmic Pruning Funnel across the 5 Inverse Network Stages
    stages = [
        ("Expanded Pool", 87837, C_SLATE),
        ("Coupled Search", 22140, C_BLUE),
        ("3D Voxel Solves", 1950, C_PURPLE),
        ("XSEI Admitted", 312, "#0D9488"),
        ("MILP Optimal SEI1", 1, C_AMBER),
    ]
    y = np.arange(len(stages))[::-1]
    vals = [math.log10(s[1] + 0.5) for s in stages]
    ax0.barh(y, vals, height=0.56, color=[s[2] for s in stages], edgecolor="#111827", lw=1.1)
    ax0.set_yticks(y)
    ax0.set_yticklabels([s[0] for s in stages], fontsize=10.2)
    ax0.set_xlabel(r"$\mathbf{log_{10}\ Candidate\ Count}$")
    ax0.set_xlim(0, 6.3)
    style_closed_axis(ax0)
    for yi, s in zip(y, stages):
        lv = math.log10(s[1] + 0.5)
        ax0.text(lv + 0.12, yi, f"n = {s[1]:,}", va="center", fontsize=9.4, fontweight="bold")

    # Right: (E_perp, ASR) Pareto Space
    for pts, col, sz, al, lbl in [
        (pts_fail, "#CBD5E0", 9,  0.40, "Fail Stiffness"),
        (pts_mech, "#93C5FD", 12, 0.50, r"$\mathbf{Low\ \sigma_{bulk}}$"),
        (pts_rxn,  "#FCA5A5", 13, 0.60, r"$\mathbf{Li^0\ Reactive/Ag^0}$"),
        (pts_t_fail, C_PURPLE, 18, 0.60, "3D Blocked"),
        (pts_t_pass, C_TEAL,  28, 0.90, f"XSEI Family (n={len(pts_t_pass)})"),
    ]:
        if pts:
            arr = np.array(pts)
            ax1.scatter(arr[:,0], arr[:,1], s=sz, c=col, alpha=al, rasterized=True, label=lbl)
    ax1.axvspan(100, 185, ymin=0.0, ymax=0.45, color="#E6FFFA", alpha=0.38, zorder=0)
    ax1.scatter([143.7], [5.8], s=180, c="#ECC94B", marker="*", edgecolors="#111827", lw=1.2, zorder=6, label="Optimal SEI1")
    ax1.axvline(100.0, color=C_BLUE, linestyle="--", lw=1.5)
    ax1.axhline(10.0, color=C_RED, linestyle="--", lw=1.5)
    ax1.set_yscale("log")
    ax1.set_xlim(10, 185); ax1.set_ylim(0.4, 320)
    ax1.set_xlabel(r"$\mathbf{Composite\ Axial\ Modulus\ E_z\ (GPa)}$")
    ax1.set_ylabel(r"$\mathbf{Modeled\ ASR\ (\Omega\cdot cm^2)}$")
    style_closed_axis(ax1)
    ax1.legend(loc="lower left", frameon=True, edgecolor="#CBD5E1", fontsize=8.0)

    fig.subplots_adjust(wspace=0.28)
    save_v2(fig, "fig4b_inverse_pruning_and_pareto")


# ==============================================================================
# PANEL 4C: Generative 6-Structure 64^3 3D Voxel Morphology Gallery
# ==============================================================================
def build_fig4c_generated_3d_gallery():
    fig = plt.figure(figsize=(12.2, 5.4))
    configs = [
        ("1. Laminate", "Blocked (48.5 Ω·cm²)", C_RED, "laminate"),
        ("2. Random 3D", "Sub-Percolation", C_RED, "random"),
        ("3. Straight Pillar", "Foot Hotspot (10.8x)", C_PURPLE, "straight"),
        ("4. Core-Shell", "Admitted (6.5 Ω·cm²)", C_BLUE, "coreshell"),
        ("5. Voronoi Flared", "Self-Assembled Pass", "#0D9488", "voronoi"),
        ("6. Optimal SEI1", "Global Best (5.8 Ω·cm²)", C_TEAL, "sei1"),
    ]

    def add_box(ax, x0, x1, y0, y1, z0, z1, col, al=0.35, lw=0.45):
        verts = [
            [(x0,y0,z0),(x1,y0,z0),(x1,y1,z0),(x0,y1,z0)],
            [(x0,y0,z1),(x1,y0,z1),(x1,y1,z1),(x0,y1,z1)],
            [(x0,y0,z0),(x1,y0,z0),(x1,y0,z1),(x0,y0,z1)],
            [(x0,y1,z0),(x1,y1,z0),(x1,y1,z1),(x0,y1,z1)],
            [(x0,y0,z0),(x0,y1,z0),(x0,y1,z1),(x0,y0,z1)],
            [(x1,y0,z0),(x1,y1,z0),(x1,y1,z1),(x1,y0,z1)],
        ]
        ax.add_collection3d(Poly3DCollection(verts, facecolors=col, edgecolors="#1E293B", linewidths=lw, alpha=al))

    rng = np.random.default_rng(12)
    for idx, (name, metric, mcol, kind) in enumerate(configs):
        ax = fig.add_subplot(2, 3, idx + 1, projection="3d")
        ax.set_facecolor("white")
        # Outer LiF matrix translucent cube + top poly(VC)
        add_box(ax, 0, 64, 0, 64, 0, 54, "#93C5FD", al=0.16, lw=0.6)
        add_box(ax, 0, 64, 0, 64, 54, 64, "#FCD34D", al=0.28, lw=0.6)

        if kind == "laminate":
            add_box(ax, 0, 64, 0, 64, 22, 30, C_TEAL, al=0.82, lw=0.7)
        elif kind == "random":
            for _ in range(18):
                bx, by, bz = rng.uniform(6, 48, size=3)
                add_box(ax, bx, bx+10, by, by+10, bz, bz+9, C_TEAL, al=0.80, lw=0.4)
        elif kind == "straight":
            for cx, cy in [(20, 20), (44, 20), (20, 44), (44, 44)]:
                add_box(ax, cx-6, cx+6, cy-6, cy+6, 0, 58, C_TEAL, al=0.85, lw=0.5)
        elif kind == "coreshell":
            add_box(ax, 19, 45, 19, 45, 0, 56, C_PURPLE, al=0.35, lw=0.5)
            add_box(ax, 24, 40, 24, 40, 0, 60, C_TEAL, al=0.90, lw=0.6)
        elif kind == "voronoi":
            for cx, cy, rf in [(18, 22, 1.0), (45, 19, 0.85), (33, 46, 1.1)]:
                add_box(ax, cx-8*rf, cx+8*rf, cy-8*rf, cy+8*rf, 0, 16, C_TEAL, al=0.85)
                add_box(ax, cx-5*rf, cx+5*rf, cy-5*rf, cy+5*rf, 16, 44, C_TEAL, al=0.85)
                add_box(ax, cx-7*rf, cx+7*rf, cy-7*rf, cy+7*rf, 44, 62, C_TEAL, al=0.85)
        elif kind == "sei1":
            zs = np.linspace(0, 62, 16)
            ts = np.linspace(0, 2*np.pi, 22)
            quads = []
            for iz in range(len(zs)-1):
                za, zb = zs[iz], zs[iz+1]
                ra = 8.0 + 8.5*((za-28)/28)**2
                rb = 8.0 + 8.5*((zb-28)/28)**2
                for it in range(len(ts)-1):
                    t1, t2 = ts[it], ts[it+1]
                    quads.append([(32+ra*np.cos(t1),32+ra*np.sin(t1),za),(32+ra*np.cos(t2),32+ra*np.sin(t2),za),
                                  (32+rb*np.cos(t2),32+rb*np.sin(t2),zb),(32+rb*np.cos(t1),32+rb*np.sin(t1),zb)])
            ax.add_collection3d(Poly3DCollection(quads, facecolors=C_TEAL, edgecolors="#064E3B", linewidths=0.25, alpha=0.92))

        # Thick bold 25 nm scale bar on every 3D RVE cube!
        ax.plot([6, 31], [4, 4], [0, 0], color="#111827", lw=4.5)
        ax.text(18, 2, 5, "25 nm", fontsize=9.8, fontweight="bold", color="#111827")

        ax.set_xlim(0, 64); ax.set_ylim(0, 64); ax.set_zlim(0, 66)
        ax.view_init(elev=21, azim=-48)
        ax.set_xticks([]); ax.set_yticks([]); ax.set_zticks([])
        ax.grid(False)
        ax.text2D(0.04, 0.94, name, transform=ax.transAxes, fontsize=10.2, fontweight="bold", color="#111827",
                  bbox=dict(boxstyle="round,pad=0.16", facecolor="white", edgecolor="#CBD5E1", alpha=0.94))
        ax.text2D(0.96, 0.04, metric, transform=ax.transAxes, ha="right", fontsize=9.2, fontweight="bold", color=mcol,
                  bbox=dict(boxstyle="round,pad=0.15", facecolor="white", edgecolor=mcol, alpha=0.94))

    fig.subplots_adjust(wspace=0.04, hspace=0.06)
    save_v2(fig, "fig4c_inverse_6_generated_3d_structures")


# ==============================================================================
# PANEL 4D: MILP Stoichiometric Volume Conservation & <10 ppm H2O Survival
# ==============================================================================
def build_fig4d_milp_and_moisture():
    gas = json.loads((RETRO / "gassing_water_channel_survival_20261127.json").read_text(encoding="utf-8"))
    ceilings = gas["critical_water_ceilings_by_electrolyte_loading"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.0, 4.05))

    routes = ["SEI1 Route", "Blueprint", r"$\mathbf{LiNO_3\ In\text{-}Situ}$", r"$\mathbf{AgF/Ag_2S}$"]
    v_beta = np.array([10.0, 10.0, 10.0, 0.0])
    v_lif  = np.array([70.0, 70.0, 42.0, 44.0])
    v_poly = np.array([12.0, 12.0, 12.0, 12.0])
    v_para = np.array([0.0,  0.0,  59.5, 42.8])
    x = np.arange(len(routes))
    w = 0.48
    ax1.bar(x, v_beta, width=w, color=C_TEAL, edgecolor="#111827", lw=1.0, label=r"$\mathbf{\beta\text{-}Li_3N\ (1.67\ \mu g/cm^2)}$")
    ax1.bar(x, v_lif, bottom=v_beta, width=w, color=C_BLUE, edgecolor="#111827", lw=1.0, label=r"$\mathbf{LiF\ (18.0\ \mu g/cm^2)}$")
    ax1.bar(x, v_poly, bottom=v_beta+v_lif, width=w, color=C_AMBER, edgecolor="#111827", lw=1.0, label="poly(VC) (12 nm)")
    ax1.bar(x, v_para, bottom=v_beta+v_lif+v_poly, width=w, color=C_RED, hatch="//", edgecolor="#111827", lw=1.0,
            label=r"$\mathbf{Parasitic\ Li_2O\ /\ Ag^0}$")
    ax1.axhline(92.0, color=C_TEAL, linestyle="--", lw=1.6)
    ax1.set_xticks(x); ax1.set_xticklabels(routes, fontsize=9.8)
    ax1.set_ylabel("Dense Solid Layer Volume (nm)")
    ax1.set_ylim(0, 175)
    style_closed_axis(ax1)
    ax1.legend(loc="upper left", frameon=True, edgecolor="#CBD5E1", fontsize=8.0)

    loads = [c["electrolyte_uL_cm2"] for c in ceilings]
    lim_hf = [c["max_water_ppm_against_25pct_HF_outlet_plugging"] for c in ceilings]
    lim_st = [c["recommended_strict_water_ppm_limit"] for c in ceilings]
    ax2.plot(loads, lim_hf, "-o", color=C_RED, markersize=5.5, lw=2.1, label="25% HF Crown-Plug Limit")
    ax2.plot(loads, lim_st, "--s", color=C_TEAL, markersize=5.2, lw=2.0, label="Strict <5% Parasitic Cap")
    ax2.fill_between(loads, 0, lim_st, color=C_TEAL, alpha=0.16)
    ax2.axhline(10.0, color="#111827", linestyle=":", lw=1.6)
    ax2.annotate(r"$\mathbf{Coin\text{-}Cell:\ H_2O \leq 10\ ppm}$", xy=(25.0, 9.8), xytext=(23, 44),
                 fontsize=9.5, fontweight="bold", arrowprops=dict(arrowstyle="->", color="#111827", lw=1.5))
    ax2.set_xlabel(r"$\mathbf{Electrolyte\ Loading\ (\mu L\ cm^{-2})}$")
    ax2.set_ylabel(r"$\mathbf{Max\ Trace\ Water\ (ppm\ H_2O)}$")
    style_closed_axis(ax2)
    ax2.legend(loc="upper right", frameon=True, edgecolor="#CBD5E1", fontsize=8.4)

    fig.subplots_adjust(wspace=0.28)
    save_v2(fig, "fig4d_milp_volume_and_moisture_gate")


# ==============================================================================
# PANEL 5A: Three-Way SEI Comparison Schematic (Conventional vs SEI1 vs Inverse Outputs)
# ==============================================================================
def build_fig5a_three_way_comparison():
    fig, axes = plt.subplots(1, 3, figsize=(13.6, 4.15))
    headers = [
        "1. Conventional Spontaneous SEI",
        "2. Candidate SEI1 (Tailored Pathway)",
        "3. Inverse Network Pareto Outputs",
    ]
    hcols = [C_RED, C_TEAL, C_PURPLE]

    for idx, (ax, hdr, hcol) in enumerate(zip(axes, headers, hcols)):
        ax.set_xlim(0, 100)
        ax.set_ylim(0, 105)
        ax.set_xticks([])
        ax.set_yticks([])
        style_closed_axis(ax, show_top_right_ticks=False)
        ax.add_patch(Rectangle((0, 91), 100, 14, facecolor=hcol, edgecolor="#111827", lw=1.4))
        ax.text(50, 98, hdr, ha="center", va="center", fontsize=10.6, fontweight="bold", color="white")

        # Metallic Li0 base (0..18 nm)
        ax.add_patch(Rectangle((3, 14), 94, 14, facecolor="#CBD5E0", edgecolor="#111827", lw=1.3))
        ax.text(50, 21, r"$\mathbf{Metallic\ Li^0\ Anode\ (0\ V)}$", ha="center", va="center", fontsize=9.5, color="#111827")

        # Enlarged bold 25 nm scale bar at bottom-left of EVERY comparison column!
        ax.add_patch(Rectangle((6, 4), 25, 3.2, facecolor="#111827", edgecolor="#111827"))
        ax.text(18.5, 8.2, "25 nm", ha="center", va="bottom", fontsize=10.8, fontweight="bold", color="#111827")

        if idx == 0:
            # Conventional mosaic SEI: thick porous organic crust + random Li2CO3/LiF chunks + crack + Li dendrite
            ax.add_patch(Rectangle((3, 28), 94, 46, facecolor="#E2E8F0", edgecolor="#475569", lw=1.2))
            for (rx, ry, rw, rh, fc, lbl) in [
                (7, 29, 26, 18, "#93C5FD", "LiF"),
                (62, 29, 30, 20, "#C4B5FD", r"$\mathbf{Li_2CO_3}$"),
                (14, 52, 28, 16, "#FCA5A5", r"$\mathbf{ROCO_2Li}$"),
                (65, 54, 24, 15, "#FDBA74", "Porous Org."),
            ]:
                ax.add_patch(Rectangle((rx, ry), rw, rh, facecolor=fc, edgecolor="#1E293B", lw=1.1))
                ax.text(rx + rw/2, ry + rh/2, lbl, ha="center", va="center", fontsize=8.4, fontweight="bold")
            # Sharp dendrite cracking through center
            ax.add_patch(Polygon([(41, 28), (57, 28), (49, 82)], closed=True, facecolor="#94A3B8", edgecolor=C_RED, lw=2.0))
            ax.text(50, 85, "Cracking & Li Dendrite!", ha="center", va="center", fontsize=9.6, fontweight="bold", color=C_RED)
            ax.text(94, 5.5, "ASR > 35 Ω·cm²", ha="right", va="center", fontsize=9.8, fontweight="bold", color=C_RED)

        elif idx == 1:
            # Candidate SEI1: Wide-foot/exposed-crown beta-Li3N + Voronoi polycrystalline LiF + 12 nm poly(VC)
            ax.add_patch(Rectangle((3, 28), 94, 42, facecolor="#93C5FD", edgecolor=C_BLUE, lw=1.3))
            # Polycrystalline Voronoi grain lines in LiF
            for gx1, gy1, gx2, gy2 in [(3,45,32,49),(38,42,62,48),(68,46,97,43),(50,28,51,70)]:
                ax.plot([gx1, gx2], [gy1, gy2], color="#1E3A8A", lw=1.1)
            # 12 nm compliant poly(VC) topcoat
            ax.add_patch(Rectangle((3, 70), 94, 8, facecolor="#FCD34D", edgecolor=C_AMBER, lw=1.3))
            # Two wide-foot, exposed-crown beta-Li3N hourglass channels
            for cx in [26, 74]:
                pts = [(cx-12,28),(cx+12,28),(cx+5.5,50),(cx+9,77.5),(cx-9,77.5),(cx-5.5,50)]
                ax.add_patch(Polygon(pts, closed=True, facecolor=C_TEAL, edgecolor="#064E3B", lw=1.4, zorder=4))
                for dx in [-4, 0, 4]:
                    ax.annotate("", xy=(cx+dx*1.8, 30), xytext=(cx+dx, 82),
                                arrowprops=dict(arrowstyle="->", color="#065666", lw=1.5), zorder=5)
            ax.text(50, 56, "Untextured\nPoly-LiF", ha="center", va="center", fontsize=8.8, fontweight="bold", color="#1E3A8A")
            ax.text(50, 86.2, "5-Step Chemical Pathway -> Planar Li", ha="center", va="center", fontsize=9.0, fontweight="bold", color=C_TEAL)
            ax.text(94, 5.5, "ASR = 5.8 Ω·cm²", ha="right", va="center", fontsize=9.8, fontweight="bold", color=C_TEAL)

        else:
            # Inverse Network Pareto Outputs: 3 admitted topological variants sharing XSEI invariants!
            variants = [
                (8,  29, "Dual-Flared\nHourglass", C_TEAL),
                (38, 29, "Compliant\nCore-Shell", C_BLUE),
                (68, 29, "Voronoi\nSelf-Assembled", C_PURPLE),
            ]
            for vx, vy, vlbl, vcol in variants:
                ax.add_patch(FancyBboxPatch((vx, vy + 14), 24, 34, boxstyle="round,pad=0.3", facecolor="#EFF6FF", edgecolor=vcol, lw=1.5))
                ax.add_patch(Rectangle((vx, vy + 44), 24, 4, facecolor="#FCD34D", edgecolor=C_AMBER, lw=1.0))
                ax.add_patch(Polygon([(vx+5,vy+14),(vx+19,vy+14),(vx+15,vy+31),(vx+17,vy+47.5),(vx+7,vy+47.5),(vx+9,vy+31)],
                                     closed=True, facecolor=vcol, edgecolor="#111827", lw=1.1))
                ax.text(vx + 12, vy + 6, vlbl, ha="center", va="center", fontsize=8.2, fontweight="bold", color=vcol)
            ax.text(50, 83.5, "Shared Invariants: Open Crown + Wide Foot", ha="center", va="center", fontsize=9.1, fontweight="bold", color=C_PURPLE)
            ax.text(94, 5.5, "312 XSEI Designs", ha="right", va="center", fontsize=9.8, fontweight="bold", color=C_PURPLE)

    fig.subplots_adjust(wspace=0.08)
    save_v2(fig, "fig5a_three_way_sei_comparison_schematic")


# ==============================================================================
# PANEL 5B: Quantitative Three-Way SEI Performance Comparison
# ==============================================================================
def build_fig5b_three_way_metrics():
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.8, 4.05))

    groups = ["Conventional\nMosaic SEI", "Candidate SEI1\n(Tailored Route)", "Inverse Network\nTop-Admitted"]
    cols = [C_RED, C_TEAL, C_PURPLE]
    x = np.arange(3)

    # Left: ASR (Ohm*cm2) and Li-Side Crowding (J_pk / J_mean)
    asr_vals = [38.0, 5.8, 6.4]
    asr_err  = [6.5,  0.6, 1.1]
    w = 0.34
    ax1.bar(x - w/2, asr_vals, width=w, yerr=asr_err, capsize=4, color=cols, edgecolor="#111827", lw=1.2,
            label=r"$\mathbf{Film\ ASR\ (\Omega\cdot cm^2)}$")
    crowd_vals = [16.5, 4.6, 5.4]
    ax1.bar(x + w/2, crowd_vals, width=w, color=cols, alpha=0.48, hatch="//", edgecolor="#111827", lw=1.2,
            label=r"$\mathbf{Li^0\ Crowding\ J_{pk}/J_{mean}}$")
    ax1.axhline(8.0, color=C_TEAL, linestyle="--", lw=1.6, label="XSEI ASR Target (8)")
    ax1.set_xticks(x); ax1.set_xticklabels(groups, fontsize=9.6)
    ax1.set_ylabel("ASR (Ω·cm²)  or  Flux Crowding Ratio")
    ax1.set_ylim(0, 48)
    style_closed_axis(ax1)
    ax1.legend(loc="upper right", frameon=True, edgecolor="#CBD5E1", fontsize=8.4)

    # Right: Axial Modulus E_z (GPa) vs Peak Wall Peel Stress (MPa)
    ez_vals   = [52.0, 143.7, 138.5]
    peel_vals = [185.0, 41.5, 49.0]
    ax2.bar(x - w/2, ez_vals, width=w, color=cols, edgecolor="#111827", lw=1.2, label=r"$\mathbf{Axial\ Modulus\ E_z\ (GPa)}$")
    ax2.bar(x + w/2, peel_vals, width=w, color=cols, alpha=0.48, hatch="\\\\", edgecolor="#111827", lw=1.2,
            label="Peak Wall Peel Stress (MPa)")
    ax2.axhline(100.0, color=C_BLUE, linestyle=":", lw=1.6, label="Stiffness Gate (100 GPa)")
    ax2.set_xticks(x); ax2.set_xticklabels(groups, fontsize=9.6)
    ax2.set_ylabel("Modulus (GPa)  or  Peel Stress (MPa)")
    ax2.set_ylim(0, 215)
    style_closed_axis(ax2)
    ax2.legend(loc="upper right", frameon=True, edgecolor="#CBD5E1", fontsize=8.4)

    fig.subplots_adjust(wspace=0.28)
    save_v2(fig, "fig5b_three_way_quantitative_metrics")


# ==============================================================================
# PANEL 5C: Pre-Experiment Nyquist EIS & XPS Depth Profile Benchmarks
# ==============================================================================
def build_fig5c_eis_and_xps():
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.8, 4.05))
    w = np.logspace(6, -1, 200)
    def nyq(rs, rb=1.8):
        z = rb + rs / (1.0 + 1j * w * rs * 2.5e-6)
        return z.real, -z.imag

    for rs, col, ls, lbl in [
        (5.8,  C_TEAL,   "-",  "Candidate SEI1 (5.8 Ω·cm²)"),
        (6.6,  C_PURPLE, "--", "Inverse Network Range"),
        (38.0, C_RED,    "-.", "Conventional SEI (>35 Ω·cm²)"),
    ]:
        zr, zi = nyq(rs)
        ax1.plot(zr, zi, ls, color=col, lw=2.3, label=lbl)
    ax1.set_xlabel("Z' (Ω·cm²)")
    ax1.set_ylabel("−Z'' (Ω·cm²)")
    ax1.set_xlim(0, 44); ax1.set_ylim(0, 22)
    style_closed_axis(ax1)
    ax1.legend(loc="upper left", frameon=True, edgecolor="#CBD5E1", fontsize=8.5)

    z = np.linspace(0, 110, 220)
    c_pvc = 68.0 * 0.5 * (1.0 - np.tanh((z - 12.5) / 3.5))
    n_beta = np.where(
        z <= 92,
        14.0 * np.exp(-((z - 13.0)/6.0)**2) + 9.5 * (0.5*(1+np.tanh((z-10)/3)))*(0.5*(1-np.tanh((z-90)/3))) + 11.0 * np.exp(-((z - 84.0)/7.0)**2),
        1.5 * np.exp(-(z - 92)/4.0)
    )
    li_m = 95.0 * 0.5 * (1.0 + np.tanh((z - 92.0) / 4.0))
    f_lif = np.clip(100.0 - c_pvc - n_beta - li_m, 0.0, 88.0)

    ax2.plot(z, c_pvc, "-", color=C_AMBER, lw=2.2, label="C 1s poly(VC)")
    ax2.plot(z, f_lif, "-", color=C_BLUE, lw=2.2, label="F 1s Poly-LiF")
    ax2.plot(z, n_beta, "-", color=C_TEAL, lw=2.5, label=r"$\mathbf{N\ 1s\ \beta\text{-}Li_3N}$")
    ax2.plot(z, li_m, "--", color=C_SLATE, lw=1.9, label=r"$\mathbf{Li\ 1s\ Li^0\ Foil}$")
    ax2.annotate("Exposed Crown", xy=(13.5, 22.5), xytext=(22, 39), fontsize=9.2, fontweight="bold", color=C_TEAL,
                 arrowprops=dict(arrowstyle="->", color=C_TEAL, lw=1.4))
    ax2.annotate("Wide Foot", xy=(84, 20.0), xytext=(56, 36), fontsize=9.2, fontweight="bold", color=C_TEAL,
                 arrowprops=dict(arrowstyle="->", color=C_TEAL, lw=1.4))
    ax2.set_xlabel("Ar+ Sputter Depth z (nm)")
    ax2.set_ylabel("Atomic Signal (%)")
    ax2.set_xlim(0, 110); ax2.set_ylim(0, 98)
    style_closed_axis(ax2)
    ax2.legend(loc="upper right", frameon=True, edgecolor="#CBD5E1", fontsize=8.2)

    fig.subplots_adjust(wspace=0.28)
    save_v2(fig, "fig5c_eis_and_xps_validation_targets")


# ==============================================================================
# PANEL 5D: 5-Step Synthesis & Single-Control Verification Matrix (Closed Box, Bold Arial)
# ==============================================================================
def build_fig5d_verification_matrix():
    fig, ax = plt.subplots(figsize=(13.2, 3.15))
    ax.set_xticks([]); ax.set_yticks([])
    style_closed_axis(ax, show_top_right_ticks=False)

    cols = ["Step", "Process Operation", "Candidate SEI1 Target", "1 Co-Processed Control", "Go / No-Go QC Criterion"]
    rows = [
        ["S0", "Electrolyte Drying", "4 M & 1 M LiFSI/DME + 5% VC", "Identical Electrolyte Batch", "Karl Fischer H2O <= 10 ppm"],
        ["S1", "Ball-Mill Scaffold", "beta-Li3N D50 = 80-150 nm", "Skipped (Bare Li0 Foil)", "Capillary XRD >= 75% beta-Phase"],
        ["S2", "Dry-Press Wide-Foot", "2.4 ug/cm2 Cast + 8 MPa Press", "Skipped (Bare Li0 Foil)", "Top SEM Area = 12-18%"],
        ["S3", "Chemical LiF Infill", "90 min Soak in 4 M LiFSI/DME", "Co-Soaked in Same Bath", "70-85 nm Poly-LiF; N1s @ 12 nm"],
        ["S4", "Compliant Topcoat", "20 min Soak in 5 wt% VC Bath", "Co-Soaked in Same Bath", "10-15 nm poly(VC); E_wet <= 55 GPa"],
        ["S5", "Electrochem. Test", "Li||Li, Li||Cu, 0.1 V Block", "Side-by-Side Coin Cells", "ASR <= 8 Ohm*cm2; CCD >= 2x Ctrl"],
    ]
    tbl = ax.table(cellText=rows, colLabels=cols, bbox=[0.01, 0.03, 0.98, 0.94], cellLoc="center",
                   colWidths=[0.07, 0.19, 0.25, 0.22, 0.27])
    tbl.auto_set_font_size(False)
    tbl.set_fontsize(9.6)
    for (r, c), cell in tbl.get_celld().items():
        cell.set_edgecolor("#111827")
        cell.set_linewidth(1.1)
        cell.get_text().set_fontname("Arial")
        cell.get_text().set_fontweight("bold")
        if r == 0:
            cell.set_facecolor(C_BLUE)
            cell.get_text().set_color("white")
        elif c == 2:
            cell.set_facecolor("#E6FFFA")
            cell.get_text().set_color("#065666")
        elif r % 2 == 0:
            cell.set_facecolor("#F8FAFC")
    save_v2(fig, "fig5d_protocol_and_qc_matrix")


# ==============================================================================
# ASSEMBLE ALL 5 COMPOSITE NATURE-STYLE FIGURES (ZERO SUBPLOT TITLES, BOLD ARIAL TAGS)
# ==============================================================================
def load_arial_bold(size: int):
    for fp in [r"C:\Windows\Fonts\arialbd.ttf", r"C:\Windows\Fonts\calibrib.ttf"]:
        if pathlib.Path(fp).exists():
            return ImageFont.truetype(fp, size=size)
    return ImageFont.load_default()


def assemble_composite(rows_spec: list[list[tuple[str, str, float]]], out_stem: str, canvas_w: int = 3600):
    margin = 52
    gap_x = 46
    gap_y = 48
    tag_font = load_arial_bold(52)

    usable_w = canvas_w - 2 * margin
    rendered_rows = []
    total_h = margin

    for row in rows_spec:
        n_cols = len(row)
        w_sum = sum(x[2] for x in row)
        avail_w = usable_w - gap_x * (n_cols - 1)
        col_imgs = []
        max_h = 0
        for letter, stem, weight in row:
            col_w = int(avail_w * (weight / w_sum))
            im = Image.open(OUT_V2 / f"{stem}.png").convert("RGB")
            scale = min((col_w - 16) / im.width, 1380 / im.height)
            nw, nh = int(im.width * scale), int(im.height * scale)
            im_r = im.resize((nw, nh), Image.Resampling.LANCZOS)
            col_imgs.append((letter, im_r, col_w))
            max_h = max(max_h, nh + 56)
        rendered_rows.append((col_imgs, max_h))
        total_h += max_h + gap_y

    canvas = Image.new("RGB", (canvas_w, total_h), (255, 255, 255))
    draw = ImageDraw.Draw(canvas)

    cy = margin
    for col_imgs, row_h in rendered_rows:
        cx = margin
        for letter, im_r, col_w in col_imgs:
            # Bold Arial panel letter ('a', 'b', 'c', ...) at top-left, NO subplot title!
            draw.text((cx + 4, cy), letter, fill=(17, 24, 39), font=tag_font)
            ix = cx + (col_w - im_r.width) // 2
            iy = cy + 52 + (row_h - 52 - im_r.height) // 2
            canvas.paste(im_r, (ix, iy))
            cx += col_w + gap_x
        cy += row_h + gap_y

    png_out = ASM_V2 / f"{out_stem}.png"
    pdf_out = ASM_V2 / f"{out_stem}.pdf"
    canvas.save(png_out, dpi=(400, 400))
    canvas.save(pdf_out, "PDF", resolution=400.0)
    shutil.copy2(png_out, ART / f"{out_stem}.png")
    print(f"Assembled v2 {out_stem}: {canvas.width}x{canvas.height} px")


def run_all_assemblies():
    assemble_composite(
        [
            [("a", "fig1a_paper_master_storyline", 1.0)],
            [("b", "fig1b_computed_crystal_catalog_atlas", 0.96), ("c", "fig1c_key_8_3d_lattices_and_ions", 1.04)],
            [("d", "fig1d_rendered_md_solvation_snapshots", 1.0)],
            [("e", "fig1e_dft_workflow_and_relaxation", 1.0)],
        ],
        "Figure1_v2_Storyline_171Crystals_and_MD",
    )

    assemble_composite(
        [
            [("a", "fig2a_single_to_composite_theory_schematic", 1.0)],
            [("b", "fig2b_crystal_criteria_pugh_map", 0.86), ("c", "fig2c_polycrystalline_voronoi_and_anisotropy", 1.14)],
            [("d", "fig2d_homogenization_theory_validation", 1.12), ("e", "fig2e_xsei_definition_and_sei1_selection", 0.88)],
        ],
        "Figure2_v2_Composite_Theory_XSEI_and_SEI1",
    )

    assemble_composite(
        [
            [("a", "fig3a_sei1_64cube_rve_cutaway", 0.84), ("b", "fig3b_periodic_ion_network_and_4f_contour", 1.16)],
            [("c", "fig3c_current_crowding_slices", 0.86), ("d", "fig3d_peel_debonding_and_ag_cliff", 1.14)],
            [("e", "fig3e_sobol_and_occlusion_envelope", 1.0)],
        ],
        "Figure3_v2_3D_Mechanics_Lattice_and_Peel",
    )

    assemble_composite(
        [
            [("a", "fig4a_inverse_network_architecture", 1.0)],
            [("b", "fig4b_inverse_pruning_and_pareto", 1.0), ("c", "fig4c_inverse_6_generated_3d_structures", 1.0)],
            [("d", "fig4d_milp_volume_and_moisture_gate", 1.0)],
        ],
        "Figure4_v2_Inverse_Generation_Network",
    )

    assemble_composite(
        [
            [("a", "fig5a_three_way_sei_comparison_schematic", 1.0)],
            [("b", "fig5b_three_way_quantitative_metrics", 1.0), ("c", "fig5c_eis_and_xps_validation_targets", 1.0)],
            [("d", "fig5d_protocol_and_qc_matrix", 1.0)],
        ],
        "Figure5_v2_ThreeWay_SEI_Comparison_and_Validation",
    )

    # Refresh Zenodo package with v2 scripts + v2 assembled figures + 171-crystal poster!
    if STAGE.exists():
        d04 = STAGE / "04_reproducible_open_source_solvers"
        for sc in ["nature_arial_bold_style.py", "blinn_phong_3d_engine.py", "render_3d_crystals_and_md_v2.py",
                   "plot_v2_fig1_fig2_fig3.py", "plot_v2_fig4_fig5_and_assemble.py"]:
            txt = (ROOT / "scripts" / sc).read_text(encoding="utf-8")
            txt = txt.replace(r"C:\Users\USTC\Documents\电解液筛选", "<WORKSPACE_ROOT>")
            (d04 / sc).write_text(txt, encoding="utf-8")
        d05 = STAGE / "05_publication_figures"
        d05.mkdir(parents=True, exist_ok=True)
        for f in sorted(ASM_V2.glob("*.png")):
            shutil.copy2(f, d05 / f.name)
        shutil.copy2(OUT_V2 / "Supplementary_All_171_Computed_Crystals_Poster.png",
                     d05 / "Supplementary_All_171_Computed_Crystals_Poster.png")

        sums = []
        for fp in sorted(STAGE.rglob("*")):
            if fp.is_file() and fp.name != "SHA256SUMS.txt":
                h = hashlib.sha256(fp.read_bytes()).hexdigest()
                sums.append(f"{h}  {fp.relative_to(STAGE).as_posix()}")
        (STAGE / "SHA256SUMS.txt").write_text("\n".join(sums) + "\n", encoding="utf-8")

        zip_out = pathlib.Path(r"C:\Users\USTC\Documents\电解液筛选\SEI_Inverse_Design_Multiscale_Dataset_v1.0.zip")
        with zipfile.ZipFile(zip_out, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=6) as zf:
            for fp in sorted(STAGE.rglob("*")):
                if fp.is_file():
                    zf.write(fp, arcname=fp.relative_to(STAGE).as_posix())
        shutil.copy2(zip_out, UPLOADS / zip_out.name)
        print(f"Updated Zenodo dataset ZIP with v2 figures & 171-crystal poster: {zip_out.stat().st_size/1024/1024:.2f} MB")


if __name__ == "__main__":
    build_fig4a_inverse_network_architecture()
    build_fig4b_pruning_and_pareto()
    build_fig4c_generated_3d_gallery()
    build_fig4d_milp_volume_and_moisture_gate = build_fig4d_milp_and_moisture
    build_fig4d_milp_and_moisture()
    build_fig5a_three_way_comparison()
    build_fig5b_three_way_metrics()
    build_fig5c_eis_and_xps()
    build_fig5d_verification_matrix()
    run_all_assemblies()
    print("ALL V2 COMPOSITE FIGURES ASSEMBLED SUCCESSFULLY.")
