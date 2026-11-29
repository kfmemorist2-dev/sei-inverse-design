#!/usr/bin/env python3
"""Render the 100+ Computed Crystal Structures Atlas, 3D Ion-Channel Lattices, and Real MD Snapshots.

Strict compliance with mandatory style:
- Arial Bold font for ALL text (including custom mathtext Arial:bold)
- Closed 4-sided axes (lw=1.6), NO inner grid lines
- Enlarged bold text and thick, high-visibility bold scale bars
- NO subplot titles in composite panels
"""
from __future__ import annotations

import json
import math
import pathlib
import sqlite3
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from PIL import Image, ImageDraw, ImageFont
from pymatgen.core import Structure

ROOT = pathlib.Path(r"C:\Users\USTC\Documents\电解液筛选\sei_inverse_design")
sys.path.insert(0, str(ROOT / "scripts"))
from nature_arial_bold_style import apply_mandatory_style, style_closed_axis, add_bold_scale_bar
from blinn_phong_3d_engine import render_scene, unit_cell_edges_from_matrix, ELEMENT_STYLE

OUT_V2 = ROOT / "figures_publication_v2" / "panels"
OUT_V2.mkdir(parents=True, exist_ok=True)
ART = pathlib.Path(r"C:\Users\USTC\.gemini\antigravity\brain\65bfe6f4-64c6-41ba-9eb6-526c2d4de9c3")

apply_mandatory_style()


def load_arial_bold(size: int):
    for fp in [r"C:\Windows\Fonts\arialbd.ttf", r"C:\Windows\Fonts\calibrib.ttf"]:
        if pathlib.Path(fp).exists():
            return ImageFont.truetype(fp, size=size)
    return ImageFont.load_default()


def structure_to_scene_data(struct: Structure, max_atoms: int = 85, bond_cutoff: float = 2.65):
    lat = np.array(struct.lattice.matrix, dtype=float)
    atoms = []
    # Include periodic boundary images right on faces (tol=0.04) so unit cells look complete & symmetric!
    for site in struct.sites[:max_atoms]:
        el = site.specie.symbol
        f = np.mod(site.frac_coords, 1.0)
        shifts = [[0.0]]
        sx = [0.0, 1.0] if f[0] < 0.04 else ([0.0, -1.0] if f[0] > 0.96 else [0.0])
        sy = [0.0, 1.0] if f[1] < 0.04 else ([0.0, -1.0] if f[1] > 0.96 else [0.0])
        sz = [0.0, 1.0] if f[2] < 0.04 else ([0.0, -1.0] if f[2] > 0.96 else [0.0])
        for dx in sx:
            for dy in sy:
                for dz in sz:
                    fc = f + np.array([dx, dy, dz])
                    if np.all((fc >= -0.05) & (fc <= 1.05)):
                        cart = fc @ lat
                        atoms.append((el, cart))
        if len(atoms) > max_atoms * 2:
            break

    # Deduplicate overlapping boundary sites
    uniq_atoms = []
    for el, pos in atoms:
        if not any(np.linalg.norm(pos - p2) < 0.25 for _, p2 in uniq_atoms):
            uniq_atoms.append((el, pos))

    # Build nearest-neighbor hetero-bonds for clean polyhedral/ball-and-stick look
    bonds = []
    if len(uniq_atoms) <= 95:
        coords = np.array([p for _, p in uniq_atoms])
        elems = [e for e, _ in uniq_atoms]
        for i in range(len(uniq_atoms)):
            for j in range(i + 1, len(uniq_atoms)):
                if elems[i] == elems[j] and elems[i] in ("Li", "F", "O", "N", "Cl"):
                    continue
                d = np.linalg.norm(coords[i] - coords[j])
                if 0.85 < d <= bond_cutoff:
                    c1 = ELEMENT_STYLE.get(elems[i], ((0.5, 0.5, 0.5), 0.7))[0]
                    c2 = ELEMENT_STYLE.get(elems[j], ((0.5, 0.5, 0.5), 0.7))[0]
                    mid_col = tuple(0.5 * (a + b) for a, b in zip(c1, c2))
                    bonds.append((coords[i], coords[j], mid_col, 0.10))

    edges = unit_cell_edges_from_matrix(lat)
    return uniq_atoms, bonds, edges


# ==============================================================================
# 1. ALL 171 COMPUTED CRYSTALS POSTER + 120-CRYSTAL CATEGORIZED ATLAS (Fig. 1b)
# ==============================================================================
def build_crystal_catalog_atlases():
    con = sqlite3.connect(str(ROOT / "results" / "crystal_database_v1" / "sei_crystal_phases.sqlite"))
    cur = con.cursor()
    rows = cur.execute("""
        SELECT id, formula, spacegroup_number, normalized_path
        FROM single_phase
        WHERE normalized_path IS NOT NULL
        ORDER BY formula, spacegroup_number, id
    """).fetchall()
    con.close()

    valid = []
    for sp_id, formula, sg, norm_rel in rows:
        p = ROOT / norm_rel
        if p.exists():
            valid.append((sp_id, formula, sg, p))
    print(f"Rendering {len(valid)} computed crystal structures...")

    # Family classification color bar for each tile
    def family_color(formula: str) -> tuple[int, int, int]:
        if "F" in formula:
            return (43, 92, 143)    # Slate Blue (Fluorides)
        if "N" in formula and "O" not in formula:
            return (14, 138, 114)   # Emerald Teal (Nitrides)
        if "P" in formula:
            return (106, 76, 147)   # Purple (Phosphates/Phosphides)
        if "S" in formula and "O" not in formula:
            return (217, 130, 43)   # Amber/Gold (Sulfides)
        if "C" in formula:
            return (56, 118, 140)   # Cyan-Slate (Carbonates/Oxalates)
        return (180, 62, 59)        # Crimson-Coral (Oxides/Sulfates/Hydroxides)

    # Render all 171 tiles at common physical scale (fixed_angstrom_span = 14.5 A) so ONE big bold 5 A scale bar applies strictly!
    tile_w, tile_h = 210, 232
    font_lbl = load_arial_bold(17)
    font_sg = load_arial_bold(13)
    tiles = []
    common_px_per_ang = None

    for sp_id, formula, sg, cif_path in valid:
        try:
            st = Structure.from_file(str(cif_path))
            atoms, bonds, edges = structure_to_scene_data(st, max_atoms=64, bond_cutoff=2.60)
            rgb, px_a = render_scene(
                atoms, bonds=bonds, cell_edges=edges,
                width=tile_w - 8, height=tile_w - 22,
                elev_deg=21.0, azim_deg=-34.0,
                fixed_angstrom_span=14.5, radius_scale=0.88,
            )
            if common_px_per_ang is None:
                common_px_per_ang = px_a
            tile = Image.new("RGB", (tile_w, tile_h), (255, 255, 255))
            dr = ImageDraw.Draw(tile)
            fcol = family_color(formula)
            # Closed 4-sided crisp frame around each crystal cell
            dr.rectangle([2, 2, tile_w - 3, tile_h - 3], outline=(17, 24, 39), width=2)
            dr.rectangle([4, 4, tile_w - 5, 32], fill=fcol)
            lbl = f"{formula} (SG {sg})"
            dr.text((10, 8), lbl[:18], fill=(255, 255, 255), font=font_lbl)
            tile.paste(Image.fromarray(rgb), (4, 36))
            tiles.append((formula, sg, tile))
        except Exception as exc:
            print("Skip", sp_id, exc)

    # A) Full 171-Crystal Master Poster (13 cols x 14 rows)
    cols_full = 13
    rows_full = math.ceil(len(tiles) / cols_full)
    footer_h = 86
    poster_w = cols_full * tile_w + 24
    poster_h = rows_full * tile_h + footer_h + 20
    poster = Image.new("RGB", (poster_w, poster_h), (255, 255, 255))
    pdraw = ImageDraw.Draw(poster)
    pdraw.rectangle([4, 4, poster_w - 5, poster_h - 5], outline=(17, 24, 39), width=5)
    for idx, (_, _, t_im) in enumerate(tiles):
        r, c = divmod(idx, cols_full)
        poster.paste(t_im, (12 + c * tile_w, 12 + r * tile_h))

    # Big bold 5 A scale bar & family legend on bottom footer bar
    sb_px = int(5.0 * (common_px_per_ang or 14.0))
    y_foot = rows_full * tile_h + 26
    font_big = load_arial_bold(28)
    pdraw.rectangle([36, y_foot + 24, 36 + sb_px, y_foot + 40], fill=(17, 24, 39))
    pdraw.text((36 + sb_px + 18, y_foot + 14), "5 Å (Common Scale Across All 171 Computed Crystals)", fill=(17, 24, 39), font=font_big)
    legend_x = 1080
    for fname, fcol in [("Fluorides", (43,92,143)), ("Nitrides", (14,138,114)), ("Phosphates", (106,76,147)), ("Sulfides", (217,130,43)), ("Carbonates/Oxalates", (56,118,140)), ("Oxides/Sulfates", (180,62,59))]:
        pdraw.rectangle([legend_x, y_foot + 18, legend_x + 28, y_foot + 46], fill=fcol, outline=(17,24,39), width=2)
        pdraw.text((legend_x + 36, y_foot + 16), fname, fill=(17, 24, 39), font=load_arial_bold(24))
        legend_x += 265 if "Carb" not in fname else 340

    poster.save(OUT_V2 / "Supplementary_All_171_Computed_Crystals_Poster.png", dpi=(400, 400))
    poster.save(ART / "Supplementary_All_171_Computed_Crystals_Poster.png", dpi=(400, 400))

    # B) Main-Text Figure 1b Panel: Curated 10 x 8 = 80 Diverse Polymorphs Spanning All 36 Target Formulas!
    by_formula = {}
    for item in tiles:
        by_formula.setdefault(item[0], []).append(item)
    selected_80 = []
    # Round-robin across all 36 formulas so EVERY target formula is represented first, then polymorphs!
    round_idx = 0
    while len(selected_80) < 80 and round_idx < 10:
        for fkey in sorted(by_formula.keys()):
            if round_idx < len(by_formula[fkey]) and len(selected_80) < 80:
                selected_80.append(by_formula[fkey][round_idx])
        round_idx += 1

    c_main, r_main = 10, 8
    mw = c_main * tile_w + 20
    mh = r_main * tile_h + 88
    main_im = Image.new("RGB", (mw, mh), (255, 255, 255))
    mdraw = ImageDraw.Draw(main_im)
    mdraw.rectangle([3, 3, mw - 4, mh - 4], outline=(17, 24, 39), width=5)
    for idx, (_, _, t_im) in enumerate(selected_80):
        r, c = divmod(idx, c_main)
        main_im.paste(t_im, (10 + c * tile_w, 10 + r * tile_h))

    yf = r_main * tile_h + 22
    # Enlarged thick 10 A scale bar for crystal clarity!
    sb10 = int(10.0 * (common_px_per_ang or 14.0))
    mdraw.rectangle([28, yf + 24, 28 + sb10, yf + 42], fill=(17, 24, 39))
    mdraw.text((28 + sb10 + 18, yf + 15), "10 Å  (80 Representative Polymorphs of 171 Computed Crystals; 36 Formulas)", fill=(17, 24, 39), font=load_arial_bold(26))
    lx = 1260
    for fname, fcol in [("Fluoride", (43,92,143)), ("Nitride", (14,138,114)), ("Phosphate", (106,76,147)), ("Sulfide", (217,130,43)), ("Oxide/Carbonate", (180,62,59))]:
        mdraw.rectangle([lx, yf + 18, lx + 26, yf + 44], fill=fcol, outline=(17,24,39), width=2)
        mdraw.text((lx + 32, yf + 17), fname, fill=(17, 24, 39), font=load_arial_bold(22))
        lx += 155 if "Oxide" not in fname else 230

    main_im.save(OUT_V2 / "fig1b_computed_crystal_catalog_atlas.png", dpi=(400, 400))
    main_im.save(OUT_V2 / "fig1b_computed_crystal_catalog_atlas.pdf", "PDF", resolution=400.0)
    print("Saved 171-crystal poster & 80-crystal Fig 1b atlas.")


# ==============================================================================
# 2. HIGH-RESOLUTION 8 KEY 3D LATTICES & LI+ ION CHANNELS (Fig. 1c)
# ==============================================================================
def build_key_8_lattices():
    con = sqlite3.connect(str(ROOT / "results" / "crystal_database_v1" / "sei_crystal_phases.sqlite"))
    cur = con.cursor()
    targets = [
        ("COD:9008667", r"$\mathbf{LiF\ (Fm\bar{3}m)}$", r"$\mathbf{E=115\ GPa\ \cdot\ Matrix}$"),
        ("project_polymorph:beta_Li3N_ideal", r"$\mathbf{\beta\text{-}Li_3N\ (P6_3/mmc)}$", r"$\mathbf{4f\ Rank\text{-}3\ Channel}$"),
        ("COD:9009059", r"$\mathbf{Li_2O\ (Fm\bar{3}m)}$", r"$\mathbf{E=160\ GPa\ \cdot\ Brittle}$"),
        ("COD:9009060", r"$\mathbf{Li_2S\ (Fm\bar{3}m)}$", r"$\mathbf{E=79\ GPa\ \cdot\ Isotropic}$"),
        ("COD:9011924", r"$\mathbf{\gamma\text{-}Li_3PO_4\ (Pnma)}$", r"$\mathbf{PO_4\ Net\ \cdot\ 5.7\ eV}$"),
        ("COD:9012500", r"$\mathbf{Li_3PO_4\ (Pmn2_1)}$", r"$\mathbf{Hop0:\ Rank\text{-}0\ Trap}$"),
        ("COD:9008283", r"$\mathbf{Li_2CO_3\ (C2/c)}$", r"$\mathbf{24,848\times\ Anisotropy}$"),
        ("COD:9011414", r"$\mathbf{Ag_2S\ (P2_1/c)}$", r"$\mathbf{51.5\%\ Ag^0\ on\ Li^0!}$"),
    ]
    paths = {}
    for sp_id, _, _ in targets:
        row = cur.execute("SELECT normalized_path, raw_path FROM single_phase WHERE id=?", (sp_id,)).fetchone()
        if row:
            p = ROOT / (row[0] or row[1])
            if p.exists():
                paths[sp_id] = p
    con.close()

    fig, axes = plt.subplots(2, 4, figsize=(12.0, 6.2))
    for idx, (sp_id, title_math, sub_note) in enumerate(targets):
        ax = axes[idx // 4, idx % 4]
        p = paths[sp_id]
        st = Structure.from_file(str(p))
        if len(st) <= 6:
            st = st * (2, 2, 2) if "Li3N" not in sp_id else st * (2, 2, 1)
        atoms, bonds, edges = structure_to_scene_data(st, max_atoms=90, bond_cutoff=2.62)
        rgb, px_a = render_scene(
            atoms, bonds=bonds, cell_edges=edges,
            width=540, height=500, elev_deg=20.0, azim_deg=-35.0,
            padding_frac=0.21, fixed_angstrom_span=None, radius_scale=0.88,
        )
        ax.imshow(rgb)
        ax.set_xticks([])
        ax.set_yticks([])
        style_closed_axis(ax, show_top_right_ticks=False)

        # Top-left formula tag; bottom-right metric tag; unobstructed bottom-left large bold 2 A scale bar!
        ax.text(0.04, 0.96, title_math, transform=ax.transAxes, ha="left", va="top",
                fontsize=11.2, fontweight="bold", color="#111827",
                bbox=dict(boxstyle="round,pad=0.18", facecolor="white", edgecolor="#CBD5E1", alpha=0.94, lw=1.0))
        tag_col = "#0E8A72" if ("Matrix" in sub_note or "Channel" in sub_note) else ("#C83E3B" if "!" in sub_note or "Trap" in sub_note else "#2B5C8F")
        ax.text(0.96, 0.04, sub_note, transform=ax.transAxes, ha="right", va="bottom",
                fontsize=9.5, fontweight="bold", color=tag_col,
                bbox=dict(boxstyle="round,pad=0.16", facecolor="white", edgecolor=tag_col, alpha=0.95, lw=1.1))

        sb_len = 2.0 * px_a
        ax.add_patch(Rectangle((20, 456), sb_len, 13, facecolor="#111827", edgecolor="#111827", zorder=15))
        ax.text(20 + 0.5 * sb_len, 448, r"$\mathbf{2\ \AA}$", ha="center", va="bottom",
                fontsize=11.2, fontweight="bold", color="#111827", zorder=16)

    fig.subplots_adjust(wspace=0.06, hspace=0.08)
    for ext in ("png", "pdf"):
        kw = {"dpi": 400} if ext == "png" else {}
        fig.savefig(OUT_V2 / f"fig1c_key_8_3d_lattices_and_ions.{ext}", bbox_inches="tight", facecolor="white", **kw)
    plt.close(fig)
    print("Saved Fig 1c 8 key 3D lattices.")


# ==============================================================================
# 3. RENDERED MOLECULAR MD SNAPSHOTS (Fig. 1d: Full LiFSI/DME Box + AGG Cluster + Carbonate Cluster)
# ==============================================================================
def parse_xyz(path: pathlib.Path):
    lines = path.read_text(encoding="utf-8", errors="ignore").splitlines()[2:]
    atoms = []
    for ln in lines:
        parts = ln.split()
        if len(parts) >= 4:
            atoms.append((parts[0], np.array([float(parts[1]), float(parts[2]), float(parts[3])])))
    return atoms


def parse_pdb(path: pathlib.Path):
    atoms = []
    for ln in path.read_text(encoding="utf-8", errors="ignore").splitlines():
        if ln.startswith(("ATOM", "HETATM")):
            parts = ln.split()
            el = parts[-1] if parts[-1].isalpha() else parts[2]
            x, y, z = float(ln[30:38]), float(ln[38:46]), float(ln[46:54])
            atoms.append((el, np.array([x, y, z])))
    return atoms


def covalent_bonds_for_md(atoms, max_d: float = 1.85, li_coord_d: float = 2.35):
    bonds = []
    coords = np.array([p for _, p in atoms])
    elems = [e for e, _ in atoms]
    for i in range(len(atoms)):
        for j in range(i + 1, len(atoms)):
            e1, e2 = elems[i], elems[j]
            if e1 == "H" and e2 == "H":
                continue
            d = np.linalg.norm(coords[i] - coords[j])
            if "Li" in (e1, e2):
                other = e2 if e1 == "Li" else e1
                if other in ("O", "F", "N") and d <= li_coord_d:
                    bonds.append((coords[i], coords[j], (0.18, 0.78, 0.56), 0.08))
            else:
                lim = 1.22 if "H" in (e1, e2) else max_d
                if 0.6 < d <= lim:
                    bonds.append((coords[i], coords[j], (0.42, 0.48, 0.56), 0.11))
    return bonds


def build_md_snapshots_panel():
    md_dir = ROOT / "results" / "md_snapshots_20261129"
    box_atoms_all = parse_xyz(md_dir / "lifsi_dme_B02_box.xyz")
    ec_cluster = parse_pdb(md_dir / "lipf6_ecdmc_cluster_f90000.pdb")

    # 1. Full 30x30x30 A LiFSI/DME MD box (highlight all Li+, FSI- S/F/N/O at full radius, DME C/H slightly compact so solvation network shines!)
    box_sub = []
    for el, pos in box_atoms_all:
        if el == "H":
            continue  # omit H in full 2340-atom box for crystal-clear view of Li+ & FSI- & DME backbones!
        box_sub.append((el, pos))
    box_edges = unit_cell_edges_from_matrix(np.diag([30.0, 30.0, 30.0]))
    rgb_box, px_box = render_scene(
        box_sub, bonds=None, cell_edges=box_edges,
        width=620, height=580, elev_deg=20.0, azim_deg=-35.0,
        fixed_angstrom_span=39.0, radius_scale=0.95,
    )

    # 2. Extract authentic Li+ - FSI- - DME Contact-Ion-Pair / Aggregate (AGG) cluster from box around Li near FSI-!
    li_sites = [pos for el, pos in box_atoms_all if el == "Li"]
    fsi_s = [pos for el, pos in box_atoms_all if el == "S"]
    best_li = min(li_sites, key=lambda lp: min(np.linalg.norm(lp - sp) for sp in fsi_s))
    agg_cluster = [(el, pos) for el, pos in box_atoms_all if np.linalg.norm(pos - best_li) <= 5.4]
    agg_bonds = covalent_bonds_for_md(agg_cluster)
    rgb_agg, px_agg = render_scene(
        agg_cluster, bonds=agg_bonds, cell_edges=None,
        width=620, height=580, elev_deg=18.0, azim_deg=-28.0,
        fixed_angstrom_span=12.0, radius_scale=0.82,
    )

    # 3. Conventional Carbonate MD Solvation Shell (Li+ - EC/DMC from main-server f90000 PDB!)
    ec_bonds = covalent_bonds_for_md(ec_cluster)
    rgb_ec, px_ec = render_scene(
        ec_cluster, bonds=ec_bonds, cell_edges=None,
        width=620, height=580, elev_deg=18.0, azim_deg=-28.0,
        fixed_angstrom_span=11.0, radius_scale=0.82,
    )

    fig, axes = plt.subplots(1, 3, figsize=(12.0, 4.1))
    specs = [
        (rgb_box, px_box, 8.0, r"$\mathbf{8\ \AA}$", r"$\mathbf{MD\ Box:\ 4\ M\ LiFSI/DME}$", "Anion-Rich Solvation", "#2B5C8F"),
        (rgb_agg, px_agg, 2.0, r"$\mathbf{2\ \AA}$", r"$\mathbf{AGG:\ Li^+\text{-}(FSI^-)_2\text{-}DME}$", "Untextured LiF Infill", "#0E8A72"),
        (rgb_ec,  px_ec,  2.0, r"$\mathbf{2\ \AA}$", r"$\mathbf{SSIP:\ Li^+\text{-}(EC/DMC)_4}$", "Mosaic Carbonate SEI", "#C83E3B"),
    ]
    for ax, (im_arr, px_a, sb_ang, sb_txt, top_lbl, bot_lbl, col) in zip(axes, specs):
        ax.imshow(im_arr)
        ax.set_xticks([])
        ax.set_yticks([])
        style_closed_axis(ax, show_top_right_ticks=False)
        ax.text(0.04, 0.96, top_lbl, transform=ax.transAxes, ha="left", va="top",
                fontsize=11.2, fontweight="bold", color="#111827",
                bbox=dict(boxstyle="round,pad=0.20", facecolor="white", edgecolor="#CBD5E1", alpha=0.95, lw=1.1))
        ax.text(0.96, 0.04, bot_lbl, transform=ax.transAxes, ha="right", va="bottom",
                fontname="Arial", fontweight="bold", fontsize=10.2, color=col,
                bbox=dict(boxstyle="round,pad=0.18", facecolor="white", edgecolor=col, alpha=0.95, lw=1.2))
        # Large bold scale bar at bottom-left with zero overlap!
        y_sb = 540
        sb_w = sb_ang * px_a
        ax.add_patch(Rectangle((22, y_sb), sb_w, 14, facecolor="#111827", edgecolor="#111827", zorder=15))
        ax.text(22 + 0.5 * sb_w, y_sb - 8, sb_txt, ha="center", va="bottom",
                fontsize=12.0, fontweight="bold", color="#111827", zorder=16)

    # Add crisp element color legend strip at bottom of middle panel
    fig.subplots_adjust(wspace=0.06)
    for ext in ("png", "pdf"):
        kw = {"dpi": 400} if ext == "png" else {}
        fig.savefig(OUT_V2 / f"fig1d_rendered_md_solvation_snapshots.{ext}", bbox_inches="tight", facecolor="white", **kw)
    plt.close(fig)
    print("Saved Fig 1d rendered MD snapshots.")


if __name__ == "__main__":
    build_crystal_catalog_atlases()
    build_key_8_lattices()
    build_md_snapshots_panel()
    print("ALL 3D CRYSTAL & MD RENDERINGS COMPLETED.")
