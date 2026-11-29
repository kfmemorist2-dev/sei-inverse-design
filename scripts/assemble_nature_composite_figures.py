#!/usr/bin/env python3
"""Assemble individual high-resolution panels into 5 complete Nature-style figures.

Preserves exact native aspect ratios of all sub-panels (zero stretching), adds bold
lowercase Nature Portfolio panel labels (a, b, c, d, e), exports 400 DPI PNG + PDF
to both workspace figures_publication_v1/assembled/ and the conversation artifact folder,
and updates the Zenodo open-source code folder with all plotting scripts.
"""
from __future__ import annotations

import hashlib
import pathlib
import shutil
import zipfile
from PIL import Image, ImageDraw, ImageFont
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = pathlib.Path(r"C:\Users\USTC\Documents\电解液筛选\sei_inverse_design")
PANELS = ROOT / "figures_publication_v1" / "panels"
ASSEMBLED = ROOT / "figures_publication_v1" / "assembled"
ART = pathlib.Path(r"C:\Users\USTC\.gemini\antigravity\brain\65bfe6f4-64c6-41ba-9eb6-526c2d4de9c3")
STAGE = pathlib.Path(r"C:\Users\USTC\Documents\电解液筛选\zenodo_open_dataset_v1")
UPLOADS = ART / "browser_sandbox" / "uploads"

ASSEMBLED.mkdir(parents=True, exist_ok=True)

def load_font(size: int, bold: bool = True):
    candidates = [
        r"C:\Windows\Fonts\arialbd.ttf" if bold else r"C:\Windows\Fonts\arial.ttf",
        r"C:\Windows\Fonts\calibrib.ttf" if bold else r"C:\Windows\Fonts\calibri.ttf",
        r"C:\Windows\Fonts\segoeui.ttf",
    ]
    for fp in candidates:
        if pathlib.Path(fp).exists():
            return ImageFont.truetype(fp, size=size)
    return ImageFont.load_default()

def compose_rows(
    title_header: str,
    rows_spec: list[list[tuple[str, str, float]]],
    out_stem: str,
    canvas_w: int = 3400,
):
    """
    rows_spec: list of rows; each row is a list of (panel_letter, panel_png_stem, width_weight).
    Fits each panel proportionally inside its column width with clean padding and bold 'a','b',... tag.
    """
    margin_x = 64
    gap_x = 52
    gap_y = 54
    top_header_h = 105
    label_pad_top = 18

    font_title = load_font(42, bold=True)
    font_tag = load_font(44, bold=True)

    usable_w = canvas_w - 2 * margin_x
    rendered_rows = []
    total_h = top_header_h + margin_x

    for row in rows_spec:
        n_cols = len(row)
        w_sum = sum(item[2] for item in row)
        row_avail_w = usable_w - gap_x * (n_cols - 1)

        col_imgs = []
        max_col_h = 0
        for letter, stem, weight in row:
            col_w = int(row_avail_w * (weight / w_sum))
            im = Image.open(PANELS / f"{stem}.png").convert("RGB")
            # Fit inside col_w (and cap single row height to 1180 px so wide single-panel rows stay balanced)
            scale = min((col_w - 24) / im.width, 1180 / im.height)
            new_w = int(im.width * scale)
            new_h = int(im.height * scale)
            im_resized = im.resize((new_w, new_h), Image.Resampling.LANCZOS)
            col_imgs.append((letter, im_resized, col_w))
            max_col_h = max(max_col_h, new_h + label_pad_top + 16)

        rendered_rows.append((col_imgs, max_col_h))
        total_h += max_col_h + gap_y

    canvas = Image.new("RGB", (canvas_w, total_h), (255, 255, 255))
    draw = ImageDraw.Draw(canvas)

    # Top figure title bar
    draw.text((margin_x, 34), title_header, fill=(26, 32, 44), font=font_title)
    draw.line([(margin_x, 92), (canvas_w - margin_x, 92)], fill=(203, 213, 224), width=3)

    curr_y = top_header_h + 14
    for col_imgs, row_h in rendered_rows:
        curr_x = margin_x
        for letter, im_r, col_w in col_imgs:
            # Subtle card border around each panel
            draw.rounded_rectangle(
                [curr_x, curr_y, curr_x + col_w, curr_y + row_h],
                radius=14, outline=(226, 232, 240), width=2, fill=(255, 255, 255)
            )
            # Center image horizontally and vertically inside cell (leaving room at top-left for 'a')
            ix = curr_x + (col_w - im_r.width) // 2
            iy = curr_y + label_pad_top + (row_h - label_pad_top - im_r.height) // 2
            canvas.paste(im_r, (ix, iy))
            # Draw crisp bold Nature panel letter ('a', 'b', ...)
            draw.rounded_rectangle([curr_x + 10, curr_y + 8, curr_x + 56, curr_y + 56], radius=8, fill=(255, 255, 255))
            draw.text((curr_x + 18, curr_y + 6), letter, fill=(15, 23, 42), font=font_tag)
            curr_x += col_w + gap_x
        curr_y += row_h + gap_y

    png_path = ASSEMBLED / f"{out_stem}.png"
    pdf_path = ASSEMBLED / f"{out_stem}.pdf"
    canvas.save(png_path, dpi=(400, 400))
    canvas.save(pdf_path, "PDF", resolution=400.0)
    shutil.copy2(png_path, ART / f"{out_stem}.png")
    print(f"Assembled {out_stem}: {canvas.width}x{canvas.height} px")

def main():
    compose_rows(
        "Figure 1 | Provenance-Gated DFT Dataset Construction & Multi-Constraint Screening",
        [
            [("a", "fig1a_dft_screening_schematic", 1.0)],
            [("b", "fig1b_provenance_attrition_funnel", 0.96), ("c", "fig1c_pugh_vs_modulus_nature_benchmark", 1.04)],
            [("d", "fig1d_bandgap_and_stability_audit", 0.96), ("e", "fig1e_live_server_relaxation_trajectories", 1.04)],
        ],
        "Figure1_DFT_Dataset_Construction",
    )

    compose_rows(
        "Figure 2 | Desirable SEI Definition, Crystal Tensor Anisotropy & Target 3D Architecture Generation",
        [
            [("a", "fig2a_three_sei_paradigms_schematic", 1.0)],
            [("b", "fig2b_desirable_sei_radar_definition", 1.0), ("c", "fig2c_crystal_tensor_polar_modulus", 1.0)],
            [("d", "fig2d_periodic_transport_and_4f_window", 1.05), ("e", "fig2e_target_topology_evolution_64cube", 0.95)],
        ],
        "Figure2_Desirable_SEI_and_Target_Generation",
    )

    compose_rows(
        "Figure 3 | Full-Field 64³ 3D Electro-Chemo-Mechanical & Interfacial Debonding Analysis",
        [
            [("a", "fig3a_64cube_rve_3d_cutaway", 0.92), ("b", "fig3b_current_crowding_field_slices", 1.08)],
            [("c", "fig3c_interfacial_peel_traction_debonding", 1.04), ("d", "fig3d_ag_percolation_shorting_cliff", 0.96)],
            [("e", "fig3e_sobol_sensitivity_and_occlusion_map", 1.0)],
        ],
        "Figure3_3D_ElectroChemoMechanical_Analysis",
    )

    compose_rows(
        "Figure 4 | Inverse SEI Generation Network, Stoichiometric Retrosynthesis & Tolerance Envelope",
        [
            [("a", "fig4a_inverse_network_workflow_schematic", 1.0)],
            [("b", "fig4b_inverse_22140_candidate_pareto", 1.0), ("c", "fig4c_milp_stoichiometric_volume_balance", 1.0)],
            [("d", "fig4d_moisture_hf_gassing_survival", 1.0), ("e", "fig4e_selfassembly_and_thickness_tolerance", 1.0)],
        ],
        "Figure4_Inverse_Generation_and_Retrosynthesis_Network",
    )

    compose_rows(
        "Figure 5 | Pre-Experiment Chemical Growth Protocol & Quantitative Validation Benchmarks (1 Target vs 1 Control)",
        [
            [("a", "fig5a_target_vs_single_control_protocol", 1.0)],
            [("b", "fig5b_predicted_eis_and_leakage_benchmarks", 1.06), ("c", "fig5c_predicted_xps_depth_signature", 0.94)],
            [("d", "fig5d_qc_go_nogo_verification_matrix", 1.0)],
        ],
        "Figure5_Experimental_Protocol_and_Validation_Benchmarks",
    )

    # Also include the 3 figure scripts + assembled PDFs into zenodo_open_dataset_v1 and refresh the staged ZIP!
    if STAGE.exists():
        d04 = STAGE / "04_reproducible_open_source_solvers"
        for sc in ["plot_panels_fig1_fig2.py", "plot_panels_fig3_fig4_fig5.py", "assemble_nature_composite_figures.py"]:
            txt = (ROOT / "scripts" / sc).read_text(encoding="utf-8")
            txt = txt.replace(r"C:\Users\USTC\Documents\电解液筛选", "<WORKSPACE_ROOT>")
            (d04 / sc).write_text(txt, encoding="utf-8")
        d05 = STAGE / "05_publication_figures"
        d05.mkdir(parents=True, exist_ok=True)
        for f in sorted(ASSEMBLED.glob("*.png")):
            shutil.copy2(f, d05 / f.name)

        # Recompute SHA256SUMS.txt & rebuild SEI_Inverse_Design_Multiscale_Dataset_v1.0.zip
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
        print(f"Updated Zenodo ZIP with scripts & figures: {zip_out.stat().st_size/1024/1024:.2f} MB")

if __name__ == "__main__":
    main()
