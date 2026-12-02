"""
Unified Nature-Standard Plotting & 3D Rendering Style Module for SEI V3 Manuscript.
Strictly enforces Section VII of the V3 Re-layout Specification:
  - Double-column width: 180 mm (7.087 inches)
  - Font: Arial Bold everywhere (including custom Arial:bold mathtext)
  - Subpanel labels: lowercase bold 'a', 'b', 'c', 'd' (11 pt)
  - Axes: Closed on all 4 sides, inward ticks, ZERO internal grid lines, NO subplot titles
  - Scale bars: Bold line + bold enlarged text, positioned outside structure bounds (zero overlap)
  - Exact V3 Atom & 3D Composite Color Palettes
"""
import re
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.colors import to_rgb, LinearSegmentedColormap
from matplotlib.text import Text

# Register Windows Arial Bold
ARIAL_BOLD_PATH = Path("C:/Windows/Fonts/arialbd.ttf")
if ARIAL_BOLD_PATH.exists():
    font_manager.fontManager.addfont(str(ARIAL_BOLD_PATH))

# Exact V3 Atom Color Palette (Section VII)
ATOM_COLORS = {
    "Li": "#9353D3",
    "O":  "#EB6B56",
    "C":  "#A6ACB3",
    "F":  "#BFE3F7",
    "N":  "#2346C8",
    "S":  "#F7DF86",
    "P":  "#E3AA70",
    "Ag": "#B5BBC4",
    "H":  "#E8ECF2",
    "Cl": "#8FD3B6",
    "Br": "#C98A76",
    "I":  "#8A6BBE",
    "B":  "#ECA192",
}

# Exact V3 3D Composite Structure Color Palette (Section VII)
COMPOSITE_COLORS = {
    "lif_matrix":    "#B9D2E8",
    "beta_li3n":     "#9472BD",
    "organic_outer": "#8EB5A5",
    "protective":    "#D8AE72",
    "li_metal":      "#949DAA",
    "electrolyte":   "#E9C9B8",
}

# High-contrast stroke / line accents harmonized with COMPOSITE_COLORS for 2D curves & bars
ACCENT = {
    "ink":          "#1C2940",
    "slate":        "#4E5D73",
    "lif_dark":     "#2B6A99",
    "nitride_dark": "#6E48A3",
    "outer_dark":   "#2E7A5F",
    "ochre_dark":   "#B86B2B",
    "coral_alert":  "#C94A38",
    "bg_soft":      "#F6F8FB",
    "border_soft":  "#C6D1DEC0",
}

# Unified harmonized colormaps derived from the V3 palette
CMAP_GAP = LinearSegmentedColormap.from_list(
    "v3_gap", ["#EB6B56", "#E3AA70", "#8EB5A5", "#4D8AB8", "#2346C8", "#6E48A3"]
)
CMAP_MODULUS = LinearSegmentedColormap.from_list(
    "v3_modulus", ["#B9D2E8", "#6CA2CC", "#8EB5A5", "#D8AE72", "#EB6B56"]
)
CMAP_FLUX = LinearSegmentedColormap.from_list(
    "v3_flux", ["#F5F7FA", "#B9D2E8", "#9472BD", "#D8AE72", "#EB6B56", "#9E2416"]
)
CMAP_PHASE_WINDOW = LinearSegmentedColormap.from_list(
    "v3_window", ["#2E7A5F", "#8EB5A5", "#F3E5AB", "#E3AA70", "#C94A38"]
)

MM_TO_INCH = 1.0 / 25.4
DOUBLE_COL_W = 180.0 * MM_TO_INCH  # 7.0866 inches


def apply_v3_style():
    plt.rcParams.update({
        "font.family": "Arial",
        "font.weight": "bold",
        "font.size": 8.2,
        "axes.labelsize": 8.6,
        "axes.labelweight": "bold",
        "axes.titleweight": "bold",
        "axes.linewidth": 1.15,
        "axes.edgecolor": ACCENT["ink"],
        "axes.grid": False,
        "axes.spines.top": True,
        "axes.spines.bottom": True,
        "axes.spines.left": True,
        "axes.spines.right": True,
        "xtick.direction": "in",
        "ytick.direction": "in",
        "xtick.top": True,
        "ytick.right": True,
        "xtick.major.width": 1.05,
        "ytick.major.width": 1.05,
        "xtick.major.size": 3.4,
        "ytick.major.size": 3.4,
        "xtick.labelsize": 7.8,
        "ytick.labelsize": 7.8,
        "legend.frameon": False,
        "legend.fontsize": 7.2,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
        "mathtext.fontset": "custom",
        "mathtext.rm": "Arial:bold",
        "mathtext.bf": "Arial:bold",
        "mathtext.it": "Arial:bold",
        "mathtext.sf": "Arial:bold",
        "mathtext.fallback": "stixsans",
        "axes.unicode_minus": False,
    })


def style_closed_2d_ax(ax):
    """Guarantee closed 4-sided frame, inward ticks on all 4 sides, zero grid, zero title."""
    ax.grid(False)
    ax.set_title("")
    for side in ("top", "bottom", "left", "right"):
        ax.spines[side].set_visible(True)
        ax.spines[side].set_linewidth(1.15)
        ax.spines[side].set_color(ACCENT["ink"])
    ax.tick_params(axis="both", which="both", direction="in", top=True, right=True, colors=ACCENT["ink"])


def panel_label(ax, letter: str, x: float = -0.10, y: float = 1.05):
    """Add Nature-style lowercase bold subpanel label ('a', 'b', 'c'...)."""
    if hasattr(ax, "text2D"):
        ax.text2D(x, y, letter, transform=ax.transAxes, fontsize=11.5, fontweight="bold",
                  color=ACCENT["ink"], ha="left", va="bottom", clip_on=False)
    else:
        ax.text(x, y, letter, transform=ax.transAxes, fontsize=11.5, fontweight="bold",
                color=ACCENT["ink"], ha="left", va="bottom", clip_on=False)


def normalize_subscripts_for_arial(text: str) -> str:
    """Convert Unicode sub/superscripts missing in Windows Arial into custom Arial:bold mathtext without nesting $."""
    if not text:
        return text
    sub_map = str.maketrans("₀₁₂₃₄₅₆₇₈₉", "0123456789")
    sup_map = str.maketrans("⁰¹²³⁴⁵⁶⁷⁸⁹⁺⁻", "0123456789+-")
    if "$" in text:
        # Inside or mixed with mathtext: replace bare unicode sub/sup with _x / ^x if inside $, or split by $
        parts = text.split("$")
        for idx in range(0, len(parts), 2):
            parts[idx] = re.sub(r"[₀₁₂₃₄₅₆₇₈₉]+", lambda m: "$_{" + m.group(0).translate(sub_map) + "}$", parts[idx])
            parts[idx] = re.sub(r"[⁰¹²³⁴⁵⁶⁷⁸⁹⁺⁻]+", lambda m: "$^{" + m.group(0).translate(sup_map) + "}$", parts[idx])
        for idx in range(1, len(parts), 2):
            parts[idx] = re.sub(r"[₀₁₂₃₄₅₆₇₈₉]+", lambda m: "_{" + m.group(0).translate(sub_map) + "}", parts[idx])
            parts[idx] = re.sub(r"[⁰¹²³⁴⁵⁶⁷⁸⁹⁺⁻]+", lambda m: "^{" + m.group(0).translate(sup_map) + "}", parts[idx])
        return "$".join(parts)
    text = re.sub(r"[₀₁₂₃₄₅₆₇₈₉]+", lambda m: "$_{" + m.group(0).translate(sub_map) + "}$", text)
    text = re.sub(r"[⁰¹²³⁴⁵⁶⁷⁸⁹⁺⁻]+", lambda m: "$^{" + m.group(0).translate(sup_map) + "}$", text)
    return text


def fmt_formula(f: str) -> str:
    """Convert plain ASCII chemical formula like Li3PO4 or Ag2S into Li$_3$PO$_4$."""
    return re.sub(r"(?<=[A-Za-z\)])(\d+)", r"$_{\1}$", f)


def save_v3_plate(fig, out_dir: Path, stem: str, dpi: int = 400):
    out_dir.mkdir(parents=True, exist_ok=True)
    # Force draw once so tick Text objects are populated before normalizing subscripts!
    fig.canvas.draw()
    for ax in fig.axes:
        if hasattr(ax, "get_xticklabels"):
            xt = [normalize_subscripts_for_arial(t.get_text()) for t in ax.get_xticklabels()]
            if any(xt):
                try:
                    ax.set_xticklabels(xt)
                except Exception:
                    pass
        if hasattr(ax, "get_yticklabels"):
            yt = [normalize_subscripts_for_arial(t.get_text()) for t in ax.get_yticklabels()]
            if any(yt):
                try:
                    ax.set_yticklabels(yt)
                except Exception:
                    pass
    for item in fig.findobj(Text):
        raw = item.get_text()
        if raw:
            item.set_text(normalize_subscripts_for_arial(raw))
        item.set_fontweight("bold")
    for ext in ("png", "pdf", "svg"):
        fig.savefig(out_dir / f"{stem}.{ext}", dpi=dpi, facecolor="white")
    plt.close(fig)
