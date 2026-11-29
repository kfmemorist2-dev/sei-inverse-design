"""Persistent Nature Portfolio + User Mandatory Plotting Style Helper.

Enforces across EVERY figure and subplot:
1. Arial Bold font for ALL text (including custom mathtext Arial:bold for subscripts/superscripts).
2. Closed 4-sided axes (top, bottom, left, right spines ALL visible, lw=1.55).
3. NO inner grid lines (axes.grid = False).
4. Enlarged text & bold enlarged scale bars.
5. NO subplot titles in composite panels.
"""
from __future__ import annotations

import matplotlib
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle


def apply_mandatory_style() -> None:
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica"],
        "font.weight": "bold",
        "axes.labelweight": "bold",
        "axes.titleweight": "bold",
        "font.size": 11.5,
        "axes.labelsize": 12.5,
        "axes.titlesize": 12.5,
        "xtick.labelsize": 11.0,
        "ytick.labelsize": 11.0,
        "legend.fontsize": 10.0,
        "axes.linewidth": 1.6,
        "axes.grid": False,
        "xtick.direction": "in",
        "ytick.direction": "in",
        "xtick.top": True,
        "ytick.right": True,
        "xtick.major.width": 1.4,
        "ytick.major.width": 1.4,
        "xtick.major.size": 4.5,
        "ytick.major.size": 4.5,
        "xtick.minor.width": 1.0,
        "ytick.minor.width": 1.0,
        "mathtext.fontset": "custom",
        "mathtext.rm": "Arial:bold",
        "mathtext.bf": "Arial:bold",
        "mathtext.it": "Arial:bold:italic",
        "mathtext.sf": "Arial:bold",
        "mathtext.default": "bf",
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    })


def style_closed_axis(ax, show_top_right_ticks: bool = True) -> None:
    """Enforce closed 4-sided box, bold tick labels, no grid, and NO subplot title."""
    ax.grid(False)
    ax.set_title("")
    for side in ("top", "right", "bottom", "left"):
        ax.spines[side].set_visible(True)
        ax.spines[side].set_linewidth(1.6)
        ax.spines[side].set_color("#111827")
    ax.tick_params(
        axis="both",
        which="both",
        direction="in",
        top=show_top_right_ticks,
        right=show_top_right_ticks,
        width=1.4,
        length=4.5,
        labelsize=11.0,
        colors="#111827",
    )
    for lbl in list(ax.get_xticklabels()) + list(ax.get_yticklabels()):
        lbl.set_fontname("Arial")
        lbl.set_fontweight("bold")


def add_bold_scale_bar(
    ax,
    x0: float,
    y0: float,
    length_data: float,
    label: str,
    bar_height_frac: float = 0.022,
    fontsize: float = 12.0,
    color: str = "#111827",
    bg_box: bool = True,
) -> None:
    """Draw a thick, high-contrast scale bar with large Arial Bold text."""
    xlim = ax.get_xlim()
    ylim = ax.get_ylim()
    yr = abs(ylim[1] - ylim[0])
    xr = abs(xlim[1] - xlim[0])
    bh = yr * bar_height_frac
    if bg_box:
        pad_x = xr * 0.025
        pad_y = yr * 0.035
        ax.add_patch(
            Rectangle(
                (x0 - pad_x, y0 - pad_y * 0.65),
                length_data + 2 * pad_x,
                bh + yr * 0.095,
                facecolor="white",
                edgecolor="#CBD5E1",
                linewidth=1.1,
                alpha=0.94,
                zorder=18,
            )
        )
    ax.add_patch(
        Rectangle(
            (x0, y0),
            length_data,
            bh,
            facecolor=color,
            edgecolor=color,
            linewidth=0.8,
            zorder=19,
        )
    )
    ax.text(
        x0 + length_data / 2.0,
        y0 + bh + yr * 0.018,
        label,
        ha="center",
        va="bottom",
        fontname="Arial",
        fontweight="bold",
        fontsize=fontsize,
        color=color,
        zorder=20,
    )
