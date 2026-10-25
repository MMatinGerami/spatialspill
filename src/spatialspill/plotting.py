"""House style for figures: journal column widths, 7 pt sans-serif, a colour-blind-safe palette.

Sizes follow the common two-column journal layout: 89 mm for a single column, 183 mm for a
double column, text no smaller than 5 pt and no larger than 7 pt in the final figure. Colours
are the Okabe and Ito set, which stays distinguishable under the common forms of colour
blindness and in greyscale print. Every figure is saved as PDF (vector, for the journal) and PNG
(for the README and the notebook).

Usage:
    from spatialspill.plotting import apply_style, figure, panel_label, save, PALETTE
    apply_style()
    fig, axes = figure(width="double", height_mm=60, ncols=3)
    panel_label(axes[0], "a")
    save(fig, "paper/figures/fig1_clonality")
"""

from __future__ import annotations

from pathlib import Path

import matplotlib
import matplotlib.pyplot as plt
import numpy as np
from cycler import cycler

MM = 1 / 25.4
WIDTH_MM = {"single": 89.0, "onehalf": 120.0, "double": 183.0}

# Okabe and Ito (2008), ordered so the first three carry most two- and three-way contrasts
PALETTE = {
    "blue": "#0072B2",
    "orange": "#E69F00",
    "green": "#009E73",
    "vermillion": "#D55E00",
    "sky": "#56B4E9",
    "purple": "#CC79A7",
    "yellow": "#F0E442",
    "black": "#000000",
    "grey": "#999999",
}
SERIES = [PALETTE[k] for k in ("blue", "orange", "green", "vermillion", "sky", "purple", "grey")]
# fixed meanings used across figures
COLOR = {
    "autonomous": PALETTE["vermillion"],
    "ring0": PALETTE["orange"],
    "ring1": PALETTE["sky"],
    "ring2": PALETTE["blue"],
    "ntc": PALETTE["grey"],
    "nominal": PALETTE["black"],
    "old": "#bbbbbb",
    "new": PALETTE["blue"],
}

RC = {
    "font.family": "sans-serif",
    "font.sans-serif": ["Helvetica", "Arial", "Helvetica Neue", "DejaVu Sans"],
    "font.size": 7,
    "axes.titlesize": 7,
    "axes.labelsize": 7,
    "xtick.labelsize": 6,
    "ytick.labelsize": 6,
    "legend.fontsize": 6,
    "legend.frameon": False,
    "axes.linewidth": 0.5,
    "xtick.major.width": 0.5,
    "ytick.major.width": 0.5,
    "xtick.major.size": 2.5,
    "ytick.major.size": 2.5,
    "lines.linewidth": 1.0,
    "patch.linewidth": 0.5,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.prop_cycle": cycler(color=SERIES),
    "savefig.dpi": 300,
    "pdf.fonttype": 42,  # embed TrueType so text stays editable
    "ps.fonttype": 42,
    "figure.dpi": 100,
}


def apply_style() -> None:
    plt.rcParams.update(RC)  # type: ignore[arg-type]


def figure(width: str = "double", height_mm: float = 60.0, nrows: int = 1, ncols: int = 1, **kw):
    """A figure of journal column width; ``kw`` go to ``plt.subplots``."""
    w = WIDTH_MM[width] if isinstance(width, str) else float(width)
    return plt.subplots(nrows, ncols, figsize=(w * MM, height_mm * MM), **kw)


def panel_label(ax, letter: str, dx: float = -0.12, dy: float = 1.04) -> None:
    """Bold lower-case panel letter outside the top-left corner of ``ax``."""
    ax.text(
        dx,
        dy,
        letter,
        transform=ax.transAxes,
        fontsize=8,
        fontweight="bold",
        va="bottom",
        ha="right",
    )


def save(fig, stem: str | Path, formats: tuple[str, ...] = ("pdf", "png")) -> list[Path]:
    """Save ``fig`` as ``<stem>.pdf`` and ``<stem>.png`` with tight bounding boxes."""
    stem = Path(stem)
    stem.parent.mkdir(parents=True, exist_ok=True)
    out = []
    for ext in formats:
        p = stem.with_suffix(f".{ext}")
        fig.savefig(p, bbox_inches="tight", pad_inches=0.02)
        out.append(p)
    plt.close(fig)
    return out


def nominal_line(ax, y: float, label: str | None = None) -> None:
    ax.axhline(y, color=COLOR["nominal"], lw=0.6, ls=(0, (3, 2)), zorder=0)
    if label:
        ax.annotate(
            label,
            xy=(1.0, y),
            xycoords=("axes fraction", "data"),
            fontsize=5,
            ha="right",
            va="bottom",
            color=COLOR["nominal"],
        )


def log_ratio_axis(ax, lo: float = 0.5, hi: float | None = None) -> None:
    ax.set_yscale("log")
    if hi is not None:
        ax.set_ylim(lo, hi)
    ax.yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:g}"))


def asym_err(center: np.ndarray, lo: np.ndarray, hi: np.ndarray) -> np.ndarray:
    """``yerr`` array for asymmetric intervals, clipped at zero."""
    center, lo, hi = (np.asarray(x, dtype=float) for x in (center, lo, hi))
    return np.vstack([np.clip(center - lo, 0, None), np.clip(hi - center, 0, None)])
