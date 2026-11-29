"""Geynius Research house figure style.

Every figure in the project goes through this module so colours, fonts, sizes and exports
stay the same everywhere. The specs follow Nature Portfolio figure guidelines: single column 89 mm,
double column 183 mm, Arial/Helvetica, 5-7 pt text, vector output plus 600 dpi raster.

Usage:
    from geynius_research.plotting import style
    style.apply()
    fig, ax = style.figure("single", height_mm=60)
    ...
    style.save(fig, "fig2_survival", data=df)   # writes PDF, SVG, TIFF, PNG + source CSV
"""
from __future__ import annotations

import json
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

MM = 1 / 25.4
WIDTHS_MM = {"single": 89, "onehalf": 120, "double": 183}

# Categorical palette: Okabe-Ito, which is safe for colour-blind readers.
# The order is fixed so the same group keeps the same colour in every figure.
CATEGORICAL = {
    "blue": "#0072B2",
    "orange": "#E69F00",
    "green": "#009E73",
    "vermillion": "#D55E00",
    "sky": "#56B4E9",
    "purple": "#CC79A7",
    "yellow": "#F0E442",  # fills only: 1.3:1 contrast on white, never lines or text
    "charcoal": "#333333",  # not mid-grey: #7F7F7F vs green falls to dE~10 under deuteranopia
}
CYCLE = list(CATEGORICAL.values())

# Data-type colours for pipeline schematics (see docs/figures/house-style.md section 4.2).
# A data type keeps its hue in Fig 1 and in every plot after it.
MODALITY = {
    "dna": CATEGORICAL["blue"],
    "rna": CATEGORICAL["green"],
    "protein_metabolite": CATEGORICAL["orange"],
    "imaging": CATEGORICAL["purple"],
    "clinical": CATEGORICAL["sky"],
    "model_output": CATEGORICAL["vermillion"],
}

# Neutrals for schematic machinery (banners, tiles, pills, model blocks).
NEUTRAL = {
    "ink": "#222222",
    "banner": "#EDEEEF",
    "tile": "#F7F7F7",
    "block": "#E3E4E6",
    "pill": "#7A7A7A",
    "rule": "#E6E6E6",
    "ns": "#BDBDBD",
}


def tint(hex_colour: str, amount: float) -> str:
    """Mix a colour with white. amount=0.2 gives a 20% tint for schematic fills."""
    rgb = [int(hex_colour[i:i + 2], 16) for i in (1, 3, 5)]
    return "#" + "".join(f"{round(c + (255 - c) * (1 - amount)):02X}" for c in rgb)

# Semantic colours used in pipeline schematics and in plots.
SEMANTIC = {
    "case": CATEGORICAL["vermillion"],
    "control": CATEGORICAL["blue"],
    "up": CATEGORICAL["vermillion"],
    "down": CATEGORICAL["blue"],
    "ns": "#BDBDBD",
    "ink": "#222222",
    "grid": "#E6E6E6",
}

# Continuous maps (perceptually uniform, CVD-safe). Never use jet/rainbow.
SEQUENTIAL = "viridis"
DIVERGING = LinearSegmentedColormap.from_list(
    "geynius_div", ["#0072B2", "#9ECAE9", "#F7F7F7", "#F4A582", "#D55E00"]
)
mpl.colormaps.register(DIVERGING, force=True)

RC = {
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
    "font.size": 7,
    "axes.titlesize": 7,
    "axes.labelsize": 7,
    "xtick.labelsize": 6,
    "ytick.labelsize": 6,
    "legend.fontsize": 6,
    "legend.frameon": False,
    "axes.linewidth": 0.6,
    "xtick.major.width": 0.6,
    "ytick.major.width": 0.6,
    "xtick.major.size": 2.5,
    "ytick.major.size": 2.5,
    "lines.linewidth": 1.0,
    "lines.markersize": 3,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.edgecolor": SEMANTIC["ink"],
    "axes.labelcolor": SEMANTIC["ink"],
    "text.color": SEMANTIC["ink"],
    "xtick.color": SEMANTIC["ink"],
    "ytick.color": SEMANTIC["ink"],
    "axes.prop_cycle": mpl.cycler(color=CYCLE),
    "image.cmap": SEQUENTIAL,
    "savefig.dpi": 600,
    "savefig.bbox": "tight",
    "savefig.pad_inches": 0.02,
    "pdf.fonttype": 42,  # embed TrueType so text stays editable in Illustrator/Inkscape
    "ps.fonttype": 42,
    "svg.fonttype": "none",
}


def apply() -> None:
    """Apply the house style globally."""
    mpl.rcParams.update(RC)


def figure(width: str = "single", height_mm: float = 60, **kwargs):
    """Create a figure at a journal column width (single/onehalf/double)."""
    w = WIDTHS_MM[width] * MM
    return plt.subplots(figsize=(w, height_mm * MM), **kwargs)


def panel_label(ax, letter: str, x: float = -0.18, y: float = 1.05) -> None:
    """Add a Nature-style bold lower-case panel label (a, b, c...)."""
    ax.text(x, y, letter.lower(), transform=ax.transAxes, fontsize=8,
            fontweight="bold", va="bottom", ha="left")


def save(fig, name: str, outdir: str | Path = "results/figures", data=None, meta: dict | None = None):
    """Export the figure as vector PDF + SVG and 600 dpi TIFF + PNG, plus the source data.

    Nature-portfolio journals ask for the source data of each figure; we keep it next to the image.
    """
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    for ext in ("pdf", "svg"):
        fig.savefig(out / f"{name}.{ext}")
    fig.savefig(out / f"{name}.png", dpi=600)
    fig.savefig(out / f"{name}.tiff", dpi=600, pil_kwargs={"compression": "tiff_lzw"})
    if data is not None:
        data.to_csv(out / f"{name}_source_data.csv", index=False)
    if meta:
        (out / f"{name}_meta.json").write_text(json.dumps(meta, indent=2, default=str))
    return out / name
