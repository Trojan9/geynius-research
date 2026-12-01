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


# Journal profiles. The palette, fonts and layout stay the same; only the sizes the journal
# requires change. See docs/standards/publication-standards.md for the sources.
JOURNALS = {
    # Nature figure guide: 89/183 mm, 5-7 pt, 8 pt bold panel letters, lines 0.25-1 pt, vector main figures.
    "nature": {"widths": {"single": 89, "onehalf": 120, "double": 183}, "base_pt": 7, "small_pt": 6,
               "panel_pt": 8, "axis_lw": 0.6, "line_lw": 1.0},
    # Nature Communications author page: 88/180 mm, lines at least 1 pt.
    "natcomms": {"widths": {"single": 88, "onehalf": 120, "double": 180}, "base_pt": 7, "small_pt": 6,
                 "panel_pt": 8, "axis_lw": 1.0, "line_lw": 1.0},
    # PLOS: 6.68-19.05 cm wide, 8-12 pt text, TIFF/EPS 300-600 dpi.
    "plos": {"widths": {"single": 83, "onehalf": 132, "double": 173}, "base_pt": 9, "small_pt": 8,
             "panel_pt": 12, "axis_lw": 0.75, "line_lw": 1.25},
    # OUP Bioinformatics / Briefings: Nature-like sizing is accepted.
    "oup": {"widths": {"single": 86, "onehalf": 120, "double": 178}, "base_pt": 7, "small_pt": 6,
            "panel_pt": 8, "axis_lw": 0.75, "line_lw": 1.0},
}
ACTIVE = {"journal": "nature"}


def _register_fonts() -> str:
    """Make Arial available and return the font family matplotlib will actually use.

    Linux runtimes such as Colab ship without Arial and silently fall back to Liberation Sans,
    which journals do not list. Arial cannot go in the repo (licence), so the .ttf files live in
    the private data area: $GEYNIUS_FONTS, else <GEYNIUS_DATA>/../fonts.
    """
    import os
    import warnings
    from matplotlib import font_manager

    d = os.environ.get("GEYNIUS_FONTS")
    if not d and os.environ.get("GEYNIUS_DATA"):
        d = str(Path(os.environ["GEYNIUS_DATA"]).parent / "fonts")
    if d and Path(d).is_dir():
        for f in sorted(Path(d).glob("*.tt[fc]")):
            font_manager.fontManager.addfont(str(f))
    resolved = font_manager.FontProperties(family=["sans-serif"])
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        name = font_manager.get_font(font_manager.findfont(resolved)).family_name
    if name not in ("Arial", "Helvetica"):
        warnings.warn(f"Figures will use {name!r}, not Arial/Helvetica as journals require. "
                      "Put Arial.ttf and 'Arial Bold.ttf' in $GEYNIUS_FONTS.", stacklevel=3)
    return name


def apply(journal: str = "nature") -> None:
    """Apply the house style globally, sized for a target journal (nature/natcomms/plos/oup)."""
    j = JOURNALS[journal]
    ACTIVE["journal"] = journal
    WIDTHS_MM.update(j["widths"])
    rc = dict(RC)
    rc.update({
        "font.size": j["base_pt"], "axes.titlesize": j["base_pt"], "axes.labelsize": j["base_pt"],
        "xtick.labelsize": j["small_pt"], "ytick.labelsize": j["small_pt"], "legend.fontsize": j["small_pt"],
        "axes.linewidth": j["axis_lw"], "xtick.major.width": j["axis_lw"], "ytick.major.width": j["axis_lw"],
        "lines.linewidth": j["line_lw"],
    })
    mpl.rcParams.update(rc)
    ACTIVE["font"] = _register_fonts()


def figure(width: str = "single", height_mm: float = 60, **kwargs):
    """Create a figure at a journal column width (single/onehalf/double). Max height 170 mm (Nature)."""
    w = WIDTHS_MM[width] * MM
    return plt.subplots(figsize=(w, min(height_mm, 170) * MM), **kwargs)


def panel_label(ax, letter: str, x: float = -0.18, y: float = 1.05) -> None:
    """Add a Nature-style bold lower-case panel label (a, b, c...)."""
    ax.text(x, y, letter.lower(), transform=ax.transAxes,
            fontsize=JOURNALS[ACTIVE["journal"]]["panel_pt"],
            fontweight="bold", va="bottom", ha="left")


def save(fig, name: str, outdir: str | Path = "results/figures", data=None, meta: dict | None = None):
    """Export a figure in every format we might need, plus its source data.

    - PDF (primary submission file): vector, TrueType-embedded editable text, raster parts at 600 dpi.
    - SVG: editable in Inkscape for final assembly of multi-panel figures.
    - TIFF (LZW) + PNG at 600 dpi: for PLOS, Extended Data, slides and the web.
    - <name>_source_data.csv: Nature Portfolio asks for the source data behind each figure.
    - <name>_meta.json: journal profile, code version and any extra provenance.
    """
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    fig.savefig(out / f"{name}.pdf", dpi=600)
    fig.savefig(out / f"{name}.svg")
    fig.savefig(out / f"{name}.png", dpi=600)
    fig.savefig(out / f"{name}.tiff", dpi=600, pil_kwargs={"compression": "tiff_lzw"})
    if data is not None:
        data.to_csv(out / f"{name}_source_data.csv", index=False)
    info = {"journal_profile": ACTIVE["journal"], "font": ACTIVE.get("font"), **(meta or {})}
    try:
        import subprocess
        info["git_commit"] = subprocess.run(["git", "rev-parse", "--short", "HEAD"], capture_output=True,
                                            text=True, check=False).stdout.strip()
    except OSError:
        pass
    (out / f"{name}_meta.json").write_text(json.dumps(info, indent=2, default=str))
    return out / name
