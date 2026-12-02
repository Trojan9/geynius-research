"""Graphical abstract for the Journal of Biomedical Informatics submission.

Left: the study in three tiles. Right: the pooled C-index differences that carry the paper's conclusion, read
from manuscript_numbers.json (no number is typed here), with the pre-specified ±0.01 equivalence margin.
JBI asks for a landscape image at least 1,328 px wide that is readable at 13 cm, so the figure is drawn at
13 cm and saved at 400 dpi (about 2,050 px). Run on Colab, not on a laptop.

    python scripts/make_graphical_abstract.py [--numbers paper/manuscript_numbers.json] [--out DIR]
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch  # noqa: E402

from geynius_research.plotting import style  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
MARGIN = 0.01  # pre-registered smallest effect of interest (protocol setting, not a result)


def _rows(n: dict) -> list[tuple[str, dict, str]]:
    """(label, contrast, colour) from top to bottom."""
    M = style.MODALITY
    sec = n["secondary"]["clinunpen"]
    return [
        ("Fluxes added to\nFM embeddings", n["primary"]["Q1"], M["protein_metabolite"]),
        ("Fluxes vs their\nmetabolic genes", n["primary"]["Q2a"], M["protein_metabolite"]),
        ("Fluxes vs shuffled-\nnetwork fluxes", n["primary"]["Q2b"], M["protein_metabolite"]),
        ("Fluxes added to\nclinical covariates*", sec["F vs C"], M["protein_metabolite"]),
        ("FM embeddings added to\nclinical covariates*", sec["E vs C"], M["dna"]),
    ]


def draw(n: dict, out: Path) -> list[Path]:
    style.apply()  # house style and Arial (from $GEYNIUS_FONTS on Colab)
    ink, M = style.NEUTRAL["ink"], style.MODALITY
    fig = plt.figure(figsize=(130 * style.MM, 62 * style.MM))

    # Left: the study.
    ax = fig.add_axes([0.0, 0.0, 0.42, 1.0])
    ax.set_xlim(0, 42)
    ax.set_ylim(0, 62)
    ax.axis("off")

    def tile(y, h, title, sub, colour):
        ax.add_patch(FancyBboxPatch((1.5, y), 37, h, boxstyle="round,pad=0.4,rounding_size=1.2",
                                    fc=style.tint(colour, 0.85), ec=colour, lw=0.8))
        ax.text(20, y + h - 1.6, title, ha="center", va="top", fontsize=7.5, fontweight="bold", color=ink)
        ax.text(20, y + h - 5.6, sub, ha="center", va="top", fontsize=6.3, color=ink, linespacing=1.15)

    c = n["cohorts"]
    tile(44, 14, f"{c['n']} TCGA cancer types",
         f"{c['patients']:,} patients, {c['events']:,} events\n+ {len(n['external_cohorts'])} external cohorts "
         "(CPTAC, METABRIC)", M["rna"])
    tile(23, 17, "Same patients, same folds",
         "clinical covariates (age, sex, stage)\n+ expression · metabolic genes · pathways\n"
         "+ Human-GEM fluxes · shuffled-network fluxes\n+ foundation-model (FM) embeddings", M["clinical"])
    tile(4, 15, "Pre-registered benchmark",
         "elastic-net Cox, 5 × 5 repeated CV\nrandom-effects pooling over cohorts\n"
         f"equivalence margin ±{MARGIN}", M["model_output"])
    for y0, y1 in ((44, 40.6), (23, 19.6)):
        ax.add_patch(FancyArrowPatch((20, y0), (20, y1), arrowstyle="-|>", mutation_scale=7, lw=0.8,
                                     color=style.NEUTRAL["pill"]))

    # Right: the result.
    rows = _rows(n)
    fx = fig.add_axes([0.66, 0.30, 0.32, 0.58])
    fx.axvspan(-MARGIN, MARGIN, color=style.NEUTRAL["block"], lw=0, zorder=0)
    fx.axvline(0, color=ink, lw=0.7, zorder=1)
    for i, (label, r, colour) in enumerate(rows):
        y = len(rows) - 1 - i
        fx.plot([r["ci_low"], r["ci_high"]], [y, y], color=ink, lw=1.3, zorder=2)
        fx.scatter([r["pooled"]], [y], s=26, color=colour, edgecolor=ink, lw=0.6, zorder=3)
    fx.set_yticks(range(len(rows)))
    fx.set_yticklabels([lab for lab, _, _ in rows][::-1], fontsize=6.3)
    fx.set_ylim(-0.6, len(rows) - 0.4)
    lim = MARGIN * 1.6
    fx.set_xlim(-lim, lim)
    fx.set_xticks([-MARGIN, 0, MARGIN])
    fx.set_xticklabels([f"−{MARGIN}", "0", f"+{MARGIN}"], fontsize=6.3)
    fx.set_xlabel(f"Δ C-index, pooled over {c['n']} cohorts (95% CI)", fontsize=6.5)
    fx.tick_params(axis="y", length=0)
    fx.spines["left"].set_visible(False)
    fig.text(0.70, 0.955, "No representation adds prognostic value", ha="center", va="top", fontsize=8,
             fontweight="bold", color=ink)
    fig.text(0.44, 0.115, "Neither mechanism (fluxes) nor pretraining (FM embeddings)\n"
             "improves on age, sex and stage for survival prediction.",
             ha="left", va="center", fontsize=6.5, color=ink, linespacing=1.2)
    fig.text(0.44, 0.025, f"Grey band: pre-specified equivalence margin (±{MARGIN}).  * Clinical covariates unpenalised (post hoc, A8).", ha="left", va="bottom",
             fontsize=5.3, color=style.NEUTRAL["pill"])

    out.mkdir(parents=True, exist_ok=True)
    paths = []
    for ext, kw in (("png", {"dpi": 400}), ("tiff", {"dpi": 400, "pil_kwargs": {"compression": "tiff_lzw"}}),
                    ("pdf", {})):
        p = out / f"graphical_abstract.{ext}"
        fig.savefig(p, facecolor="white", **kw)
        paths.append(p)
    plt.close(fig)
    return paths


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--numbers", default=str(ROOT / "paper" / "manuscript_numbers.json"))
    ap.add_argument("--out", default=str(ROOT / "outputs" / "submission_jbi"))
    a = ap.parse_args()
    for p in draw(json.loads(Path(a.numbers).read_text()), Path(a.out)):
        print("wrote", p)


if __name__ == "__main__":
    main()
