"""Render the Geynius Research palette reference sheet (docs/figures/palette_sheet.*)."""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from geynius_research.plotting import style

style.apply("nature")
fig = plt.figure(figsize=(style.WIDTHS_MM["double"] * style.MM, 105 * style.MM))
gs = fig.add_gridspec(3, 3, height_ratios=[1, 1, 1.3], hspace=0.9, wspace=0.35)

def swatches(ax, colours, title):
    for i, (k, v) in enumerate(colours.items()):
        ax.add_patch(plt.Rectangle((i, 0), 0.9, 1, color=v, lw=0))
        ax.text(i + 0.45, -0.25, k.replace("_", "/"), ha="center", va="top", fontsize=5.5)
        ax.text(i + 0.45, -0.75, v, ha="center", va="top", fontsize=5, color="#555555")
    ax.set_xlim(-0.1, len(colours)); ax.set_ylim(-1.2, 1.05); ax.axis("off"); ax.set_title(title, loc="left")

ax = fig.add_subplot(gs[0, :]); swatches(ax, style.CATEGORICAL, "Categorical (Okabe-Ito, fixed order)"); style.panel_label(ax, "a", x=-0.02)
ax = fig.add_subplot(gs[1, :2]); swatches(ax, style.MODALITY, "Data-type colours (schematics + plots)"); style.panel_label(ax, "b", x=-0.03)
ax = fig.add_subplot(gs[1, 2])
grad = np.linspace(0, 1, 256)[None, :]
ax.imshow(grad, aspect="auto", cmap=style.SEQUENTIAL, extent=(0, 1, 0.6, 1))
ax.imshow(grad, aspect="auto", cmap="geynius_div", extent=(0, 1, 0, 0.4))
ax.text(0, 1.05, "sequential: viridis", fontsize=5.5); ax.text(0, 0.45, "diverging: geynius_div", fontsize=5.5)
ax.set_ylim(0, 1.2); ax.axis("off"); style.panel_label(ax, "c", x=-0.05)

rng = np.random.default_rng(7)
ax = fig.add_subplot(gs[2, 0])
x = np.linspace(0, 60, 61)
groups = ["Low risk", "High risk"]
for g, c, lam in zip(groups, [style.SEMANTIC["control"], style.SEMANTIC["case"]], [0.012, 0.035]):
    ax.step(x, np.exp(-lam * x), where="post", color=c, label=g)
ax.set_xlabel("Months"); ax.set_ylabel("Survival probability"); ax.legend(loc="lower left"); style.panel_label(ax, "d")
ax = fig.add_subplot(gs[2, 1])
lfc = rng.normal(0, 1.2, 1500); p = 10 ** -np.abs(lfc * rng.uniform(0.5, 3, 1500))
sig = (np.abs(lfc) > 1) & (p < 0.01)
col = np.where(~sig, style.SEMANTIC["ns"], np.where(lfc > 0, style.SEMANTIC["up"], style.SEMANTIC["down"]))
ax.scatter(lfc, -np.log10(p), c=col, s=2, lw=0, rasterized=True)
ax.set_xlabel("log$_2$ fold change"); ax.set_ylabel("$-$log$_{10}$ P"); style.panel_label(ax, "e")
ax = fig.add_subplot(gs[2, 2])
data = [rng.normal(m, 0.08, 30) for m in (0.62, 0.68, 0.74, 0.79)]
bp = ax.boxplot(data, widths=0.55, patch_artist=True, showfliers=False, medianprops={"color": style.SEMANTIC["ink"]})
for b, c in zip(bp["boxes"], style.CYCLE): b.set_facecolor(style.tint(c, 0.4)); b.set_edgecolor(c)
for i, d in enumerate(data, 1): ax.scatter(np.full(30, i) + rng.uniform(-0.12, 0.12, 30), d, s=2, color=style.CYCLE[i - 1], lw=0)
ax.set_xticks([1, 2, 3, 4], ["Clinical", "RNA", "Flux", "Fused"]); ax.set_ylabel("C-index"); style.panel_label(ax, "f")
fig.text(0.01, -0.02, "Panels d-f use illustrative synthetic data to demonstrate plot conventions only.", fontsize=5, color="#555555")

src = pd.DataFrame({"name": list(style.CATEGORICAL) + list(style.MODALITY),
                    "hex": list(style.CATEGORICAL.values()) + list(style.MODALITY.values()),
                    "set": ["categorical"] * len(style.CATEGORICAL) + ["modality"] * len(style.MODALITY)})
style.save(fig, "palette_sheet", outdir="docs/figures", data=src, meta={"script": "scripts/make_palette_sheet.py"})
print("saved")
