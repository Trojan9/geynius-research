"""Results figures 2-6 (protocol §11), all in the house style with source data saved next to each file.

Arm colours are fixed (validated with the dataviz palette checker: CVD and normal-vision separation
pass; sky and orange are below 3:1 contrast, so arms are ALWAYS named on an axis or label, never colour-only).
Null and control arms are grey or tinted so the eye goes to the mechanism and foundation-model arms.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from geynius_research.plotting import style

ARM_ORDER = ["C", "R", "M", "F", "F0", "P", "E", "E+M", "E+F0", "E+F"]
ARM_LABEL = {"C": "Clinical", "R": "RNA", "M": "Metabolic genes", "F": "Flux", "F0": "Flux (shuffled)",
             "P": "Pathways", "E": "Foundation model", "E+M": "FM + metabolic genes",
             "E+F0": "FM + shuffled flux", "E+F": "FM + flux"}
C = style.CATEGORICAL
ARM_COLOUR = {"C": C["sky"], "R": C["green"], "M": style.tint(C["green"], 0.55), "F": C["orange"],
              "F0": "#9E9E9E", "P": C["purple"], "E": C["blue"], "E+M": style.tint(C["blue"], 0.55),
              "E+F0": "#6E6E6E", "E+F": C["vermillion"]}
CONTRAST_LABEL = {"Q1": "Q1  FM + flux vs FM", "Q2a": "Q2a Flux vs metabolic genes",
                  "Q2b": "Q2b Flux vs shuffled flux"}


def _ok(*paths) -> bool:
    return all(Path(p).exists() for p in paths)


# ------------------------------------------------------------------------------- Fig 2
def fig2_performance(tables: Path, out: Path):
    perf_f = tables / "performance_by_cohort_arm.csv"
    pooled_f, per_f = tables / "primary_pooled.csv", tables / "primary_per_cohort.csv"
    if not _ok(perf_f, pooled_f, per_f):
        return None
    perf = pd.read_csv(perf_f, header=[0, 1], index_col=[0, 1, 2])
    mean = perf[("harrell_c", "mean")].rename("c").reset_index()
    mean.columns = ["cohort", "arm", "variant", "c"]
    mean = mean[mean.variant == "primary"]
    mat = mean.pivot(index="cohort", columns="arm", values="c").reindex(columns=[a for a in ARM_ORDER if a in mean.arm.unique()])
    mat = mat.loc[mat.mean(axis=1).sort_values(ascending=False).index]

    fig = plt.figure(figsize=(style.WIDTHS_MM["double"] * style.MM, 120 * style.MM))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.35, 1], wspace=0.95)
    ax = fig.add_subplot(gs[0])
    im = ax.imshow(mat.to_numpy(), aspect="auto", cmap=style.SEQUENTIAL, vmin=0.5, vmax=max(0.8, np.nanmax(mat.to_numpy())))
    ax.set_xticks(range(mat.shape[1]), [ARM_LABEL[a] for a in mat.columns], rotation=55, ha="right")
    ax.set_yticks(range(mat.shape[0]), mat.index)
    for (i, j), v in np.ndenumerate(mat.to_numpy()):
        if np.isfinite(v):
            ax.text(j, i, f"{v:.2f}", ha="center", va="center", fontsize=5,
                    color="white" if v < 0.62 else style.SEMANTIC["ink"])
    cb = fig.colorbar(im, ax=ax, orientation="horizontal", location="top", fraction=0.04, pad=0.03, aspect=40)
    cb.set_label("C-index (held-out folds)")
    cb.outline.set_linewidth(0.4)
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0)
    style.panel_label(ax, "a", x=-0.12, y=1.01)

    pooled, per = pd.read_csv(pooled_f), pd.read_csv(per_f)
    ax = fig.add_subplot(gs[1])
    names = list(pooled["name"])
    for k, nm in enumerate(names):
        row = pooled.iloc[k]
        pts = per[per["name"] == nm]
        y = len(names) - 1 - k
        ax.scatter(pts["mean"], y + np.random.default_rng(k).uniform(-0.18, 0.18, len(pts)), s=6,
                   color=ARM_COLOUR[row["a"]], alpha=0.55, lw=0, zorder=2)
        ax.plot([row["ci_low"], row["ci_high"]], [y, y], color=style.SEMANTIC["ink"], lw=1.2, zorder=3)
        ax.scatter([row["pooled"]], [y], marker="D", s=22, color=ARM_COLOUR[row["a"]],
                   edgecolor=style.SEMANTIC["ink"], lw=0.6, zorder=4)
        ax.text(1.02, y, f"{row['pooled']:+.3f}\nP(Holm) = {row['p_holm']:.2g}", transform=ax.get_yaxis_transform(),
                va="center", fontsize=5)
    ax.axvline(0, color=style.SEMANTIC["ink"], lw=0.6)
    for x in (-0.01, 0.01):
        ax.axvline(x, color=style.NEUTRAL["ns"], lw=0.6, ls=(0, (2, 2)))
    ax.set_yticks(range(len(names)), [CONTRAST_LABEL.get(n, n) for n in names][::-1])
    ax.set_xlabel("ΔC-index (random-effects pooled, 95% CI)")
    style.panel_label(ax, "b", x=-0.55, y=1.01)
    src = pd.concat([mean.assign(panel="a"),
                     per[["name", "cohort", "mean", "ci_low", "ci_high"]].assign(panel="b_per_cohort"),
                     pooled[["name", "pooled", "ci_low", "ci_high", "p_holm"]].assign(panel="b_pooled")],
                    ignore_index=True)
    return style.save(fig, "fig2_performance", out, data=src,
                      meta={"pooled": pooled.to_dict("records")})


# ------------------------------------------------------------------------------- Fig 3
def fig3_learning_curves(res: Path, tables: Path, out: Path):
    files = sorted((res / "learning_curve").glob("*.parquet"))
    if not files:
        return None
    lc = pd.concat([pd.read_parquet(f) for f in files], ignore_index=True)
    # per cohort/arm/size mean over folds and reps, then across-cohort mean and 95% CI
    g = lc.groupby(["cohort", "arm", "size"], as_index=False).agg(c=("harrell_c", "mean"), n=("n_train", "mean"))
    agg = g.groupby(["arm", "size"], as_index=False).agg(c=("c", "mean"), sd=("c", "std"), k=("c", "size"), n=("n", "median"))
    agg["se"] = agg["sd"] / np.sqrt(agg["k"])
    fig, axes = style.figure("double", 62, ncols=2, gridspec_kw={"wspace": 0.75})
    ax = axes[0]
    for arm in [a for a in ARM_ORDER if a in agg.arm.unique()]:
        d = agg[agg.arm == arm].sort_values("n")
        ax.plot(d["n"], d["c"], color=ARM_COLOUR[arm], marker="o", ms=3)
        ax.fill_between(d["n"], d["c"] - 1.96 * d["se"], d["c"] + 1.96 * d["se"], color=ARM_COLOUR[arm], alpha=0.15, lw=0)
        ax.text(d["n"].iloc[-1] * 1.08, d["c"].iloc[-1], ARM_LABEL[arm], fontsize=5, va="center")
    ax.set_xscale("log", base=2)
    ax.set_xlabel("Training patients (log scale)")
    ax.set_ylabel("C-index (mean over cohorts)")
    style.panel_label(ax, "a")
    ax = axes[1]
    w = g.pivot_table(index=["cohort", "size"], columns="arm", values="c")
    nmap = g.groupby(["cohort", "size"])["n"].mean()
    for a, b, col in [("F", "E", ARM_COLOUR["F"]), ("E+F", "E", ARM_COLOUR["E+F"]), ("F", "M", ARM_COLOUR["M"])]:
        if a in w and b in w:
            d = pd.DataFrame({"dc": w[a] - w[b], "n": nmap}).dropna()
            s = d.groupby(d["n"].round(-1)).agg(m=("dc", "mean"), se=("dc", "sem"))
            ax.errorbar(s.index, s["m"], yerr=1.96 * s["se"], color=col, marker="o", ms=3, capsize=1.5, lw=1)
            ax.text(s.index[-1] * 1.08, s["m"].iloc[-1], f"{ARM_LABEL[a]} − {ARM_LABEL[b]}", fontsize=5, va="center")
    ax.axhline(0, color=style.SEMANTIC["ink"], lw=0.6)
    ax.set_xscale("log", base=2)
    ax.set_xlabel("Training patients (log scale)")
    ax.set_ylabel("ΔC-index")
    style.panel_label(ax, "b")
    slopes = tables / "learning_curve_slopes.csv"
    meta = {"slopes": pd.read_csv(slopes).to_dict("records")} if slopes.exists() else {}
    return style.save(fig, "fig3_learning_curves", out, data=agg, meta=meta)


# ------------------------------------------------------------------------------- Fig 4
def fig4_external(res: Path, out: Path):
    files = sorted((res / "external").glob("*.parquet"))
    if not files:
        return None
    ex = pd.concat([pd.read_parquet(f) for f in files], ignore_index=True)
    ex["variant_group"] = ex["variant"].str.replace(r"flux0_s\d+", "primary", regex=True)
    ex = ex.groupby(["ext_cohort", "arm", "variant_group"], as_index=False)[["harrell_c", "calibration_slope", "n_test", "events_test"]].mean()
    prim = ex[ex.variant_group == "primary"]
    cohorts = sorted(prim.ext_cohort.unique())
    arms = [a for a in ARM_ORDER if a in prim.arm.unique()]
    fig, axes = style.figure("double", 70, ncols=2, gridspec_kw={"wspace": 0.4, "width_ratios": [1.5, 1]})
    ax = axes[0]
    for j, arm in enumerate(arms):
        d = prim[prim.arm == arm].set_index("ext_cohort").reindex(cohorts)
        x = np.arange(len(cohorts)) + (j - (len(arms) - 1) / 2) * 0.07
        ax.scatter(x, d["harrell_c"], s=10, color=ARM_COLOUR[arm], label=ARM_LABEL[arm], lw=0.3,
                   edgecolor="white", zorder=3)
    ax.axhline(0.5, color=style.NEUTRAL["ns"], lw=0.6, ls=(0, (2, 2)))
    lab = prim.groupby("ext_cohort")[["n_test", "events_test"]].first().reindex(cohorts)
    ax.set_xticks(range(len(cohorts)), [f"{c}\nn={int(r.n_test)}, ev={int(r.events_test)}" for c, r in lab.iterrows()],
                  rotation=0, fontsize=5)
    ax.set_ylabel("External C-index")
    ax.legend(ncol=2, loc="upper left", bbox_to_anchor=(0, 1.32), fontsize=5, handletextpad=0.2, columnspacing=0.8)
    style.panel_label(ax, "a", y=1.33)
    ax = axes[1]
    for j, arm in enumerate(arms):
        d = prim[prim.arm == arm]
        ax.scatter(d["calibration_slope"], np.full(len(d), j) + np.random.default_rng(j).uniform(-0.15, 0.15, len(d)),
                   s=8, color=ARM_COLOUR[arm], lw=0)
    ax.axvline(1, color=style.SEMANTIC["ink"], lw=0.6)
    ax.set_yticks(range(len(arms)), [ARM_LABEL[a] for a in arms])
    ax.set_xlabel("Calibration slope (ideal = 1)")
    style.panel_label(ax, "b", x=-0.6, y=1.33)
    return style.save(fig, "fig4_external", out, data=ex)


# ------------------------------------------------------------------------------- Fig 5
def fig5_mechanism(res: Path, tables: Path, out: Path):
    from geynius_research.analysis.summarise import load_cv
    if not (res / "cv" / "coxnet").exists():
        return None
    df = load_cv(res)
    fig, axes = style.figure("double", 62, ncols=2, gridspec_kw={"wspace": 0.35})
    for ax, variant, letter, title in [(axes[0], "primary", "a", "Primary (PCA 50)"),
                                       (axes[1], "nopca", "b", "Sensitivity: no PCA (A1)")]:
        d = df[df.variant_group == variant]
        w = d.groupby(["cohort", "arm"]).harrell_c.mean().unstack()
        arms = [a for a in ["M", "F0", "F"] if a in w]
        if not arms:
            ax.set_visible(False)
            continue
        for _, row in w[arms].iterrows():
            ax.plot(range(len(arms)), row.to_numpy(), color=style.NEUTRAL["ns"], lw=0.6, zorder=1)
        for j, a in enumerate(arms):
            ax.scatter(np.full(len(w), j), w[a], s=10, color=ARM_COLOUR[a], zorder=2, lw=0)
            ax.plot([j - 0.22, j + 0.22], [w[a].median()] * 2, color=style.SEMANTIC["ink"], lw=1.2, zorder=3)
        ax.set_xticks(range(len(arms)), [ARM_LABEL[a] for a in arms])
        ax.set_ylabel("C-index per cohort")
        ax.set_title(title, loc="left")
        style.panel_label(ax, letter)
    src = df[df.arm.isin(["M", "F0", "F"])].groupby(["variant_group", "cohort", "arm"]).harrell_c.mean().reset_index()
    return style.save(fig, "fig5_mechanism_controls", out, data=src)


# ------------------------------------------------------------------------------- Fig 6
def fig6_validation(res: Path, out: Path):
    v = res / "validation"
    rho_f, auc_f = v / "q5a_rho_per_metabolite.csv", v / "q5b_auroc_per_line.csv"
    if not (rho_f.exists() or auc_f.exists()):
        return None
    fig, axes = style.figure("double", 62, ncols=2, gridspec_kw={"wspace": 0.35})
    srcs = []
    if rho_f.exists():
        rho = pd.read_csv(rho_f, index_col=0)
        cols = [c for c in ["noexpr", "M", "F0", "F"] if c in rho]
        names = {"noexpr": "No expression\n(pFBA)", "M": "Metabolic\ngenes", "F0": "Shuffled\nflux", "F": "Flux"}
        colours = {"noexpr": "#BDBDBD", "M": ARM_COLOUR["M"], "F0": ARM_COLOUR["F0"], "F": ARM_COLOUR["F"]}
        ax = axes[0]
        bp = ax.boxplot([rho[c].dropna() for c in cols], widths=0.5, patch_artist=True, showfliers=False,
                        medianprops={"color": style.SEMANTIC["ink"]})
        for b, c in zip(bp["boxes"], cols):
            b.set_facecolor(style.tint(colours[c], 0.35)) if c != "noexpr" else b.set_facecolor("#EEEEEE")
            b.set_edgecolor(colours[c])
        for j, c in enumerate(cols, 1):
            ax.scatter(np.full(len(rho), j) + np.random.default_rng(j).uniform(-0.15, 0.15, len(rho)), rho[c],
                       s=3, color=colours[c], lw=0)
        ax.axhline(0, color=style.SEMANTIC["ink"], lw=0.6)
        ax.set_xticks(range(1, len(cols) + 1), [names[c] for c in cols])
        ax.set_ylabel("Spearman ρ, predicted vs measured\n(per metabolite, across cell lines)")
        style.panel_label(ax, "a")
        srcs.append(rho.reset_index().melt(id_vars="metabolite", var_name="method", value_name="rho").assign(panel="a"))
    if auc_f.exists():
        auc = pd.read_csv(auc_f)
        cols = [c for c in ["auroc_noexpr", "auroc_F0", "auroc_F"] if c in auc]
        names = {"auroc_noexpr": "Generic model", "auroc_F0": "Shuffled", "auroc_F": "Line-specific flux"}
        ax = axes[1]
        for _, r in auc[cols].iterrows():
            ax.plot(range(len(cols)), r.to_numpy(), color=style.NEUTRAL["ns"], lw=0.5)
        for j, c in enumerate(cols):
            colr = {"auroc_noexpr": "#BDBDBD", "auroc_F0": ARM_COLOUR["F0"], "auroc_F": ARM_COLOUR["F"]}[c]
            ax.scatter(np.full(len(auc), j), auc[c], s=8, color=colr, lw=0, zorder=2)
            ax.plot([j - 0.22, j + 0.22], [auc[c].median()] * 2, color=style.SEMANTIC["ink"], lw=1.2, zorder=3)
        ax.axhline(0.5, color=style.NEUTRAL["ns"], lw=0.6, ls=(0, (2, 2)))
        ax.set_xticks(range(len(cols)), [names[c] for c in cols])
        ax.set_ylabel("AUROC vs DepMap essentiality\n(per cell line)")
        style.panel_label(ax, "b")
        srcs.append(auc.melt(id_vars="line", var_name="method", value_name="auroc").assign(panel="b"))
    return style.save(fig, "fig6_flux_validation", out, data=pd.concat(srcs, ignore_index=True))


def make_all(res: str | Path, out: str | Path, journal: str = "nature"):
    style.apply(journal)
    res, out = Path(res), Path(out)
    tables = res / "tables"
    made = [fig2_performance(tables, out), fig3_learning_curves(res, tables, out), fig4_external(res, out),
            fig5_mechanism(res, tables, out), fig6_validation(res, out)]
    plt.close("all")
    return [m for m in made if m is not None]
