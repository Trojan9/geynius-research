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
        ax.text(1.02, y, f"ΔC {row['pooled']:+.4f}\nP(Holm) = {row['p_holm']:.2g}", transform=ax.get_yaxis_transform(),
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
def _spread_labels(ys, min_gap):
    """Nudge label y-positions apart (keeps order) so direct labels never overlap."""
    order = np.argsort(ys)
    out = np.asarray(ys, float).copy()
    for i in range(1, len(order)):
        prev, cur = order[i - 1], order[i]
        if out[cur] - out[prev] < min_gap:
            out[cur] = out[prev] + min_gap
    return out


def fig3_learning_curves(res: Path, tables: Path, out: Path):
    files = sorted((res / "learning_curve").glob("*.parquet"))
    if not files:
        return None
    lc = pd.concat([pd.read_parquet(f) for f in files], ignore_index=True)
    lc = lc[lc["size"].astype(str) != "all"].copy()
    lc["size"] = lc["size"].astype(int)
    # Per cohort/arm/size: mean over folds and subsamples. A cohort counts at a nominal size only if it
    # actually reached it (small cohorts cannot provide 400 training patients).
    g = lc.groupby(["cohort", "arm", "size"], as_index=False).agg(c=("harrell_c", "mean"), n=("n_train", "mean"))
    g = g[g["n"] >= 0.9 * g["size"]]
    agg = g.groupby(["arm", "size"], as_index=False).agg(c=("c", "mean"), sd=("c", "std"), k=("cohort", "nunique"))
    agg["se"] = agg["sd"] / np.sqrt(agg["k"])
    sizes = sorted(agg["size"].unique())
    fig, axes = style.figure("double", 62, ncols=2, gridspec_kw={"wspace": 0.75})
    ax = axes[0]
    arms = [a for a in ARM_ORDER if a in agg.arm.unique()]
    ends = []
    for j, arm in enumerate(arms):
        d = agg[agg.arm == arm].sort_values("size")
        xo = d["size"] * (1 + (j - (len(arms) - 1) / 2) * 0.025)  # small dodge so error bars do not stack
        ax.errorbar(xo, d["c"], yerr=1.96 * d["se"], color=ARM_COLOUR[arm], marker="o", ms=2.5, lw=1,
                    capsize=1, elinewidth=0.6)
        ends.append((arm, d["size"].iloc[-1], d["c"].iloc[-1]))
    span = agg["c"].max() - agg["c"].min()
    ly = _spread_labels([e[2] for e in ends], 0.075 * span)
    for (arm, x, _), y in zip(ends, ly):
        ax.text(x * 1.25, y, ARM_LABEL[arm], fontsize=5, va="center", color=style.NEUTRAL["ink"])
    ax.set_xscale("log", base=2)
    ax.set_xticks(sizes, [str(s_) for s_ in sizes])
    ax.set_xlabel("Training patients")
    ax.set_ylabel("C-index (mean over cohorts, 95% CI)")
    style.panel_label(ax, "a")
    ax = axes[1]
    w = g.pivot_table(index=["cohort", "size"], columns="arm", values="c")
    ends = []
    for a_, b_, col in [("F", "E", ARM_COLOUR["F"]), ("E+F", "E", ARM_COLOUR["E+F"]), ("F", "M", ARM_COLOUR["M"])]:
        if a_ in w and b_ in w:
            d = (w[a_] - w[b_]).dropna().rename("dc").reset_index()
            s_ = d.groupby("size").agg(m=("dc", "mean"), se=("dc", "sem"), k=("cohort", "nunique"))
            ax.errorbar(s_.index, s_["m"], yerr=1.96 * s_["se"], color=col, marker="o", ms=2.5, capsize=1,
                        lw=1, elinewidth=0.6)
            ends.append((f"{ARM_LABEL[a_]} − {ARM_LABEL[b_]}", s_.index[-1], s_["m"].iloc[-1]))
            kk = s_["k"]
    ly = _spread_labels([e[2] for e in ends], 0.006)
    for (lab, x, _), y in zip(ends, ly):
        ax.text(x * 1.25, y, lab, fontsize=5, va="center", color=style.NEUTRAL["ink"])
    ax.axhline(0, color=style.SEMANTIC["ink"], lw=0.6)
    ax.set_xscale("log", base=2)
    ax.set_xticks(sizes, [f"{s_}\n(k={int(kk.get(s_, 0))})" for s_ in sizes])
    ax.set_xlabel("Training patients (k = cohorts)")
    ax.set_ylabel("ΔC-index (95% CI)")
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
    short = lambda c: c.replace("CPTAC-", "")  # noqa: E731
    ax.set_xticks(range(len(cohorts)), [f"{short(c)}\n{int(r.n_test)} / {int(r.events_test)}" for c, r in lab.iterrows()],
                  rotation=0, fontsize=5)
    ax.set_xlabel("External cohort (CPTAC unless stated): patients / deaths", fontsize=5.5)
    ax.set_ylabel("External C-index")
    ax.legend(ncol=2, loc="upper left", bbox_to_anchor=(0, 1.32), fontsize=5, handletextpad=0.2, columnspacing=0.8)
    style.panel_label(ax, "a", y=1.33)
    ax = axes[1]
    lo, hi = -1.0, 6.0  # display window; slopes outside it are drawn at the edge as open markers and counted
    n_out = 0
    for j, arm in enumerate(arms):
        d = prim[prim.arm == arm]
        v = d["calibration_slope"].to_numpy()
        yj = np.full(len(d), j) + np.random.default_rng(j).uniform(-0.15, 0.15, len(d))
        inside = (v >= lo) & (v <= hi)
        n_out += int((~inside & np.isfinite(v)).sum())
        ax.scatter(v[inside], yj[inside], s=8, color=ARM_COLOUR[arm], lw=0)
        ax.scatter(np.clip(v[~inside], lo, hi), yj[~inside], s=10, facecolor="white", edgecolor=ARM_COLOUR[arm], lw=0.6)
    ax.set_xlim(lo - 0.2, hi + 0.2)
    if n_out:
        ax.text(1.0, 1.02, f"open markers: {n_out} slopes outside [{lo:g}, {hi:g}], shown at the edge",
                transform=ax.transAxes, ha="right", va="bottom", fontsize=4.5, color=style.NEUTRAL["pill"])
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
        cols = [c for c in ["auroc_F0", "auroc_noexpr", "auroc_F"] if c in auc]  # null -> generic -> line-specific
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


def _study_counts(data: Path) -> dict:
    """Sample counts for the overview figure, read from the processed data (never typed by hand)."""
    n = {}
    try:
        clin = pd.read_parquet(data / "processed" / "tcga_clinical.parquet")
        n["tcga"] = len(clin)
        n["tcga_cohorts"] = clin["cohort"].nunique()
    except Exception:  # noqa: BLE001
        pass
    for ds in ["cptac", "metabric", "ccle"]:
        f = data / "features" / ds / "emb.parquet"
        if f.exists():
            n[ds] = len(pd.read_parquet(f, columns=[]))
    return n


def fig1_overview(data: Path, out: Path):
    """Study overview: data -> feature arms -> models -> questions (reference-paper recipe: left-to-right
    flow, modality colours shared with every other figure, rounded tiles, one arrow style)."""
    from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
    n = _study_counts(data)
    fmt = lambda k, unit="": f"n = {n[k]:,}{unit}" if k in n else ""  # noqa: E731
    fig, ax = style.figure("double", 78)
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 60)
    ax.axis("off")
    ink, tile = style.NEUTRAL["ink"], style.NEUTRAL["tile"]

    def box(x, y, w, h, title, sub="", colour=None, fs=6):
        ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.4,rounding_size=1.2",
                                    fc=style.tint(colour, 0.85) if colour else tile,
                                    ec=colour or style.NEUTRAL["ns"], lw=0.8))
        if not sub:
            ax.text(x + w / 2, y + h / 2, title, ha="center", va="center", fontsize=fs, fontweight="bold",
                    color=ink)
            return
        # Centre the title + subtitle block vertically, whatever the number of subtitle lines.
        n_sub = sub.count("\n") + 1
        block = 2.3 + 1.9 * n_sub
        top = y + h / 2 + block / 2
        ax.text(x + w / 2, top, title, ha="center", va="top", fontsize=fs, fontweight="bold", color=ink)
        ax.text(x + w / 2, top - 2.4, sub, ha="center", va="top", fontsize=5, color=ink, linespacing=1.1)

    def arrow(x0, y0, x1, y1):
        ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle="-|>", mutation_scale=6,
                                     lw=0.7, color=style.NEUTRAL["pill"]))

    heads = [(2, "Data"), (27, "Features (arms)"), (55, "Model"), (77, "Questions")]
    for x, h in heads:
        ax.text(x, 59.5, h, fontsize=7, fontweight="bold", color=ink, va="top")

    M = style.MODALITY
    tcga_sub = f"{n.get('tcga_cohorts', '')} cancer types, {fmt('tcga')}".strip(", ")
    box(1, 43, 21, 9, "TCGA (development)", tcga_sub, M["rna"])
    ext = "; ".join(f"{lab} {fmt(k)}" for lab, k in [("CPTAC", "cptac"), ("METABRIC", "metabric")] if fmt(k))
    box(1, 31, 21, 8, "External test", ext, M["clinical"])
    box(1, 19, 21, 8, "CCLE + DepMap", "metabolomics, CRISPR " + fmt('ccle'), M["protein_metabolite"])

    arms = [("Clinical (C)", M["clinical"]), ("RNA (R) · pathways (P)", M["rna"]),
            ("Foundation model (E)", M["dna"]), ("Metabolic genes (M)", style.tint(M["rna"], 0.4)),
            ("Flux: E-Flux + pFBA (F)", M["protein_metabolite"]), ("Shuffled-GPR flux (F0)", "#9E9E9E")]
    for i, (lab, col) in enumerate(arms):
        box(26, 50 - i * 7.2, 24, 5.4, lab, colour=col, fs=5.5)
    for y in (47.5, 35):
        arrow(22.6, y, 25.4, y)
    ax.text(38, 4.5, "Human-GEM v2.1.1 · BulkFormer (no TCGA pretraining)\nall arms share patients and splits",
            ha="center", fontsize=5, color=ink)

    box(54, 33, 19, 15, "Elastic-net Cox", "5×5 repeated CV\nnested tuning\nPCA within folds", M["model_output"])
    for i in range(6):
        arrow(50.6, 52.7 - i * 7.2, 53.6, 41)

    qs = [("Q1", "Does flux add to the FM?"), ("Q2", "Is the network needed?\n(F vs M, F vs F0)"),
          ("Q3", "Small cohorts\n(learning curves)"), ("Q4", "External validation"),
          ("Q5", "Fluxes vs measured\nmetabolism"), ("Q6", "Which subsystems\ndrive risk?")]
    for i, (q, t) in enumerate(qs):
        y = 48.5 - i * 8.0
        box(77, y, 21, 7.2, q, t, M["model_output"] if q in ("Q1", "Q2") else None, fs=6)
        arrow(73.6, 40.5, 76.4, y + 3.6)
    style.panel_label(ax, "a", x=0.0, y=1.0)
    return style.save(fig, "fig1_study_overview", out, data=pd.DataFrame([n]),
                      meta={"counts_source": "data/processed and data/features"})


def make_all(res: str | Path, out: str | Path, journal: str = "nature"):
    style.apply(journal)
    res, out = Path(res), Path(out)
    tables = res / "tables"
    import os
    data = Path(os.environ.get("GEYNIUS_DATA", "data"))
    made = [fig1_overview(data, out), fig2_performance(tables, out), fig3_learning_curves(res, tables, out),
            fig4_external(res, out),
            fig5_mechanism(res, tables, out), fig6_validation(res, out)]
    plt.close("all")
    return [m for m in made if m is not None]
