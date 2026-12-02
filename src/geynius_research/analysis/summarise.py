"""Pre-specified inferential analysis (protocol §8). Turns per-fold CV results into paper tables.

Primary family (Holm, 3 tests):
  Q1   E+F  vs E      (does mechanism add to the foundation model?)
  Q2a  F    vs M      (network vs metabolic genes alone)
  Q2b  F    vs F0     (real vs shuffled-GPR network; F0 metrics averaged over shuffles per fold)
Secondary family (BH): every other arm contrast, per-cohort tests, sensitivity variants.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.formula.api as smf

from geynius_research.evaluation import stats

PRIMARY = [("Q1", "E+F", "E"), ("Q2a", "F", "M"), ("Q2b", "F", "F0")]
SECONDARY = [("C+R vs C", "R", "C"), ("F vs C", "F", "C"), ("E vs C", "E", "C"), ("F vs E", "F", "E"),
             ("F vs R", "F", "R"), ("E vs R", "E", "R"), ("F vs P", "F", "P"), ("E+M vs E", "E+M", "E"),
             ("E+F vs E+F0", "E+F", "E+F0"), ("E+F vs E+M", "E+F", "E+M")]


def load_cv(results_dir: str | Path, model: str = "coxnet") -> pd.DataFrame:
    files = sorted((Path(results_dir) / "cv" / model).glob("*.parquet"))
    df = pd.concat([pd.read_parquet(f) for f in files], ignore_index=True)
    # Collapse shuffled-GPR variants to one per fold (protocol §4: averaged over shuffles).
    # nopca_flux0_sK -> nopca, clinunpen_flux0_sK -> clinunpen (amendment A8), flux0_sK -> primary
    df["variant_group"] = df["variant"].str.replace(r"^(?:(nopca|clinunpen)_)?flux0_s\d+$",
                                                    lambda m: m.group(1) or "primary", regex=True)
    keys = ["dataset", "cohort", "arm", "variant_group", "model", "repeat", "fold"]
    num = ["harrell_c", "uno_c", "ibs", "n_train", "n_test", "events_test"]
    return df.groupby(keys, as_index=False)[num].mean()


def _cohort_delta(df, cohort, a, b, variant="primary", metric="harrell_c"):
    sub = df[(df.cohort == cohort) & (df.variant_group == variant)]
    w = sub.pivot_table(index=["repeat", "fold"], columns="arm", values=metric)
    if a not in w or b not in w:
        return None
    d = (w[a] - w[b]).dropna()
    n_train = sub["n_train"].mean()
    n_test = sub["n_test"].mean()
    r = stats.corrected_resampled_ttest(d.to_numpy(), n_train=n_train, n_test=n_test)
    out = {"cohort": cohort, "contrast": f"{a} vs {b}", "a": a, "b": b, "variant": variant, "metric": metric,
           **r.as_dict(), "c_a": w[a].mean(), "c_b": w[b].mean()}
    out["p_tost"] = stats.tost_equivalence(r.mean, r.se, r.df, 0.01) if r.se > 0 else np.nan
    return out


def contrast_table(df: pd.DataFrame, contrasts, variant="primary", metric="harrell_c"):
    per_cohort, pooled = [], []
    for name, a, b in contrasts:
        rows = [x for c in sorted(df.cohort.unique()) if (x := _cohort_delta(df, c, a, b, variant, metric))]
        if not rows:
            continue
        t = pd.DataFrame(rows).assign(name=name)
        per_cohort.append(t)
        m = stats.random_effects_meta(t["mean"], t["se"])
        from scipy.stats import wilcoxon
        try:
            w_p = wilcoxon(t["mean"]).pvalue if len(t) >= 5 else np.nan
        except ValueError:
            w_p = np.nan
        pooled.append({"name": name, "a": a, "b": b, "variant": variant, "metric": metric, **m.as_dict(),
                       "wilcoxon_p": w_p, "n_cohorts_a_better": int((t["mean"] > 0).sum())})
    return (pd.concat(per_cohort, ignore_index=True) if per_cohort else pd.DataFrame(),
            pd.DataFrame(pooled))


def primary_analysis(df: pd.DataFrame):
    per, pooled = contrast_table(df, PRIMARY)
    pooled["p_holm"] = stats.holm(pooled["p"].to_numpy())
    pooled["family"] = "primary"
    per["p_bh"] = stats.bh(per["p"].to_numpy())
    return per, pooled


def _with_reference(df: pd.DataFrame, variant: str) -> pd.DataFrame:
    """A sensitivity variant exists only for some arms (e.g. flux_lin only for F-containing arms).
    Arms without that variant use their primary results, so every contrast stays defined."""
    if variant == "primary":
        return df
    v = df[df.variant_group == variant]
    ref = df[(df.variant_group == "primary") & ~df.arm.isin(v.arm.unique())]
    return pd.concat([v, ref.assign(variant_group=variant)], ignore_index=True)


def secondary_analysis(df: pd.DataFrame):
    outs_per, outs_pool = [], []
    for variant in sorted(df.variant_group.unique()):
        cons = SECONDARY + (PRIMARY if variant != "primary" else [])
        dv = _with_reference(df, variant)
        for metric in ["harrell_c", "uno_c"]:
            per, pooled = contrast_table(dv, cons, variant, metric)
            outs_per.append(per)
            outs_pool.append(pooled)
    per = pd.concat(outs_per, ignore_index=True)
    pooled = pd.concat(outs_pool, ignore_index=True)
    # BH within each family: one family per specification (variant) and metric (protocol §8, amendment A8).
    pooled["p_bh"] = pooled.groupby(["variant", "metric"])["p"].transform(lambda p: stats.bh(p.to_numpy()))
    pooled["family"] = "secondary"
    if len(per):
        per["p_bh"] = per.groupby(["variant", "metric"])["p"].transform(lambda p: stats.bh(p.to_numpy()))
    return per, pooled


def learning_curve_analysis(results_dir: str | Path):
    """Q3: mixed model dC(F vs E) ~ log2(n_train) + (1|cohort); pre-specified test is a negative slope."""
    files = sorted((Path(results_dir) / "learning_curve").glob("*.parquet"))
    lc = pd.concat([pd.read_parquet(f) for f in files], ignore_index=True)
    agg = lc.groupby(["cohort", "arm", "size", "rep", "fold"], as_index=False).agg(c=("harrell_c", "mean"),
                                                                                 n=("n_train", "mean"))
    out = {}
    for a, b in [("F", "E"), ("E+F", "E"), ("F", "M"), ("F", "F0")]:
        w = agg.pivot_table(index=["cohort", "size", "rep", "fold"], columns="arm", values=["c", "n"])
        if ("c", a) not in w or ("c", b) not in w:
            continue
        d = pd.DataFrame({"dC": w[("c", a)] - w[("c", b)], "log2n": np.log2(w[("n", a)])}).dropna().reset_index()
        fit = smf.mixedlm("dC ~ log2n", d, groups=d["cohort"]).fit(reml=True)
        slope, p_two = fit.params["log2n"], fit.pvalues["log2n"]
        p_one = p_two / 2 if slope < 0 else 1 - p_two / 2
        out[f"{a} vs {b}"] = {"slope": slope, "ci_low": fit.conf_int().loc["log2n", 0],
                              "ci_high": fit.conf_int().loc["log2n", 1], "p_one_sided_negative": p_one}
    res = pd.DataFrame(out).T
    if len(res):
        res["p_bh"] = stats.bh(res["p_one_sided_negative"].to_numpy())
    return lc, res


def external_analysis(results_dir: str | Path):
    """Q4 (secondary, descriptive): is the internal Q1/Q2 direction reproduced in each external cohort?

    Each external cohort gets one prediction per arm (no resampling), so there is no per-cohort SE and
    no pooled test; we report per-cohort C, the contrast differences, and how many cohorts agree in sign
    with the internal pooled estimate. Harmonised (A5, primary) and unharmonised results are both given.
    """
    files = sorted((Path(results_dir) / "external").glob("*.parquet"))
    if not files:
        return ()
    ex = pd.concat([pd.read_parquet(f) for f in files], ignore_index=True)
    ex["harmonised"] = ~ex["variant"].str.endswith("_noharm")
    # shuffled-GPR repeats are averaged per external cohort, as in the internal analysis
    ex = ex.groupby(["ext_cohort", "arm", "harmonised"], as_index=False)[
        ["harrell_c", "calibration_slope", "n_test", "events_test"]].mean()
    rows = []
    for name, a, b in PRIMARY + [("E vs C", "E", "C"), ("F vs C", "F", "C"), ("F vs E", "F", "E")]:
        for h, d in ex.groupby("harmonised"):
            w = d.pivot(index="ext_cohort", columns="arm", values="harrell_c")
            if a not in w or b not in w:
                continue
            for cohort, dc in (w[a] - w[b]).dropna().items():
                rows.append({"contrast": name, "a": a, "b": b, "harmonised": h, "ext_cohort": cohort, "delta_c": dc})
    per = pd.DataFrame(rows)
    summ = (per.groupby(["contrast", "harmonised"])["delta_c"]
               .agg(n="size", median="median", mean="mean", n_positive=lambda v: int((v > 0).sum()),
                    n_abs_below_001=lambda v: int((v.abs() < 0.01).sum()))
               .reset_index())
    return ex, per.merge(summ, on=["contrast", "harmonised"], how="left"), summ


def write_all(results_dir: str | Path, out_dir: str | Path):
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    df = load_cv(results_dir)
    per, pooled = primary_analysis(df)
    per.to_csv(out / "primary_per_cohort.csv", index=False)
    pooled.to_csv(out / "primary_pooled.csv", index=False)
    sper, spool = secondary_analysis(df)
    sper.to_csv(out / "secondary_per_cohort.csv", index=False)
    spool.to_csv(out / "secondary_pooled.csv", index=False)
    df.groupby(["cohort", "arm", "variant_group"])[["harrell_c", "uno_c", "ibs"]].agg(["mean", "std"]).to_csv(
        out / "performance_by_cohort_arm.csv")
    ext = external_analysis(results_dir)
    if len(ext) == 3:
        ext[0].to_csv(out / "external_c_by_cohort_arm.csv", index=False)
        ext[1].to_csv(out / "external_contrasts_per_cohort.csv", index=False)
        ext[2].to_csv(out / "external_contrasts_summary.csv", index=False)
    if (Path(results_dir) / "learning_curve").exists():
        _, lcr = learning_curve_analysis(results_dir)
        lcr.to_csv(out / "learning_curve_slopes.csv")
    return pooled
