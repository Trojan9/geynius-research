"""Interpretability (protocol §9, Q6): which metabolic subsystems drive flux-based risk?

For the elastic-net Cox model the whole pipeline (median impute -> standardise -> PCA -> standardise
-> linear predictor) is affine in the input features, so the risk score is exactly
    risk(x) = sum_j w_j * x_j + const
and the exact SHAP value of feature j for patient i is w_j * (x_ij - mean_j) (linear SHAP with an
independent-feature background equal to the training data). We recover w by pushing the identity
matrix through the fitted transformers, so no sampling approximation is involved.

Per cohort and arm (F, E+F) the model is refit on all patients of the shared patient set with the
same inner-CV tuning as the main analysis. Reactions are ranked by mean |SHAP|; the top fraction is
tested for subsystem over-representation against all non-blocked reactions (hypergeometric, BH).
Subsystems significant (q < 0.05) in >= 3 cohorts are reported (pre-specified).
"""
from __future__ import annotations

import logging
from pathlib import Path

import numpy as np
import pandas as pd
import yaml
from scipy.stats import hypergeom

from geynius_research.evaluation import models, runner, stats

log = logging.getLogger("geynius.interpret")
TOP_FRACTION = 0.05      # top 5% of reactions by mean |SHAP| form the "driver" set
MIN_COHORTS = 3          # protocol §9


def subsystem_map(model) -> pd.Series:
    """Reaction id -> subsystem name for a COBRA model (SBML groups or reaction.subsystem)."""
    rx2sub = {}
    for g in getattr(model, "groups", []):
        for m in g.members:
            rx2sub.setdefault(m.id, g.name)
    for r in model.reactions:
        if r.id not in rx2sub and getattr(r, "subsystem", ""):
            rx2sub[r.id] = r.subsystem
    return pd.Series(rx2sub, name="subsystem")


def effective_weights(pipe, X: pd.DataFrame, batch: int = 512) -> pd.Series:
    """Exact per-input-feature coefficients of a fitted coxnet Pipeline (pre -> cox).

    The fitted pipeline's risk score is affine in x for finite inputs (imputation only touches NaNs;
    scaling, PCA and the Cox linear predictor are linear), so w_j = f(x0 + e_j) - f(x0) at any finite
    base point x0. Uses the pipeline's own predict(), so no model internals are read. Columns are
    probed in batches to bound memory (E+F has ~9k inputs)."""
    cols = list(X.columns)
    x0 = X.median().fillna(0.0).to_numpy(float)
    f0 = float(pipe.predict(pd.DataFrame(x0[None, :], columns=cols))[0])
    w = np.empty(len(cols))
    for s in range(0, len(cols), batch):
        e = min(s + batch, len(cols))
        probe = np.repeat(x0[None, :], e - s, axis=0)
        probe[np.arange(e - s), np.arange(s, e)] += 1.0
        w[s:e] = pipe.predict(pd.DataFrame(probe, columns=cols)) - f0
    return pd.Series(w, index=cols)


def shap_values(pipe, X: pd.DataFrame) -> pd.DataFrame:
    """Exact linear SHAP values (patients x features) on the training data X.
    NaNs are scored at the median, matching the pipeline's median imputation."""
    w = effective_weights(pipe, X)
    Xf = X.fillna(X.median())
    return (Xf - Xf.mean()) * w


def cohort_shap(dataset: str, cohort: str, arm: str, cfg: dict) -> pd.Series:
    """Mean |SHAP| per flux reaction for one cohort/arm, model refit on all shared patients."""
    blocks = set(models.ARMS[arm]) - {"flux0"}
    X, y = runner.load_cohort(dataset, cohort, blocks)
    keep = X.index.isin(runner.common_ids(dataset, X.index))   # same patient set as the main CV
    X, y = models.select_columns(X[keep], arm), y[keep]
    pipe = models.coxnet_model(arm, cfg, seed=0)
    pipe.fit(X, y)
    sv = shap_values(pipe, X)
    flux_cols = [c for c in sv.columns if c.startswith("flux__")]
    active = X[flux_cols].std() > 1e-12            # non-blocked: the reaction varies across patients
    flux_cols = [c for c in flux_cols if active[c]]
    return sv[flux_cols].abs().mean().rename(lambda c: c.split("__", 1)[1])


def enrichment(mean_abs: pd.Series, rx2sub: pd.Series, top_fraction: float = TOP_FRACTION) -> pd.DataFrame:
    """Hypergeometric over-representation of subsystems among the top reactions.
    Background: reactions present in the flux block (non-blocked: non-constant across patients)."""
    bg = mean_abs.index.intersection(rx2sub.index)
    s = mean_abs.loc[bg].sort_values(ascending=False)
    k_top = max(1, int(round(top_fraction * len(s))))
    top = set(s.index[:k_top])
    sub = rx2sub.loc[bg]
    rows = []
    N, n = len(bg), k_top
    for name, rxs in sub.groupby(sub).groups.items():
        K = len(rxs)
        k = len(top.intersection(rxs))
        p = hypergeom.sf(k - 1, N, K, n) if k > 0 else 1.0
        rows.append({"subsystem": name, "k_top": k, "size": K, "expected": K * n / N,
                     "fold": (k / (K * n / N)) if K else np.nan, "p": p,
                     "shap_share": float(s.loc[list(rxs)].sum() / s.sum())})
    out = pd.DataFrame(rows)
    out["q"] = stats.bh(out["p"].to_numpy())
    return out.sort_values("p")


def run_q6(model, dataset: str = "tcga", cohorts=None, arms=("F", "E+F"),
           cfg_path: str = "configs/models.yaml", out_dir: str | Path | None = None, progress=None) -> pd.DataFrame:
    """Per-cohort SHAP + enrichment, checkpointed per (cohort, arm); returns the cross-cohort summary."""
    cfg = yaml.safe_load(open(cfg_path))
    _, res = runner.paths()
    out = Path(out_dir) if out_dir else res / "interpret"
    out.mkdir(parents=True, exist_ok=True)
    rx2sub = subsystem_map(model)
    clin = runner._clinical(dataset)
    cohorts = cohorts or sorted(clin["cohort"].unique())
    for i, c in enumerate(cohorts):
        for arm in arms:
            tag = f"{c}_{arm.replace('+', 'p')}"
            f_shap, f_enr = out / f"shap_{tag}.parquet", out / f"enrich_{tag}.csv"
            if f_enr.exists():
                continue
            try:
                ma = cohort_shap(dataset, c, arm, cfg)
            except Exception as e:  # noqa: BLE001 - one cohort must not stop the rest; logged
                log.error("Q6 %s %s failed: %r", c, arm, e)
                continue
            ma.to_frame("mean_abs_shap").to_parquet(f_shap)
            enrichment(ma, rx2sub).assign(cohort=c, arm=arm).to_csv(f_enr, index=False)
            runner.clear_cache()
        if progress:
            progress(q6_cohorts_done=i + 1, of=len(cohorts), last=c)
    return summarise_q6(out)


def coupled_groups(flux: pd.DataFrame, decimals: int = 6) -> pd.Series:
    """Reaction -> group id, grouping reactions whose fluxes are perfectly correlated across patients
    (|r| = 1, i.e. v_a = c * v_b, as in linear pathways). Columns are z-scored, sign-normalised and
    rounded, then hashed, so the cost is linear in the number of reactions."""
    z = (flux - flux.mean()) / flux.std()
    z = z.loc[:, z.notna().all()]
    first = z.apply(lambda c: np.sign(c[c.abs() > 1e-9].iloc[0]) if (c.abs() > 1e-9).any() else 1.0)
    z = (z * first).round(decimals)
    keys = pd.util.hash_pandas_object(z.T, index=False)
    return pd.Series(pd.factorize(keys)[0], index=z.columns, name="group")


def collapse_coupled(mean_abs: pd.Series, rx2sub: pd.Series, groups: pd.Series):
    """Sensitivity analysis for Q6: each fully coupled reaction set counts once per subsystem it touches.
    Unit importance = max member mean |SHAP| (members carry proportional signal, so max avoids rewarding
    set size). Returns (importance per unit, subsystem per unit) for enrichment()."""
    rx = mean_abs.index.intersection(rx2sub.index).intersection(groups.index)
    d = pd.DataFrame({"imp": mean_abs.loc[rx], "sub": rx2sub.loc[rx], "grp": groups.loc[rx]})
    u = d.groupby(["grp", "sub"], as_index=False)["imp"].max()
    u.index = [f"g{g}|{sname}" for g, sname in zip(u["grp"], u["sub"])]
    return u["imp"], u["sub"]


def run_q6_collapsed(model, dataset: str = "tcga", out_dir: str | Path | None = None, progress=None) -> pd.DataFrame:
    """Q6 sensitivity (amendment A7 caveat): re-run enrichment on the saved SHAP values after collapsing
    fully coupled reactions. No refitting; needs only the saved shap_*.parquet and the flux block."""
    _, res = runner.paths()
    out = Path(out_dir) if out_dir else res / "interpret"
    sens = out / "collapsed"
    sens.mkdir(parents=True, exist_ok=True)
    rx2sub = subsystem_map(model)
    files = sorted(out.glob("shap_*.parquet"))
    flux_all = None
    for i, f in enumerate(files):
        tag = f.stem[len("shap_"):]
        cohort, arm = tag.rsplit("_", 1)
        arm = arm.replace("p", "+")
        f_enr = sens / f"enrich_{tag}.csv"
        if f_enr.exists():
            continue
        X, _ = runner.load_cohort(dataset, cohort, {"flux"})
        X = X.loc[X.index.isin(runner.common_ids(dataset, X.index))]
        flux = X[[c for c in X.columns if c.startswith("flux__")]].rename(columns=lambda c: c.split("__", 1)[1])
        ma = pd.read_parquet(f)["mean_abs_shap"]
        imp, sub = collapse_coupled(ma, rx2sub, coupled_groups(flux.loc[:, ma.index.intersection(flux.columns)]))
        enrichment(imp, sub).assign(cohort=cohort, arm=arm, n_units=len(imp), n_reactions=len(ma)).to_csv(f_enr, index=False)
        runner.clear_cache()
        if progress:
            progress(q6c_done=i + 1, of=len(files), last=tag)
    return summarise_q6(sens)


def summarise_q6(out_dir: str | Path) -> pd.DataFrame:
    """Subsystems significant (q < 0.05) in >= MIN_COHORTS cohorts, per arm (protocol §9)."""
    files = sorted(Path(out_dir).glob("enrich_*.csv"))
    if not files:
        return pd.DataFrame()
    e = pd.concat([pd.read_csv(f) for f in files], ignore_index=True)
    g = (e.assign(sig=e["q"] < 0.05)
           .groupby(["arm", "subsystem"])
           .agg(n_cohorts_sig=("sig", "sum"), n_cohorts=("cohort", "nunique"),
                median_fold=("fold", "median"), median_shap_share=("shap_share", "median"))
           .reset_index())
    g["reported"] = g["n_cohorts_sig"] >= MIN_COHORTS
    g = g.sort_values(["arm", "n_cohorts_sig", "median_shap_share"], ascending=[True, False, False])
    g.to_csv(Path(out_dir) / "q6_subsystems_summary.csv", index=False)
    e.to_csv(Path(out_dir) / "q6_enrichment_all.csv", index=False)
    return g
