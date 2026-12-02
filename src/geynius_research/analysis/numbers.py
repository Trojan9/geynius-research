"""Every number quoted in the manuscript, gathered from the pipeline outputs into one JSON file.

The manuscript must not contain hand-typed results (Sandve et al. rule 9). Notebook 06 calls
write_numbers() after the tables, figures and Q6 are made; the text is then written against
results/tables/manuscript_numbers.json, and a check script can compare the two.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

from geynius_research.evaluation import runner

ARMS = ["C", "R", "M", "F", "F0", "P", "E", "E+F", "E+M", "E+F0"]


def _r(x, d=4):
    return None if x is None or (isinstance(x, float) and not np.isfinite(x)) else round(float(x), d)


def _contrast_rows(df: pd.DataFrame) -> dict:
    keep = ["a", "b", "pooled", "ci_low", "ci_high", "p", "i2", "k", "n_cohorts_a_better"]
    padj = "p_holm" if "p_holm" in df else "p_bh"
    out = {}
    for _, r in df.iterrows():
        out[r["name"]] = {**{k: (_r(r[k]) if isinstance(r[k], (float, np.floating)) else r[k]) for k in keep},
                          "p_adj": _r(r[padj], 6), "p": _r(r["p"], 6)}
    return out


def cohort_table(dataset: str = "tcga") -> pd.DataFrame:
    """Patients and events per cohort in the shared analysis set (the outer-CV splits)."""
    _, res = runner.paths()
    clin = runner._clinical(dataset)
    rows = []
    for f in sorted((res / "splits").glob(f"{dataset}_*.csv")):
        cohort = f.stem[len(dataset) + 1:]
        ids = pd.read_csv(f, dtype={"sample_id": str})["sample_id"].unique()
        c = clin.loc[clin.index.intersection(ids)]
        rows.append({"cohort": cohort, "patients": len(c), "events": int(c["event"].astype(bool).sum())})
    return pd.DataFrame(rows)


def write_numbers(res: str | Path) -> dict:
    res = Path(res)
    t = res / "tables"
    n: dict = {}

    coh = cohort_table()
    coh.to_csv(t / "cohorts.csv", index=False)
    n["cohorts"] = {"n": len(coh), "patients": int(coh.patients.sum()), "events": int(coh.events.sum()),
                    "min_events": int(coh.events.min()), "per_cohort": coh.to_dict("records")}

    perf = pd.read_csv(t / "performance_by_cohort_arm.csv", header=[0, 1], index_col=[0, 1, 2])
    c = perf[("harrell_c", "mean")].rename("c").reset_index()
    c.columns = ["cohort", "arm", "variant", "c"]
    for v in ("primary", "clinunpen"):
        d = c[c.variant == v]
        if len(d):
            g = d.groupby("arm")["c"]
            n[f"c_by_arm_{v}"] = {a: {"mean": _r(g.mean()[a]), "median": _r(g.median()[a]),
                                      "min": _r(g.min()[a]), "max": _r(g.max()[a])}
                                  for a in ARMS if a in g.mean()}

    # A8: how often the unpenalised-clinical fit needed the small-penalty fallback
    pf = []
    for f in sorted((res / "cv" / "coxnet").glob("*__clinunpen*.parquet")):
        for prm in pd.read_parquet(f, columns=["params"])["params"]:
            pf.append(json.loads(prm).get("clinical_penalty_factor", 0.0))
    if pf:
        pf = pd.Series(pf, dtype=float)
        n["clinunpen_fallback"] = {"folds": int(len(pf)), "pf_0": int((pf == 0).sum()),
                                   "pf_0.01": int((pf == 0.01).sum()), "pf_0.1": int((pf == 0.1).sum())}

    # Harrell's C is the pre-registered metric; Uno's C rows share contrast names, so select by metric
    # (otherwise the later Uno rows overwrite the Harrell rows). Uno's C is kept under its own key.
    prim = pd.read_csv(t / "primary_pooled.csv")
    n["primary"] = _contrast_rows(prim[prim.metric == "harrell_c"])
    sec = pd.read_csv(t / "secondary_pooled.csv")
    n["secondary"] = {v: _contrast_rows(d) for v, d in sec[sec.metric == "harrell_c"].groupby("variant")}
    n["secondary_uno"] = {v: _contrast_rows(d) for v, d in sec[sec.metric == "uno_c"].groupby("variant")}

    if (t / "learning_curve_slopes.csv").exists():
        lc = pd.read_csv(t / "learning_curve_slopes.csv", index_col=0)
        n["learning_curve"] = {k: {c: _r(v, 6) for c, v in r.items()} for k, r in lc.iterrows()}

    if (t / "external_contrasts_summary.csv").exists():
        ex = pd.read_csv(t / "external_contrasts_summary.csv")
        n["external"] = {f"{r.contrast} ({'harmonised' if r.harmonised else 'not harmonised'})":
                         {"n": int(r.n), "median": _r(r["median"]), "mean": _r(r["mean"]),
                          "n_positive": int(r.n_positive), "n_abs_below_001": int(r.n_abs_below_001)}
                         for _, r in ex.iterrows()}
        ec = pd.read_csv(t / "external_c_by_cohort_arm.csv")
        h = ec[ec.harmonised]
        n["external_c"] = {a: {"median": _r(d.harrell_c.median()), "min": _r(d.harrell_c.min()),
                               "max": _r(d.harrell_c.max()), "median_cal_slope": _r(d.calibration_slope.median())}
                           for a, d in h.groupby("arm")}
        n["external_cohorts"] = h.groupby("ext_cohort")[["n_test", "events_test"]].first().astype(int).reset_index().to_dict("records")

    v = res / "validation"
    for q in ("q5a", "q5b"):
        if (v / f"{q}_summary.json").exists():
            n[q] = json.loads((v / f"{q}_summary.json").read_text())

    for key, f in (("q6", res / "interpret" / "q6_subsystems_summary.csv"),
                   ("q6_collapsed", res / "interpret" / "collapsed" / "q6_subsystems_summary.csv")):
        if f.exists():
            q = pd.read_csv(f)
            q = q[q.reported]
            n[key] = {a: d[["subsystem", "n_cohorts_sig", "n_cohorts", "median_fold"]].round(2).to_dict("records")
                      for a, d in q.groupby("arm")}

    (t / "manuscript_numbers.json").write_text(json.dumps(n, indent=1, default=str))
    return n
