"""Resumable experiment runner (protocol §5-7). Designed for Colab + Google Drive.

Data contract (every department writes to this layout under $GEYNIUS_DATA):
    processed/<dataset>_clinical.parquet   index sample_id; columns cohort, time (days), event (0/1),
                                           age, sex (0/1/NaN), stage (1-4/NaN)
    features/<dataset>/rna.parquet         samples x genes, log2(TPM+1), float32
    features/<dataset>/met.parquet         samples x Human-GEM genes, log2(TPM+1)
    features/<dataset>/flux.parquet        samples x reactions (E-Flux + pFBA)
    features/<dataset>/flux0_s<k>.parquet  shuffled-GPR null, k = 0..4
    features/<dataset>/path.parquet        pathway activities
    features/<dataset>/emb.parquet         foundation-model embedding (primary model)
    features/<dataset>/emb2.parquet        secondary foundation model (sensitivity)

Results: one parquet per (cohort, arm, variant) under $GEYNIUS_RESULTS/cv/, rows per fold.
A finished file is never recomputed, so rerunning after a disconnect resumes.
"""
from __future__ import annotations

import json
import logging
import os
import time
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

from . import metrics, models, splits

log = logging.getLogger("geynius.runner")
BLOCK_FILES = {"rna": "rna", "met": "met", "flux": "flux", "path": "path", "emb": "emb"}


def paths():
    data = Path(os.environ.get("GEYNIUS_DATA", "data"))
    res = Path(os.environ.get("GEYNIUS_RESULTS", "results"))
    return data, res


def load_cohort(dataset: str, cohort: str, blocks: set[str], flux0_variant: str | None = None,
                emb_file: str = "emb") -> tuple[pd.DataFrame, np.ndarray]:
    """Assemble the prefixed feature table for one cohort. Only requested blocks are read (RAM)."""
    data, _ = paths()
    clin = pd.read_parquet(data / "processed" / f"{dataset}_clinical.parquet")
    clin = clin[(clin["cohort"] == cohort) & clin["time"].gt(0) & clin["event"].notna()]
    ids = clin.index
    X = clin[["age", "sex", "stage"]].add_prefix("clin__")
    X = X.loc[:, X.notna().any()]  # e.g. sex is constant/absent in single-sex cohorts
    X = X.loc[:, X.nunique() > 1]
    for b in sorted(blocks):
        if b == "flux0":
            f = data / "features" / dataset / f"{flux0_variant}.parquet"
        elif b == "emb":
            f = data / "features" / dataset / f"{emb_file}.parquet"
        else:
            f = data / "features" / dataset / f"{BLOCK_FILES[b]}.parquet"
        blk = pd.read_parquet(f)
        blk.index = blk.index.astype(str)
        blk = blk.reindex(ids).astype("float32")
        blk.columns = [f"{b}__{c}" for c in blk.columns]
        X = X.join(blk)
    blocks_df = X.filter(regex=r"^(?!clin__)")
    if blocks_df.shape[1] > 0:  # drop patients with no data in the requested blocks
        X = X[blocks_df.notna().any(axis=1)]
    y = metrics.to_surv(clin.loc[X.index, "event"].astype(bool), clin.loc[X.index, "time"].astype(float))
    return X, y


def common_ids(dataset: str, ids) -> pd.Index:
    """Patients present (non-missing) in every primary feature block, so all arms share one patient set."""
    data, _ = paths()
    keep = pd.Index(ids).astype(str)
    fdir = data / "features" / dataset
    for f in ["rna", "met", "flux", "flux0_s0", "path", "emb"]:
        fp = fdir / f"{f}.parquet"
        if not fp.exists():
            raise FileNotFoundError(f"missing feature block {fp}; all blocks must exist before CV (protocol §4)")
        status = fp.with_name(fp.stem + ".status.parquet")
        if status.exists():  # flux blocks: drop samples whose LP was not optimal (stored as NaN rows)
            st = pd.read_parquet(status)
            st.index = st.index.astype(str)
            idx = st.index[st["status"].astype(str).str.lower().eq("optimal")]
        else:
            idx = pd.read_parquet(fp, columns=[]).index.astype(str)
        keep = keep.intersection(idx)
    return keep


def _ey(dataset: str, cohort: str, ids):
    data, _ = paths()
    clin = pd.read_parquet(data / "processed" / f"{dataset}_clinical.parquet").loc[ids]
    return clin["event"].astype(bool).to_numpy(), clin["time"].astype(float).to_numpy()


def _variants(arm: str, cfg: dict):
    """(variant name, flux0 file, emb file, pca components) for an arm."""
    out = []
    pcs = cfg["preprocess"]["pca_components"]
    flux0 = [f"flux0_s{k}" for k in range(cfg["flux"]["shuffled_gpr_repeats"])] if "flux0" in models.ARMS[arm] else [None]
    for f0 in flux0:
        out.append(("primary" if f0 is None else f0, f0, "emb", pcs))
    if cfg.get("sensitivity_no_pca") and set(models.ARMS[arm]) & models.PCA_BLOCKS:
        for f0 in flux0:
            out.append(("nopca" if f0 is None else f"nopca_{f0}", f0, "emb", None))
    if "emb" in models.ARMS[arm]:
        out.append(("emb2", flux0[0], "emb2", pcs))
    return out


def run_cohort(dataset: str, cohort: str, arms=None, cfg_path="configs/models.yaml", model="coxnet"):
    cfg = yaml.safe_load(open(cfg_path))
    _, res = paths()
    outdir = res / "cv" / model
    outdir.mkdir(parents=True, exist_ok=True)
    arms = arms or list(models.ARMS)

    # Splits are made once per cohort from clinical data only and shared by all arms.
    split_file = res / "splits" / f"{dataset}_{cohort}.csv"
    X_c, y_c = load_cohort(dataset, cohort, set())
    if split_file.exists():
        sp = pd.read_csv(split_file, dtype={"sample_id": str})
    else:
        ids = common_ids(dataset, X_c.index)
        ev = pd.Series(y_c["event"], index=X_c.index).loc[ids].to_numpy()
        log.info("%s %s: %d patients with all blocks (of %d)", dataset, cohort, len(ids), len(X_c))
        sp = splits.make_outer_splits(ids.to_numpy(), ev, cfg["cv"]["outer_folds"], cfg["seeds"])
        splits.save_splits(sp, f"{dataset}_{cohort}", res / "splits")

    for arm in arms:
        for variant, f0, emb_file, pcs in _variants(arm, cfg):
            out = outdir / f"{dataset}__{cohort}__{arm}__{variant}.parquet"
            if out.exists():
                continue
            emb2 = (Path(paths()[0]) / "features" / dataset / "emb2.parquet")
            if emb_file == "emb2" and not emb2.exists():
                log.info("skip %s %s %s: no secondary embedding", cohort, arm, variant)
                continue
            t0 = time.time()
            X, y = load_cohort(dataset, cohort, set(models.ARMS[arm]), f0, emb_file)
            cfg_v = {**cfg, "preprocess": {**cfg["preprocess"], "pca_components": pcs}}
            rows = []
            X = X.loc[X.index.intersection(pd.Index(sp["sample_id"].unique()))]
            y = metrics.to_surv(*_ey(dataset, cohort, X.index))
            pos = {s: i for i, s in enumerate(X.index)}
            for r, f, tr_ids, te_ids in splits.iter_folds(sp):
                tr = np.array([pos[s] for s in tr_ids if s in pos])
                te = np.array([pos[s] for s in te_ids if s in pos])
                est = models.coxnet_model(arm, cfg_v, seed=r) if model == "coxnet" else models.rsf_search(arm, cfg_v, int(y[tr]["event"].sum()), r)
                risk, surv, params = models.fit_predict(est, X.iloc[tr], y[tr], X.iloc[te])
                row = {"dataset": dataset, "cohort": cohort, "arm": arm, "variant": variant, "model": model,
                       "repeat": r, "fold": f, "n_train": len(tr), "n_test": len(te),
                       "events_test": int(y[te]["event"].sum()),
                       "harrell_c": metrics.harrell_c(y[te]["event"], y[te]["time"], risk),
                       "params": json.dumps(params, default=str)}
                try:
                    row["uno_c"] = metrics.uno_c(y[tr], y[te], risk)
                except Exception:  # noqa: BLE001
                    row["uno_c"] = np.nan
                row.update(metrics.td_auc(y[tr], y[te], risk))
                row["ibs"] = metrics.ibs(y[tr], y[te], surv) if surv is not None else np.nan
                rows.append(row)
            pd.DataFrame(rows).to_parquet(out, index=False)
            log.info("%s %s %s %s done in %.0fs", dataset, cohort, arm, variant, time.time() - t0)


def run_learning_curve(dataset: str, cohort: str, cfg_path="configs/models.yaml"):
    """Q3 learning curves (protocol §6, amendment A2). Checkpoints per (arm, size)."""
    cfg = yaml.safe_load(open(cfg_path))
    lc = cfg["learning_curve"]
    _, res = paths()
    outdir = res / "learning_curve"
    outdir.mkdir(parents=True, exist_ok=True)
    sp = pd.read_csv(res / "splits" / f"{dataset}_{cohort}.csv", dtype={"sample_id": str})
    sp = sp[sp["repeat"] == lc["outer_repeat"]]
    for arm in lc["arms"]:
        f0 = "flux0_s0" if "flux0" in models.ARMS[arm] else None
        X, y = load_cohort(dataset, cohort, set(models.ARMS[arm]), f0)
        pos = {s: i for i, s in enumerate(X.index)}
        for size in lc["sizes"]:
            out = outdir / f"{dataset}__{cohort}__{arm}__n{size}.parquet"
            if out.exists():
                continue
            rows = []
            for r, f, tr_ids, te_ids in splits.iter_folds(sp):
                tr_all = np.array([pos[s] for s in tr_ids if s in pos])
                te = np.array([pos[s] for s in te_ids if s in pos])
                for sz, rep, sub in splits.learning_curve_subsets(tr_all, y[tr_all]["event"], [size],
                                                                  lc["repeats"], seed=1000 * f + 7):
                    est = models.coxnet_model(arm, cfg, seed=rep)
                    risk, _, _ = models.fit_predict(est, X.iloc[sub], y[sub], X.iloc[te])
                    rows.append({"dataset": dataset, "cohort": cohort, "arm": arm, "size": str(sz), "rep": rep,
                                 "fold": f, "n_train": len(sub),
                                 "harrell_c": metrics.harrell_c(y[te]["event"], y[te]["time"], risk)})
            pd.DataFrame(rows).to_parquet(out, index=False)
            log.info("LC %s %s %s n=%s done", dataset, cohort, arm, size)
