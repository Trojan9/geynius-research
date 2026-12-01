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
from joblib import Parallel, delayed, parallel_config

from . import metrics, models, splits

log = logging.getLogger("geynius.runner")


def _n_jobs() -> int:
    """Worker processes for fold-level parallelism (GEYNIUS_N_JOBS overrides; default all cores)."""
    return int(os.environ.get("GEYNIUS_N_JOBS", os.cpu_count() or 1))


def _parallel(tasks):
    """Run independent model fits in separate processes. Each fit is single-threaded (BLAS pinned to
    one thread per worker), and every fit keeps its own fixed seed, so results do not depend on the
    number of workers."""
    with parallel_config(backend="loky", inner_max_num_threads=1):
        return Parallel(n_jobs=_n_jobs())(tasks)
BLOCK_FILES = {"rna": "rna", "met": "met", "flux": "flux", "path": "path", "emb": "emb"}


def paths():
    data = Path(os.environ.get("GEYNIUS_DATA", "data"))
    res = Path(os.environ.get("GEYNIUS_RESULTS", "results"))
    return data, res


_BLOCK_CACHE: dict[str, pd.DataFrame] = {}


def _read_block(f: Path) -> pd.DataFrame:
    """Read a feature block once per process (Drive reads are slow; TCGA RNA is ~0.8 GB)."""
    key = str(f)
    if key not in _BLOCK_CACHE:
        blk = pd.read_parquet(f)
        blk.index = blk.index.astype(str)
        _BLOCK_CACHE[key] = blk.astype("float32", copy=False)
    return _BLOCK_CACHE[key]


def clear_cache():
    _BLOCK_CACHE.clear()


def _clinical(dataset: str) -> pd.DataFrame:
    data, _ = paths()
    clin = pd.read_parquet(data / "processed" / f"{dataset}_clinical.parquet")
    clin.index = clin.index.astype(str)
    return clin[clin["time"].gt(0) & clin["event"].notna()]


def _clin_features(clin: pd.DataFrame) -> pd.DataFrame:
    """age, sex, stage; missing stage gets its own indicator level (protocol §4)."""
    X = clin[["age", "sex", "stage"]].astype(float).add_prefix("clin__")
    X["clin__stage_missing"] = X["clin__stage"].isna().astype(float)
    return X


def load_cohort(dataset: str, cohort: str, blocks: set[str], flux0_variant: str | None = None,
                emb_file: str = "emb", by: str = "cohort", flux_file: str = "flux") -> tuple[pd.DataFrame, np.ndarray]:
    """Assemble the prefixed feature table for one cohort (by='cohort') or for every external sample
    mapped to a TCGA cohort (by='train_cohort'). Columns that are all-missing or constant are dropped."""
    data, _ = paths()
    clin = _clinical(dataset)
    clin = clin[clin[by] == cohort]
    ids = clin.index
    X = _clin_features(clin)
    X = X.loc[:, X.notna().any() & (X.nunique() > 1)]
    for b in sorted(blocks):
        if b == "flux0":
            f = data / "features" / dataset / f"{flux0_variant}.parquet"
        elif b == "emb":
            f = data / "features" / dataset / f"{emb_file}.parquet"
        elif b == "flux":
            f = data / "features" / dataset / f"{flux_file}.parquet"
        else:
            f = data / "features" / dataset / f"{BLOCK_FILES[b]}.parquet"
        blk = _read_block(f).reindex(ids)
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
            ok = st["status"].astype(str).str.lower().eq("optimal")
            if "objective" in st:  # amendment A6: zero-growth solutions give degenerate all-zero fluxes
                ok &= st["objective"].astype(float) > 1e-9
            idx = st.index[ok]
        else:
            idx = pd.read_parquet(fp, columns=[]).index.astype(str)
        keep = keep.intersection(idx)
    return keep


def _ey(dataset: str, cohort: str, ids):
    clin = _clinical(dataset).loc[ids]
    return clin["event"].astype(bool).to_numpy(), clin["time"].astype(float).to_numpy()


def _variants(arm: str, cfg: dict):
    """(variant name, flux0 file, emb file, pca components, flux file) for an arm."""
    out = []
    pcs = cfg["preprocess"]["pca_components"]
    blocks = models.ARMS[arm]
    flux0 = [f"flux0_s{k}" for k in range(cfg["flux"]["shuffled_gpr_repeats"])] if "flux0" in blocks else [None]
    for f0 in flux0:
        out.append(("primary" if f0 is None else f0, f0, "emb", pcs, "flux"))
    if cfg.get("sensitivity_no_pca") and set(blocks) & models.PCA_BLOCKS:
        for f0 in flux0:
            out.append(("nopca" if f0 is None else f"nopca_{f0}", f0, "emb", None, "flux"))
    if "emb" in blocks:
        out.append(("emb2", flux0[0], "emb2", pcs, "flux"))
    if "flux" in blocks:  # amendment A6 sensitivity: linear E-Flux
        out.append(("flux_lin", None, "emb", pcs, "flux_lin"))
    if cfg.get("posthoc_clinical_unpenalised"):  # amendment A8 (post hoc): clinical covariates unpenalised
        for f0 in flux0:
            out.append(("clinunpen" if f0 is None else f"clinunpen_{f0}", f0, "emb", pcs, "flux"))
    return out


def _cv_fold(X, y, arm, cfg_v, model, r, f, tr, te, meta):
    """Fit one outer fold and score it (runs inside a worker process)."""
    import warnings
    warnings.filterwarnings("ignore")
    est = models.coxnet_model(arm, cfg_v, seed=r) if model == "coxnet" else \
        models.rsf_search(arm, cfg_v, int(y[tr]["event"].sum()), r)
    risk, surv, params = models.fit_predict(est, X.iloc[tr], y[tr], X.iloc[te])
    row = {**meta, "repeat": r, "fold": f, "n_train": len(tr), "n_test": len(te),
           "events_test": int(y[te]["event"].sum()),
           "harrell_c": metrics.harrell_c(y[te]["event"], y[te]["time"], risk),
           "params": json.dumps(params, default=str)}
    try:
        row["uno_c"] = metrics.uno_c(y[tr], y[te], risk)
    except Exception:  # noqa: BLE001
        row["uno_c"] = np.nan
    try:
        row.update(metrics.td_auc(y[tr], y[te], risk))
    except Exception:  # noqa: BLE001 - secondary metric; never lose a fold to it
        pass
    try:
        row["ibs"] = metrics.ibs(y[tr], y[te], surv) if surv is not None else np.nan
    except Exception:  # noqa: BLE001 - IBS is a secondary metric; never lose a fold to it
        row["ibs"] = np.nan
    row["risk_finite"] = bool(np.isfinite(risk).all())
    return row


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
        for variant, f0, emb_file, pcs, flux_file in _variants(arm, cfg):
            out = outdir / f"{dataset}__{cohort}__{arm}__{variant}.parquet"
            if out.exists() or (variant.startswith("clinunpen") and model != "coxnet"):
                continue
            fdir = Path(paths()[0]) / "features" / dataset
            if (emb_file == "emb2" and not (fdir / "emb2.parquet").exists()) or \
                    (flux_file != "flux" and not (fdir / f"{flux_file}.parquet").exists()):
                log.info("skip %s %s %s: sensitivity block not available", cohort, arm, variant)
                continue
            t0 = time.time()
            X, y = load_cohort(dataset, cohort, set(models.ARMS[arm]), f0, emb_file, flux_file=flux_file)
            cfg_v = {**cfg, "preprocess": {**cfg["preprocess"], "pca_components": pcs}}
            if variant.startswith("clinunpen"):
                cfg_v["models"] = {**cfg["models"], "coxnet": {**cfg["models"]["coxnet"], "unpenalise_clinical": True}}
            rows = []
            X = X.loc[X.index.intersection(pd.Index(sp["sample_id"].unique()))]
            y = metrics.to_surv(*_ey(dataset, cohort, X.index))
            pos = {s: i for i, s in enumerate(X.index)}
            folds = []
            for r, f, tr_ids, te_ids in splits.iter_folds(sp):
                folds.append((r, f, np.array([pos[s] for s in tr_ids if s in pos]),
                              np.array([pos[s] for s in te_ids if s in pos])))
            meta = {"dataset": dataset, "cohort": cohort, "arm": arm, "variant": variant, "model": model}
            rows = _parallel(delayed(_cv_fold)(X, y, arm, cfg_v, model, r, f, tr, te, meta)
                             for r, f, tr, te in folds)
            pd.DataFrame(rows).to_parquet(out, index=False)
            log.info("%s %s %s %s done in %.0fs", dataset, cohort, arm, variant, time.time() - t0)


def _lc_fit(X, y, arm, cfg, f, sz, rep, sub, te, meta):
    """One learning-curve fit (runs inside a worker process)."""
    import warnings
    warnings.filterwarnings("ignore")
    est = models.coxnet_model(arm, cfg, seed=rep)
    risk, _, _ = models.fit_predict(est, X.iloc[sub], y[sub], X.iloc[te])
    return {**meta, "size": str(sz), "rep": rep, "fold": f, "n_train": len(sub),
            "harrell_c": metrics.harrell_c(y[te]["event"], y[te]["time"], risk)}


def run_learning_curve(dataset: str, cohort: str, cfg_path="configs/models.yaml"):
    """Q3 learning curves (protocol §6, amendment A2). Checkpoints per (arm, size)."""
    cfg = yaml.safe_load(open(cfg_path))
    lc = cfg["learning_curve"]
    _, res = paths()
    outdir = res / "learning_curve"
    outdir.mkdir(parents=True, exist_ok=True)
    split_file = res / "splits" / f"{dataset}_{cohort}.csv"
    if not split_file.exists():  # notebook 03 has not reached this cohort yet; a later rerun fills it in
        log.warning("LC %s %s: no splits yet (run notebook 03 first) - skipped", dataset, cohort)
        return
    sp = pd.read_csv(split_file, dtype={"sample_id": str})
    sp = sp[sp["repeat"] == lc["outer_repeat"]]
    for arm in lc["arms"]:
        f0 = "flux0_s0" if "flux0" in models.ARMS[arm] else None
        X, y = load_cohort(dataset, cohort, set(models.ARMS[arm]), f0)
        pos = {s: i for i, s in enumerate(X.index)}
        for size in lc["sizes"]:
            out = outdir / f"{dataset}__{cohort}__{arm}__n{size}.parquet"
            if out.exists():
                continue
            jobs = []
            for r, f, tr_ids, te_ids in splits.iter_folds(sp):
                tr_all = np.array([pos[s] for s in tr_ids if s in pos])
                te = np.array([pos[s] for s in te_ids if s in pos])
                for sz, rep, sub in splits.learning_curve_subsets(tr_all, y[tr_all]["event"], [size],
                                                                  lc["repeats"], seed=1000 * f + 7):
                    jobs.append((f, sz, rep, sub, te))
            meta = {"dataset": dataset, "cohort": cohort, "arm": arm}
            rows = _parallel(delayed(_lc_fit)(X, y, arm, cfg, f, sz, rep, sub, te, meta)
                             for f, sz, rep, sub, te in jobs)
            pd.DataFrame(rows).to_parquet(out, index=False)
            log.info("LC %s %s %s n=%s done", dataset, cohort, arm, size)


def _dataset_z(X: pd.DataFrame) -> pd.DataFrame:
    """Z-score every non-clinical column within one dataset (uses no outcome information)."""
    X = X.copy()
    cols = [c for c in X.columns if not c.startswith("clin__")]
    mu, sd = X[cols].mean(), X[cols].std(ddof=0).replace(0, 1)
    X[cols] = (X[cols] - mu) / sd
    return X


def run_external(ext_dataset: str, train_cohort: str, arms=None, cfg_path="configs/models.yaml",
                 train_dataset: str = "tcga", harmonise: bool = True):
    """Q4 external validation (protocol §6): fit on the whole TCGA cohort (patients in its CV splits),
    tune by inner CV, predict once on every external sample mapped to that cohort. No retraining or
    recalibration on external data. Feature columns are aligned to training; genes missing externally
    become NaN and are imputed with the training median inside the pipeline (fraction reported)."""
    cfg = yaml.safe_load(open(cfg_path))
    _, res = paths()
    outdir = res / "external"
    outdir.mkdir(parents=True, exist_ok=True)
    arms = arms or [a for a in models.ARMS]
    sp = pd.read_csv(res / "splits" / f"{train_dataset}_{train_cohort}.csv", dtype={"sample_id": str})
    train_ids = pd.Index(sp["sample_id"].unique())
    for arm in arms:
        for variant, f0, emb_file, pcs, flux_file in _variants(arm, cfg):
            if variant.startswith(("nopca", "clinunpen")) or emb_file == "emb2" or flux_file != "flux":
                continue  # external validation is run for the primary specification only
            tag = variant if harmonise else f"{variant}_noharm"
            out = outdir / f"{ext_dataset}__{train_cohort}__{arm}__{tag}.parquet"
            if out.exists():
                continue
            Xtr, ytr = load_cohort(train_dataset, train_cohort, set(models.ARMS[arm]), f0, emb_file)
            Xtr = Xtr.loc[Xtr.index.intersection(train_ids)]
            ytr = metrics.to_surv(*_ey(train_dataset, train_cohort, Xtr.index))
            Xte, yte = load_cohort(ext_dataset, train_cohort, set(models.ARMS[arm]), f0, emb_file, by="train_cohort")
            Xte = Xte.reindex(columns=Xtr.columns)
            if harmonise:  # amendment A5: label-free per-dataset z-scoring of omics features (not clinical)
                Xtr, Xte = _dataset_z(Xtr), _dataset_z(Xte)
            # fraction of each training block's features entirely absent in the external data
            missing = {b: float(Xte.filter(regex=rf"^{b}__").isna().all().mean())
                       for b in models.ARMS[arm] if Xtr.filter(regex=rf"^{b}__").shape[1]}
            est = models.coxnet_model(arm, cfg, seed=0)
            risk, surv, params = models.fit_predict(est, Xtr, ytr, Xte)
            clin = _clinical(ext_dataset).loc[Xte.index]
            rows = []
            for ext_cohort, idx in clin.groupby("cohort").indices.items():
                e, t, r = yte["event"][idx], yte["time"][idx], risk[idx]
                row = {"ext_dataset": ext_dataset, "ext_cohort": ext_cohort, "train_cohort": train_cohort,
                       "arm": arm, "variant": tag, "harmonised": harmonise, "n_train": len(Xtr), "n_test": len(idx),
                       "events_test": int(e.sum()), "harrell_c": metrics.harrell_c(e, t, r),
                       "missing_feature_frac": json.dumps(missing), "params": json.dumps(params, default=str)}
                try:
                    row["calibration_slope"] = metrics.calibration_slope(e, t, r)
                except Exception:  # noqa: BLE001
                    row["calibration_slope"] = np.nan
                try:
                    row["uno_c"] = metrics.uno_c(ytr, yte[idx], r)
                except Exception:  # noqa: BLE001
                    row["uno_c"] = np.nan
                rows.append(row)
            pd.DataFrame(rows).to_parquet(out, index=False)
            log.info("external %s %s %s %s done", ext_dataset, train_cohort, arm, variant)
