"""Fold assignments shared by every arm (protocol §6).

Folds are generated once per cohort, saved to results/splits/, and reused, so every
arm is evaluated on exactly the same patients. Different arms never see different splits.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.model_selection import StratifiedKFold


def make_outer_splits(sample_ids, event, n_folds: int = 5, seeds=(0, 1, 2, 3, 4)) -> pd.DataFrame:
    """Repeated stratified-by-event K-fold. Returns long table: sample_id, repeat, fold."""
    sample_ids = np.asarray(sample_ids)
    event = np.asarray(event).astype(int)
    rows = []
    for r, seed in enumerate(seeds):
        skf = StratifiedKFold(n_splits=n_folds, shuffle=True, random_state=seed)
        for f, (_, test_idx) in enumerate(skf.split(sample_ids, event)):
            rows.append(pd.DataFrame({"sample_id": sample_ids[test_idx], "repeat": r, "fold": f}))
    return pd.concat(rows, ignore_index=True)


def iter_folds(splits: pd.DataFrame):
    """Yield (repeat, fold, train_ids, test_ids)."""
    all_ids = splits.loc[splits["repeat"] == splits["repeat"].min(), "sample_id"].to_numpy()
    for (r, f), g in splits.groupby(["repeat", "fold"]):
        test = g["sample_id"].to_numpy()
        train = np.setdiff1d(all_ids, test, assume_unique=False)
        yield r, f, train, test


def learning_curve_subsets(train_ids, event, sizes, repeats: int = 20, seed: int = 0):
    """Event-stratified subsamples of a training fold (protocol §6, Q3).

    Yields (size, rep, subset_ids). 'all' means the whole training fold. Subsets with fewer than
    5 events are resampled up to 50 times, then skipped (the skip is logged by the caller).
    """
    rng = np.random.default_rng(seed)
    train_ids = np.asarray(train_ids)
    event = np.asarray(event).astype(int)
    n = len(train_ids)
    for size in sizes:
        if size == "all" or int(size) >= n:
            yield "all" if size == "all" else int(size), 0, train_ids
            continue
        size = int(size)
        frac = event.mean()
        for rep in range(repeats):
            for _ in range(50):
                n_ev = max(1, int(round(size * frac)))
                ev_idx = rng.choice(np.flatnonzero(event == 1), size=min(n_ev, event.sum()), replace=False)
                ce_idx = rng.choice(np.flatnonzero(event == 0), size=min(size - len(ev_idx), (event == 0).sum()),
                                    replace=False)
                idx = np.concatenate([ev_idx, ce_idx])
                if event[idx].sum() >= 5:
                    yield size, rep, train_ids[idx]
                    break


def save_splits(splits: pd.DataFrame, cohort: str, outdir: str | Path = "results/splits") -> Path:
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    path = out / f"{cohort}.csv"
    splits.to_csv(path, index=False)
    return path
