"""Survival metrics (protocol §7). Thin, explicit wrappers around scikit-survival."""
from __future__ import annotations

import numpy as np
from sksurv.metrics import (
    concordance_index_censored,
    concordance_index_ipcw,
    cumulative_dynamic_auc,
    integrated_brier_score,
)
from sksurv.util import Surv


def to_surv(event, time):
    return Surv.from_arrays(event=np.asarray(event).astype(bool), time=np.asarray(time, dtype=float))


def harrell_c(event, time, risk) -> float:
    return float(concordance_index_censored(np.asarray(event).astype(bool), np.asarray(time, float),
                                            np.asarray(risk, float))[0])


def uno_c(y_train, y_test, risk, tau: float | None = None) -> float:
    if tau is None:
        tau = float(np.percentile(y_test["time"], 90))
    return float(concordance_index_ipcw(y_train, y_test, np.asarray(risk, float), tau=tau)[0])


def _valid_times(y_train, y_test, times):
    lo = max(y_train["time"].min(), y_test["time"].min())
    hi = min(y_train["time"][y_train["event"]].max() if y_train["event"].any() else y_train["time"].max(),
             y_test["time"].max())
    t = np.asarray([x for x in times if lo < x < hi], float)
    return t


def td_auc(y_train, y_test, risk, times_days=(365, 1095, 1825)) -> dict:
    """Time-dependent AUC at 1/3/5 years (times in days). Times outside follow-up are skipped (NaN)."""
    out = {f"auc_{int(x)}d": np.nan for x in times_days}
    out["auc_restricted"] = False
    risk = np.asarray(risk, float)
    t = _valid_times(y_train, y_test, times_days)
    if len(t):
        try:
            aucs, _ = cumulative_dynamic_auc(y_train, y_test, risk, t)
            out.update({f"auc_{int(x)}d": float(a) for x, a in zip(t, aucs)})
            return out
        except ValueError:
            pass  # IPCW undefined beyond the training follow-up: fall back below (flagged)
    # Fallback (flagged in the output): score only test patients followed within the training window,
    # the same rule as ibs. The C-index always uses every test patient.
    keep = y_test["time"] < y_train["time"].max()
    if keep.sum() < 10 or not y_test["event"][keep].any():
        return out
    yt = y_test[keep]
    t = _valid_times(y_train, yt, times_days)
    if len(t):
        try:
            aucs, _ = cumulative_dynamic_auc(y_train, yt, risk[keep], t)
            out.update({f"auc_{int(x)}d": float(a) for x, a in zip(t, aucs)})
            out["auc_restricted"] = True
        except ValueError:
            pass
    return out


def ibs(y_train, y_test, surv_fns, n_times: int = 50) -> float:
    """Integrated Brier score from per-sample survival step functions (sksurv StepFunction list).

    IPCW weights are estimated from the training fold, so the score is only defined within the
    training follow-up window. Test patients followed beyond the last training time are dropped
    from the IBS only (not from the C-index). The time grid runs from the 10th to the 80th
    percentile of the remaining test times.
    """
    t_max = y_train["time"].max()
    keep = y_test["time"] < t_max
    if keep.sum() < 10 or y_test["event"][keep].sum() < 2:
        return float("nan")
    yt = y_test[keep]
    fns = [fn for fn, k in zip(surv_fns, keep) if k]
    lo, hi = np.percentile(yt["time"], [10, 80])
    hi = min(hi, t_max * 0.999)
    times = np.linspace(lo, hi, n_times)
    domain_hi = min(fn.domain[1] for fn in fns)
    times = times[times < domain_hi]
    if len(times) < 2:
        return float("nan")
    preds = np.vstack([fn(times) for fn in fns])
    if not np.isfinite(preds).all():  # baseline-hazard overflow at extreme risk scores: IBS undefined
        return float("nan")            # for this fold (the C-index uses risk scores and is unaffected)
    return float(integrated_brier_score(y_train, yt, preds, times))


def calibration_slope(event, time, risk) -> float:
    """Calibration slope: Cox coefficient of the linear predictor on external data (ideal = 1)."""
    from lifelines import CoxPHFitter
    import pandas as pd
    df = pd.DataFrame({"T": np.asarray(time, float), "E": np.asarray(event).astype(int),
                       "lp": np.asarray(risk, float)})
    cph = CoxPHFitter().fit(df, "T", "E")
    return float(cph.params_["lp"])
