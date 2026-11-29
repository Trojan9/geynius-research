"""Pre-specified statistics (protocol §8).

- corrected_resampled_ttest: Nadeau & Bengio (2003) correction for repeated K-fold CV,
  because training sets overlap and the naive paired t-test is anti-conservative.
- random_effects_meta: DerSimonian-Laird pooling of per-cohort dC, with I^2 and prediction interval.
- tost_equivalence: two one-sided tests against the smallest effect of interest (+/-0.01).
- holm / bh: multiplicity corrections.
"""
from __future__ import annotations

from dataclasses import dataclass, asdict

import numpy as np
from scipy import stats


@dataclass
class DeltaResult:
    mean: float
    se: float
    ci_low: float
    ci_high: float
    t: float
    df: int
    p: float

    def as_dict(self):
        return asdict(self)


def corrected_resampled_ttest(diffs, n_train: int, n_test: int, alpha: float = 0.05) -> DeltaResult:
    """Nadeau-Bengio corrected repeated-CV t-test on paired per-fold differences.

    var_corrected = (1/J + n_test/n_train) * s^2, with J = number of folds x repeats.
    """
    d = np.asarray(diffs, float)
    d = d[~np.isnan(d)]
    J = len(d)
    mean = d.mean()
    s2 = d.var(ddof=1)
    se = np.sqrt((1 / J + n_test / n_train) * s2)
    df = J - 1
    t = mean / se if se > 0 else np.inf * np.sign(mean)
    p = 2 * stats.t.sf(abs(t), df)
    q = stats.t.ppf(1 - alpha / 2, df)
    return DeltaResult(mean, se, mean - q * se, mean + q * se, float(t), df, float(p))


def tost_equivalence(mean: float, se: float, df: int, margin: float = 0.01) -> float:
    """Return the TOST P value for |delta| < margin (equivalence if P < 0.05)."""
    p_low = stats.t.sf((mean + margin) / se, df)
    p_high = stats.t.cdf((mean - margin) / se, df)
    return float(max(p_low, p_high))


@dataclass
class MetaResult:
    pooled: float
    se: float
    ci_low: float
    ci_high: float
    z: float
    p: float
    tau2: float
    i2: float
    pi_low: float
    pi_high: float
    k: int

    def as_dict(self):
        return asdict(self)


def random_effects_meta(effects, ses) -> MetaResult:
    """DerSimonian-Laird random-effects pooling."""
    y = np.asarray(effects, float)
    v = np.asarray(ses, float) ** 2
    k = len(y)
    w = 1 / v
    y_fe = np.sum(w * y) / np.sum(w)
    Q = np.sum(w * (y - y_fe) ** 2)
    c = np.sum(w) - np.sum(w ** 2) / np.sum(w)
    tau2 = max(0.0, (Q - (k - 1)) / c) if k > 1 else 0.0
    w_re = 1 / (v + tau2)
    pooled = np.sum(w_re * y) / np.sum(w_re)
    se = np.sqrt(1 / np.sum(w_re))
    z = pooled / se
    p = 2 * stats.norm.sf(abs(z))
    i2 = max(0.0, (Q - (k - 1)) / Q) if Q > 0 else 0.0
    if k > 2:
        q = stats.t.ppf(0.975, k - 2)
        half = q * np.sqrt(tau2 + se ** 2)
    else:
        half = np.nan
    return MetaResult(float(pooled), float(se), float(pooled - 1.96 * se), float(pooled + 1.96 * se),
                      float(z), float(p), float(tau2), float(i2), float(pooled - half), float(pooled + half), k)


def holm(pvals):
    p = np.asarray(pvals, float)
    order = np.argsort(p)
    m = len(p)
    adj = np.empty(m)
    running = 0.0
    for rank, i in enumerate(order):
        running = max(running, (m - rank) * p[i])
        adj[i] = min(1.0, running)
    return adj


def bh(pvals):
    p = np.asarray(pvals, float)
    m = len(p)
    order = np.argsort(p)[::-1]
    adj = np.empty(m)
    prev = 1.0
    for rank, i in enumerate(order):
        val = p[i] * m / (m - rank)
        prev = min(prev, val)
        adj[i] = min(1.0, prev)
    return adj


def format_p(p: float) -> str:
    """Exact P to 2 significant figures; below 1e-10 report as P < 1e-10 (protocol §8)."""
    if p < 1e-10:
        return "P < 1×10⁻¹⁰"
    if p < 0.001:
        m, e = f"{p:.1e}".split("e")
        return f"P = {m}×10^{int(e)}"
    return f"P = {p:.2g}"
