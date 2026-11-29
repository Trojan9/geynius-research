"""Feature sets and post-processing for downstream ML.

* :func:`metabolic_expression` - the "metabolic gene expression" control: raw
  expression of the Human-GEM genes only (the same genes the flux methods see, but
  without the network). Sample-wise ``log2(1 + TPM)``.
* :class:`FluxFeaturizer` - scikit-learn style ``fit``/``transform`` that drops
  blocked and zero-variance reactions and optionally aggregates fluxes into
  Human-GEM subsystems. Column filtering is a cross-sample step, so it must be
  ``fit`` on the training fold only and then applied to the test fold; the class
  enforces that by storing the kept columns at ``fit`` time.
"""

from __future__ import annotations

import cobra
import numpy as np
import pandas as pd

from .gpr import harmonise_expression


def model_genes(model: cobra.Model) -> list[str]:
    """Sorted gene IDs of the model (the column order of the expression control)."""
    return sorted(g.id for g in model.genes)


def metabolic_expression(
    expr: pd.DataFrame, model: cobra.Model, log1p: bool = True, gene_id: str = "auto"
) -> pd.DataFrame:
    """Expression of the model's genes only (samples x model genes, float32).

    Columns are aligned to every model gene in sorted order, so cohorts always share
    the same columns; genes absent from ``expr`` are ``NaN``. With ``log1p`` the
    values are ``log2(1 + TPM)`` (a per-value transform, no cross-sample step).
    """
    h = harmonise_expression(expr, model, gene_id=gene_id)
    out = h.reindex(columns=model_genes(model))
    if log1p:
        out = np.log2(1.0 + out.clip(lower=0))
    return out.astype(np.float32)


def subsystem_map(model: cobra.Model) -> pd.Series:
    """``reaction_id -> subsystem`` (empty subsystems become ``"Unassigned"``)."""
    return pd.Series(
        {r.id: (r.subsystem or "Unassigned") for r in model.reactions}, name="subsystem"
    )


def save_subsystem_map(model: cobra.Model, path: str) -> None:
    """Write the reaction to subsystem table (CSV) so features can be built without the model."""
    subsystem_map(model).rename_axis("reaction").reset_index().to_csv(path, index=False)


def aggregate_subsystems(
    fluxes: pd.DataFrame, subsystems: pd.Series, how: str = "sum_abs", exclude: tuple[str, ...] = ()
) -> pd.DataFrame:
    """Aggregate reaction fluxes into subsystem features (per sample).

    ``how``: ``"sum_abs"`` (total absolute flux, default), ``"mean_abs"`` or ``"sum"``
    (signed). Reactions missing from ``subsystems`` are grouped as ``"Unassigned"``.
    Rows that are all-NaN (failed samples) stay NaN.
    """
    sub = subsystems.reindex(fluxes.columns).fillna("Unassigned")
    keep = ~sub.isin(exclude)
    X = fluxes.loc[:, keep.to_numpy()]
    sub = sub[keep]
    vals = X.abs() if how in ("sum_abs", "mean_abs") else X
    agg = "mean" if how == "mean_abs" else "sum"
    out = vals.T.groupby(sub.to_numpy()).agg(agg).T
    failed = fluxes.isna().all(axis=1)
    out.loc[failed] = np.nan
    return out.astype(np.float32)


class FluxFeaturizer:
    """Fit-on-train flux post-processing.

    Parameters
    ----------
    level:
        ``"reaction"``, ``"subsystem"`` or ``"both"`` (columns prefixed ``rxn:``/``sub:``).
    subsystems:
        ``reaction -> subsystem`` Series (from :func:`subsystem_map`); required for
        subsystem features.
    blocked_tol:
        A reaction is "blocked" if ``max |v| <= blocked_tol`` over the training samples.
    variance_tol:
        Columns whose training variance is ``<= variance_tol`` are dropped.
    how:
        Subsystem aggregation (see :func:`aggregate_subsystems`).
    exclude_subsystems:
        Subsystems left out of the subsystem features (e.g.
        ``("Exchange/demand reactions",)``).
    """

    def __init__(
        self,
        level: str = "reaction",
        subsystems: pd.Series | None = None,
        blocked_tol: float = 1e-9,
        variance_tol: float = 1e-12,
        how: str = "sum_abs",
        exclude_subsystems: tuple[str, ...] = (),
    ):
        if level not in ("reaction", "subsystem", "both"):
            raise ValueError("level must be 'reaction', 'subsystem' or 'both'")
        if level != "reaction" and subsystems is None:
            raise ValueError("subsystem features need a `subsystems` mapping")
        self.level = level
        self.subsystems = subsystems
        self.blocked_tol = blocked_tol
        self.variance_tol = variance_tol
        self.how = how
        self.exclude_subsystems = tuple(exclude_subsystems)

    def _sub(self, X: pd.DataFrame) -> pd.DataFrame:
        return aggregate_subsystems(X, self.subsystems, self.how, self.exclude_subsystems)

    def fit(self, X: pd.DataFrame, y=None) -> FluxFeaturizer:
        """Learn which reaction / subsystem columns to keep from training fluxes."""
        ok = X.dropna(how="all")
        absmax = ok.abs().max(axis=0)
        var = ok.var(axis=0, ddof=0)
        rxn_keep = (absmax > self.blocked_tol) & (var > self.variance_tol)
        self.blocked_ = absmax.index[absmax <= self.blocked_tol].tolist()
        self.reactions_ = rxn_keep.index[rxn_keep].tolist()
        if self.level != "reaction":
            S = self._sub(ok)
            sv = S.var(axis=0, ddof=0)
            self.subsystems_ = sv.index[sv > self.variance_tol].tolist()
        return self

    def transform(self, X: pd.DataFrame) -> pd.DataFrame:
        """Apply the columns learnt in :meth:`fit` (float32)."""
        if not hasattr(self, "reactions_"):
            raise RuntimeError("call fit() first")
        parts = []
        if self.level in ("reaction", "both"):
            R = X.reindex(columns=self.reactions_).astype(np.float32)
            if self.level == "both":
                R = R.add_prefix("rxn:")
            parts.append(R)
        if self.level in ("subsystem", "both"):
            S = self._sub(X).reindex(columns=self.subsystems_)
            if self.level == "both":
                S = S.add_prefix("sub:")
            parts.append(S)
        return pd.concat(parts, axis=1) if len(parts) > 1 else parts[0]

    def fit_transform(self, X: pd.DataFrame, y=None) -> pd.DataFrame:
        return self.fit(X).transform(X)
