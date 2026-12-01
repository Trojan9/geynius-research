"""Arm definitions and leakage-safe model pipelines (protocol §4-5).

Features are passed as one DataFrame whose columns are prefixed by block:
    clin__*  clinical       rna__*  log2(TPM+1) genes     met__*  Human-GEM genes
    flux__*  reaction fluxes        flux0__* shuffled-GPR fluxes
    path__*  pathway activities     emb__*   foundation-model embeddings
Every cross-sample transformation lives inside the sklearn Pipeline, so it is fitted
on the training fold only.
"""
from __future__ import annotations

import warnings

import numpy as np
import pandas as pd
from sklearn.compose import ColumnTransformer, make_column_selector
from sklearn.decomposition import PCA
from sklearn.base import BaseEstimator, TransformerMixin
from sklearn.impute import SimpleImputer
from sklearn.model_selection import GridSearchCV, StratifiedKFold
from sklearn.pipeline import Pipeline, make_pipeline
from sklearn.preprocessing import StandardScaler
from sksurv.linear_model import CoxnetSurvivalAnalysis
from sksurv.ensemble import RandomSurvivalForest

# Arm -> blocks used (clinical is always included, protocol §4)
ARMS = {
    "C": [],
    "R": ["rna"],
    "M": ["met"],
    "F": ["flux"],
    "F0": ["flux0"],
    "P": ["path"],
    "E": ["emb"],
    "E+F": ["emb", "flux"],
    "E+M": ["emb", "met"],
    "E+F0": ["emb", "flux0"],
}
PCA_BLOCKS = {"rna", "met", "flux", "flux0"}


class TopVariance(BaseEstimator, TransformerMixin):
    """Keep the k highest-variance columns, chosen on the training fold."""

    def __init__(self, k: int = 5000):
        self.k = k

    def fit(self, X, y=None):
        X = np.asarray(X, float)
        k = min(self.k, X.shape[1])
        self.idx_ = np.argsort(np.nanvar(X, axis=0))[::-1][:k]
        return self

    def transform(self, X):
        return np.asarray(X, float)[:, self.idx_]


def _block_pipe(block: str, n_comp: int, top_var: int):
    steps = [SimpleImputer(strategy="median")]
    if block == "rna":
        steps.append(TopVariance(top_var))
    steps.append(StandardScaler())
    if block in PCA_BLOCKS and n_comp:  # n_comp=None -> no-PCA sensitivity analysis (amendment A1)
        steps.append(_SafePCA(n_comp))
        steps.append(StandardScaler())
    return make_pipeline(*steps)


class _SafePCA(BaseEstimator, TransformerMixin):
    """PCA whose component count is capped by the training fold's rank (small learning-curve folds)."""

    def __init__(self, n_components: int = 50):
        self.n_components = n_components

    def fit(self, X, y=None):
        k = max(1, min(self.n_components, X.shape[0] - 1, X.shape[1]))
        self.pca_ = PCA(n_components=k, random_state=0).fit(X)
        return self

    def transform(self, X):
        return self.pca_.transform(X)


def build_preprocessor(arm: str, n_comp: int = 50, top_var: int = 5000) -> ColumnTransformer:
    transformers = [("clin", make_pipeline(SimpleImputer(strategy="median"), StandardScaler()),
                     make_column_selector(pattern=r"^clin__"))]
    for b in ARMS[arm]:
        transformers.append((b, _block_pipe(b, n_comp, top_var), make_column_selector(pattern=rf"^{b}__")))
    return ColumnTransformer(transformers, remainder="drop")


def select_columns(X: pd.DataFrame, arm: str) -> pd.DataFrame:
    keep = ["clin"] + ARMS[arm]
    return X[[c for c in X.columns if c.split("__", 1)[0] in keep]]


class CoxnetTuned(BaseEstimator):
    """Elastic-net Cox with (l1_ratio, alpha) chosen by inner stratified CV on the training fold.

    One regularisation path is fitted per l1_ratio per inner fold, on a fixed alpha grid taken from a
    path fitted on the whole training fold. The best pair (mean inner C-index) is then refitted on the full fold.
    """

    def __init__(self, l1_ratios=(0.1, 0.5, 0.9, 1.0), n_alphas=50, alpha_min_ratio=0.01, inner_folds=3, seed=0,
                 n_unpenalised=0):
        self.n_unpenalised = n_unpenalised  # leading columns left unpenalised (post-hoc clinical sensitivity)
        self.l1_ratios = l1_ratios
        self.n_alphas = n_alphas
        self.alpha_min_ratio = alpha_min_ratio
        self.inner_folds = inner_folds
        self.seed = seed

    def _path(self, X, y, l1, alphas=None):
        """Fit a regularisation path. If small alphas are numerically unstable (p >> n), the path is
        truncated (given alphas) or its lower end raised (generated alphas) until it fits."""
        ratio = self.alpha_min_ratio
        for _ in range(6):
            m = CoxnetSurvivalAnalysis(l1_ratio=l1, alphas=alphas, n_alphas=self.n_alphas,
                                       alpha_min_ratio=ratio, max_iter=100000, fit_baseline_model=False,
                                       penalty_factor=self._pf(X.shape[1]))
            try:
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore")
                    return m.fit(X, y)
            except ArithmeticError:
                if alphas is not None:
                    if len(alphas) <= 2:
                        raise
                    alphas = alphas[: max(2, int(len(alphas) * 0.7))]
                else:
                    ratio = min(0.5, ratio * 3)
        raise ArithmeticError("Coxnet path failed after retries")

    def _pf(self, p):
        if not self.n_unpenalised:
            return None
        pf = np.ones(p)
        pf[: self.n_unpenalised] = getattr(self, "clin_pf_", 0.0)
        return pf

    def _fit_plain_cox(self, X, y):
        """Every column unpenalised (clinical-only arm): ordinary Cox, with a tiny ridge only if it fails."""
        from sksurv.linear_model import CoxPHSurvivalAnalysis
        for a in (0.0, 1e-4, 1e-2, 1e-1):
            try:
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore")
                    self.model_ = CoxPHSurvivalAnalysis(alpha=a, ties="breslow", n_iter=200).fit(X, y)
                if np.all(np.isfinite(self.model_.coef_)):
                    break
            except (ArithmeticError, ValueError, np.linalg.LinAlgError):
                continue
        self.plain_, self.alpha_, self.l1_ratio_, self.inner_score_ = True, a, None, np.nan
        return self

    def fit(self, X, y):
        from sksurv.metrics import concordance_index_censored
        X = np.asarray(X, float)
        self.plain_ = False
        if self.n_unpenalised and self.n_unpenalised >= X.shape[1]:
            return self._fit_plain_cox(X, y)
        if not self.n_unpenalised:
            return self._fit_tuned(X, y)
        # Unpenalised clinical covariates can diverge when one (nearly) separates events, e.g. a stage
        # level with no deaths. Then fall back to a small clinical penalty, recorded per fold.
        levels = (0.0, 0.01, 0.1)
        for lv in levels:
            self.clin_pf_ = lv
            try:
                return self._fit_tuned(X, y)
            except (RuntimeError, ArithmeticError):
                if lv == levels[-1]:
                    raise

    def _fit_tuned(self, X, y):
        from sksurv.metrics import concordance_index_censored
        n_ev = int(y["event"].sum())
        k = min(self.inner_folds, max(2, n_ev // 5))
        skf = StratifiedKFold(k, shuffle=True, random_state=self.seed)
        best = (-np.inf, None, None, None)
        for l1 in self.l1_ratios:
            try:
                alphas = self._path(X, y, l1).alphas_
            except Exception:  # noqa: BLE001
                continue
            scores = np.full((k, len(alphas)), np.nan)
            for i, (tr, va) in enumerate(skf.split(X, y["event"].astype(int))):
                try:
                    m = self._path(X[tr], y[tr], l1, alphas=alphas)
                except Exception:  # noqa: BLE001
                    continue
                for j, a in enumerate(m.alphas_):
                    r = m.predict(X[va], alpha=a)
                    if np.allclose(r, r[0]):
                        scores[i, j] = 0.5
                    else:
                        scores[i, j] = concordance_index_censored(y["event"][va], y["time"][va], r)[0]
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                mean = np.nanmean(scores, axis=0)
            if np.all(np.isnan(mean)):
                continue
            j = int(np.nanargmax(mean))
            if mean[j] > best[0]:
                best = (mean[j], l1, j, alphas)
        self.inner_score_, self.l1_ratio_, j, alphas = best
        if self.l1_ratio_ is None:
            raise RuntimeError("Coxnet: every l1_ratio path failed on this fold")
        # Refit along the path (warm starts) down to the chosen alpha; step back if numerically unstable.
        while True:
            m = CoxnetSurvivalAnalysis(l1_ratio=self.l1_ratio_, alphas=alphas[: j + 1], max_iter=100000,
                                       fit_baseline_model=True, penalty_factor=self._pf(X.shape[1]))
            try:
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore")
                    self.model_ = m.fit(X, y)
                break
            except ArithmeticError:
                if j == 0:
                    raise
                j -= 1
        self.alpha_ = float(alphas[j])
        return self

    def predict(self, X):
        if getattr(self, "plain_", False):
            return self.model_.predict(np.asarray(X, float))
        return self.model_.predict(np.asarray(X, float), alpha=self.alpha_)

    def predict_survival_function(self, X):
        if getattr(self, "plain_", False):
            return self.model_.predict_survival_function(np.asarray(X, float))
        return self.model_.predict_survival_function(np.asarray(X, float), alpha=self.alpha_)

    @property
    def best_params_(self):
        out = {"l1_ratio": self.l1_ratio_, "alpha": self.alpha_, "inner_c": self.inner_score_}
        if self.n_unpenalised:
            out["clinical_penalty_factor"] = 0.0 if getattr(self, "plain_", False) else getattr(self, "clin_pf_", 0.0)
        return out


class ClinicalUnpenalised(Pipeline):
    """Post-hoc sensitivity (amendment A8): clinical covariates enter the Cox model unpenalised.

    The preprocessor puts the clinical block first, so after it is fitted the number of clinical
    output columns (after imputation drops empty ones) is the number of leading unpenalised columns.
    """

    def fit(self, X, y=None, **kw):
        pre, cox = self.named_steps["pre"], self.named_steps["cox"]
        Xt = pre.fit_transform(X, y)
        sl = pre.output_indices_["clin"]
        assert sl.start == 0, "clinical block must come first"
        cox.set_params(n_unpenalised=sl.stop - sl.start)
        cox.fit(Xt, y)
        return self


def coxnet_model(arm: str, cfg: dict, seed: int = 0) -> Pipeline:
    m = cfg["models"]["coxnet"]
    cls = ClinicalUnpenalised if m.get("unpenalise_clinical") else Pipeline
    return cls([
        ("pre", build_preprocessor(arm, cfg["preprocess"]["pca_components"], cfg["preprocess"]["rna_top_var_genes"])),
        ("cox", CoxnetTuned(tuple(m["l1_ratio"]), m["n_alphas"], m["alpha_min_ratio"], cfg["cv"]["inner_folds"], seed)),
    ])


def rsf_search(arm: str, cfg: dict, n_events: int, seed: int = 0):
    m = cfg["models"]["rsf"]
    pipe = Pipeline([
        ("pre", build_preprocessor(arm, cfg["preprocess"]["pca_components"], cfg["preprocess"]["rna_top_var_genes"])),
        ("rsf", RandomSurvivalForest(n_estimators=m["n_estimators"][0], random_state=seed, n_jobs=4)),
    ])
    grid = {"rsf__min_samples_leaf": m["min_samples_leaf"], "rsf__max_features": m["max_features"]}
    cv = _EventStratifiedCV(n_splits=min(cfg["cv"]["inner_folds"], max(2, n_events // 5)), seed=seed)
    return GridSearchCV(pipe, grid, cv=cv, error_score=np.nan, n_jobs=1)


class _EventStratifiedCV:
    """Inner CV stratified by event indicator of a structured survival array."""

    def __init__(self, n_splits: int = 3, seed: int = 0):
        self.n_splits = n_splits
        self.seed = seed

    def split(self, X, y, groups=None):
        skf = StratifiedKFold(self.n_splits, shuffle=True, random_state=self.seed)
        return skf.split(np.zeros(len(y)), y["event"].astype(int))

    def get_n_splits(self, *a, **k):
        return self.n_splits


def fit_predict(model, X_train, y_train, X_test):
    """Fit a model (Pipeline or GridSearchCV) and return (risk, survival functions or None, chosen params)."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        model.fit(X_train, y_train)
    est = getattr(model, "best_estimator_", model)
    risk = est.predict(X_test)
    try:
        surv = est.predict_survival_function(X_test)
    except Exception:  # noqa: BLE001 - degenerate folds can lack a baseline hazard
        surv = None
    if hasattr(model, "best_params_"):
        params = model.best_params_
    else:
        params = est.steps[-1][1].best_params_ if hasattr(est.steps[-1][1], "best_params_") else {}
    return risk, surv, params
