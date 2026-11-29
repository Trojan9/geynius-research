"""Cheap, local, non-foundation-model feature baselines (protocol arms R, M and P).

1. `PCAFeatures`: sklearn transformer for arms R (all protein-coding genes) and M (Human-GEM
   genes only). log2(TPM+1) -> top-k genes by variance -> centring -> PCA. EVERY step is fitted
   in `fit` (training fold only) and re-applied in `transform`, so it is fold-safe inside a
   sklearn Pipeline / the nested CV.

2. Pathway activity (arm P, knowledge-based but non-mechanistic control), computed sample-wise
   (no cross-sample statistics, so computing it once for all samples is fold-safe):
   * PROGENy (Schubert et al., Nat Commun 2018): 14 pathways, top-500 footprint genes, scored
     with a univariate linear model per sample (decoupler's `ulm`: t-value of the slope of
     expression on footprint weight across genes).
   * MSigDB Hallmark (Liberzon et al., Cell Syst 2015): 50 gene sets, scored with single-sample
     GSEA (Barbie et al., Nature 2009; GSVA `ssgsea`, alpha = 0.25, no between-sample
     normalisation).
   Networks come from decoupler-py / OmniPath when available (`pip install decoupler`) and are
   cached as CSV (with sha256) so that later runs are identical and work offline. The scoring
   itself is implemented here in numpy, so results do not depend on the decoupler version.
"""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.base import BaseEstimator, TransformerMixin
from sklearn.decomposition import PCA


# ------------------------------------------------------------------------------------------
# 1. PCA baseline
# ------------------------------------------------------------------------------------------
class PCAFeatures(BaseEstimator, TransformerMixin):
    """log2(TPM+1) -> top-`n_top_genes` by training variance -> centre (optionally scale) -> PCA.

    Parameters
    ----------
    n_components : int, default 50 (protocol §4).
    n_top_genes : int or None, default 5000. None keeps every gene.
    genes : list of column names to restrict to before variance filtering (arm M: Human-GEM
        genes); None = all columns.
    log_transform : apply log2(x + log_offset) first (inputs are linear TPM).
    scale : divide by the training standard deviation as well as centring.
    random_state : seed for randomized SVD solvers.

    Accepts a DataFrame (columns = genes) or an ndarray. Genes with any missing value in the
    training data are dropped; at transform time, missing values in kept genes are imputed with
    the training mean (i.e. contribute 0 after centring).
    """

    def __init__(self, n_components: int = 50, n_top_genes: int | None = 5000, genes=None,
                 log_transform: bool = True, log_offset: float = 1.0, scale: bool = False,
                 random_state: int = 0):
        self.n_components = n_components
        self.n_top_genes = n_top_genes
        self.genes = genes
        self.log_transform = log_transform
        self.log_offset = log_offset
        self.scale = scale
        self.random_state = random_state

    def _matrix(self, X, fitting: bool):
        if isinstance(X, pd.DataFrame):
            if fitting:
                cols = X.columns if self.genes is None else X.columns.intersection(pd.Index(self.genes))
                self.input_columns_ = cols
            else:
                missing = self.input_columns_.difference(X.columns)
                if len(missing):
                    X = X.reindex(columns=X.columns.union(missing))
            A = X[self.input_columns_].to_numpy(np.float64)
        else:
            A = np.asarray(X, dtype=np.float64)
            if fitting:
                self.input_columns_ = None
        if self.log_transform:
            A = np.log2(np.clip(A, 0, None) + self.log_offset)
        return A

    def fit(self, X, y=None):
        A = self._matrix(X, fitting=True)
        complete = ~np.isnan(A).any(axis=0)
        var = np.where(complete, np.nanvar(A, axis=0), -np.inf)
        n_complete = int(complete.sum())
        k = n_complete if self.n_top_genes is None else min(self.n_top_genes, n_complete)
        order = np.lexsort((np.arange(A.shape[1]), -var))  # stable: ties by column order
        self.gene_idx_ = np.sort(order[:k])
        A = A[:, self.gene_idx_]
        self.mean_ = A.mean(axis=0)
        self.scale_ = A.std(axis=0, ddof=1) if self.scale else np.ones(A.shape[1])
        self.scale_[self.scale_ == 0] = 1.0
        Z = (A - self.mean_) / self.scale_
        n_comp = min(self.n_components, Z.shape[0] - 1, Z.shape[1])
        self.pca_ = PCA(n_components=n_comp, svd_solver="full", random_state=self.random_state)
        self.pca_.fit(Z)
        if isinstance(X, pd.DataFrame):
            self.selected_genes_ = list(self.input_columns_[self.gene_idx_])
        return self

    def transform(self, X):
        A = self._matrix(X, fitting=False)[:, self.gene_idx_]
        A = np.where(np.isnan(A), self.mean_, A)
        Z = (A - self.mean_) / self.scale_
        out = self.pca_.transform(Z)
        if isinstance(X, pd.DataFrame):
            return pd.DataFrame(out, index=X.index,
                                columns=[f"pc_{i + 1:02d}" for i in range(out.shape[1])])
        return out

    def get_feature_names_out(self, input_features=None):
        return np.array([f"pc_{i + 1:02d}" for i in range(self.pca_.n_components_)])


# ------------------------------------------------------------------------------------------
# 2. Pathway activity
# ------------------------------------------------------------------------------------------
def _sha(df: pd.DataFrame) -> str:
    return hashlib.sha256(df.to_csv(index=False).encode()).hexdigest()


def load_network(name: str, cache_dir: str | Path, organism: str = "human") -> pd.DataFrame:
    """Return a long network (source, target, weight) for 'progeny' or 'hallmark'.

    Uses the cached CSV if present; otherwise fetches it through decoupler-py (v1 or v2 API) and
    caches it with a sidecar JSON holding decoupler's version and the table's sha256.
    """
    cache_dir = Path(cache_dir)
    csv = cache_dir / f"net_{name}_{organism}.csv"
    if csv.exists():
        return pd.read_csv(csv)
    try:
        import decoupler as dc
    except ImportError as e:
        raise ImportError("Install decoupler (`pip install decoupler`) or provide a cached "
                          f"network at {csv}") from e
    if name == "progeny":
        if hasattr(dc, "op") and hasattr(dc.op, "progeny"):          # decoupler >= 2
            net = dc.op.progeny(organism=organism, top=500)
        else:                                                         # decoupler 1.x
            net = dc.get_progeny(organism=organism, top=500)
    elif name == "hallmark":
        if hasattr(dc, "op") and hasattr(dc.op, "hallmark"):
            net = dc.op.hallmark(organism=organism)
        else:
            net = dc.get_resource("MSigDB", organism=organism)
            net = net[net["collection"] == "hallmark"].rename(columns={"geneset": "source",
                                                                      "genesymbol": "target"})
        net = net.assign(weight=1.0)
    else:
        raise ValueError("name must be 'progeny' or 'hallmark'")
    net = net[["source", "target", "weight"]].drop_duplicates(["source", "target"])
    net = net.sort_values(["source", "target"]).reset_index(drop=True)
    cache_dir.mkdir(parents=True, exist_ok=True)
    net.to_csv(csv, index=False)
    meta = {"decoupler_version": getattr(dc, "__version__", "?"), "sha256": _sha(net),
            "n_sources": int(net["source"].nunique()), "n_edges": int(len(net))}
    csv.with_suffix(".json").write_text(json.dumps(meta, indent=2) + "\n")
    return net


def to_symbols(expr: pd.DataFrame, gene_table: pd.DataFrame, id_col: str = "ensembl_gene_id",
               symbol_col: str = "hgnc_symbol") -> pd.DataFrame:
    """Rename Ensembl columns to HGNC symbols (data/processed/genes_protein_coding.tsv);
    duplicate symbols are averaged."""
    m = dict(zip(gene_table[id_col].astype(str), gene_table[symbol_col].astype(str)))
    keep = [c for c in expr.columns if c in m]
    out = expr[keep].copy()
    out.columns = [m[c] for c in keep]
    if out.columns.duplicated().any():
        out = out.T.groupby(level=0).mean().T
    return out


def _weight_matrix(net: pd.DataFrame, genes: pd.Index, min_size: int):
    net = net[net["target"].isin(genes)]
    sizes = net.groupby("source").size()
    sources = sizes.index[sizes >= min_size]
    net = net[net["source"].isin(sources)]
    W = (net.pivot_table(index="target", columns="source", values="weight", aggfunc="first")
         .reindex(index=genes, columns=sources).fillna(0.0))
    return W


def ulm_scores(log_expr: pd.DataFrame, net: pd.DataFrame, min_size: int = 5) -> pd.DataFrame:
    """Univariate linear model per sample and source: t-value of the slope of expression on
    footprint weight across all genes (decoupler `ulm`). Sample-wise."""
    genes = log_expr.columns
    W = _weight_matrix(net, genes, min_size)
    X = W.to_numpy(np.float64)                     # genes x sources
    Y = log_expr.to_numpy(np.float64)              # samples x genes
    if np.isnan(Y).any():
        raise ValueError("NaNs in expression: drop or impute genes first")
    n = X.shape[0]
    Xc = X - X.mean(axis=0)
    Yc = Y - Y.mean(axis=1, keepdims=True)
    sxx = (Xc ** 2).sum(axis=0)                     # sources
    sxy = Yc @ Xc                                   # samples x sources
    syy = (Yc ** 2).sum(axis=1, keepdims=True)
    beta = sxy / sxx
    resid = np.clip(syy - beta * sxy, 1e-300, None) / (n - 2)
    t = beta / np.sqrt(resid / sxx)
    return pd.DataFrame(t, index=log_expr.index, columns=W.columns)


def ssgsea_scores(log_expr: pd.DataFrame, net: pd.DataFrame, alpha: float = 0.25,
                  min_size: int = 5) -> pd.DataFrame:
    """Single-sample GSEA (GSVA method='ssgsea', ssgsea.norm=FALSE). Sample-wise.

    For each sample genes are ranked by expression (highest first); the enrichment score is the
    sum over positions of [P_hit - P_miss], with hits weighted by |rank|^alpha.
    """
    genes = log_expr.columns
    W = (_weight_matrix(net, genes, min_size) != 0).astype(np.float64)
    S = W.to_numpy()                                # genes x sets (0/1)
    n_in = S.sum(axis=0)
    n = S.shape[0]
    Y = log_expr.to_numpy(np.float64)
    out = np.empty((Y.shape[0], S.shape[1]))
    for i in range(Y.shape[0]):
        y = Y[i]
        order = np.argsort(-y, kind="stable")
        ranks = np.empty(n)
        ranks[np.argsort(y, kind="stable")] = np.arange(1, n + 1)   # 1 = lowest, n = highest
        w = ranks[order] ** alpha                                   # weights in decreasing order
        hit = S[order] * w[:, None]
        p_hit = np.cumsum(hit, axis=0) / hit.sum(axis=0)
        p_miss = np.cumsum(1.0 - S[order], axis=0) / (n - n_in)
        out[i] = (p_hit - p_miss).sum(axis=0)
    return pd.DataFrame(out, index=log_expr.index, columns=W.columns)


def pathway_activity(expr_tpm: pd.DataFrame, gene_table: pd.DataFrame, cache_dir: str | Path,
                     which=("progeny", "hallmark"), networks: dict | None = None,
                     already_log: bool = False) -> pd.DataFrame:
    """Arm P features from linear TPM (samples x Ensembl IDs).

    Returns samples x (14 PROGENy + 50 Hallmark) columns prefixed 'progeny_' / 'hallmark_'.
    `networks` may supply {'progeny': df, 'hallmark': df} directly (tests, offline use).
    `already_log=True` for log-scale inputs such as METABRIC log2 microarray intensities (no
    cross-platform harmonisation is needed: both scores are computed within each sample).
    Genes with any missing value are dropped (the gene set is dataset-specific; the number of
    genes used is stored in `.attrs['n_genes']`).
    """
    sym = to_symbols(expr_tpm, gene_table)
    sym = sym.loc[:, ~sym.isna().any(axis=0)]
    log_expr = sym if already_log else np.log2(sym.clip(lower=0) + 1.0)
    parts = []
    for name in which:
        net = (networks or {}).get(name)
        if net is None:
            net = load_network(name, cache_dir)
        if name == "progeny":
            sc = ulm_scores(log_expr, net)
        else:
            sc = ssgsea_scores(log_expr, net)
        parts.append(sc.add_prefix(f"{name}_"))
    out = pd.concat(parts, axis=1).astype(np.float32)
    out.columns.name = None
    out.attrs["n_genes"] = int(log_expr.shape[1])
    return out


def write_path_features(datasets=("tcga", "cptac", "metabric", "ccle"), data=None, drive=None,
                        cache_dir=None) -> dict:
    """Compute arm P for each dataset and write $GEYNIUS_DATA/features/<dataset>/path.parquet
    (index sample_id as str, float32) plus path.json provenance. Inputs are located with
    geynius_research.fm.inputs.find_input (Drive inputs/ or data/processed/)."""
    import os
    from geynius_research.fm import inputs as I

    data = Path(data or os.environ.get("GEYNIUS_DATA") or I.project_root(drive) / "data")
    os.environ.setdefault("GEYNIUS_DATA", str(data))
    cache_dir = Path(cache_dir or data / "raw" / "networks")
    cands = [data / "processed" / "genes_protein_coding.tsv"]
    if drive or os.environ.get("GEYNIUS_DRIVE"):
        cands.append(I.project_root(drive) / "inputs" / "genes_protein_coding.tsv")
    gt_path = next((p for p in cands if p.exists()), None)
    if gt_path is None:
        raise FileNotFoundError("genes_protein_coding.tsv not found (written by scripts/data)")
    gene_table = pd.read_csv(gt_path, sep="\t")
    written = {}
    for d in datasets:
        src = I.find_input(d, drive)
        if src is None:
            raise FileNotFoundError(f"input for {d} not found; run notebook 01 or scripts/data")
        src_sha = I.sha256(src)
        expr = I.read_matrix(src)
        out = pathway_activity(expr, gene_table, cache_dir, already_log=(d == "metabric"))
        out.index = out.index.astype(str)
        out.index.name = "sample_id"
        dest = data / "features" / d / "path.parquet"
        dest.parent.mkdir(parents=True, exist_ok=True)
        tmp = dest.with_name(dest.name + ".partial")
        out.to_parquet(tmp, compression="zstd")
        tmp.replace(dest)
        nets = {}
        for n in ("progeny", "hallmark"):
            j = cache_dir / f"net_{n}_human.json"
            nets[n] = json.loads(j.read_text()) if j.exists() else None
        (dest.with_suffix(".json")).write_text(json.dumps({
            "dataset": d, "shape": list(out.shape), "input": str(src),
            "input_sha256": src_sha, "n_genes_used": out.attrs.get("n_genes"),
            "scale": "log2 microarray intensity" if d == "metabric" else "log2(TPM+1)",
            "methods": {"progeny": "ULM t-value, top-500 footprint", "hallmark": "ssGSEA alpha=0.25"},
            "networks": nets}, indent=2) + "\n")
        written[d] = str(dest)
    return written
