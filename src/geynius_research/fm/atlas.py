"""BulkFormer-Atlas (Kang et al., Cell Systems 2026; KangBoming/BulkFormer, MIT).

We use the official package for weight download/verification, model loading and input
preparation (`prepare_atlas_input`, input_scale="tpm" -> log2(TPM+1) on the 41,623-gene
normalisation axis, then the 22,636 coding positions; unavailable genes = -10).

Input panel. Atlas encodes a CLS token plus a fixed panel of up to 4,096 coding genes that must
be observed in every sample. The official rule (`select_variable_genes`) takes the 4,096
highest-variance observed genes, with stable tie-breaking, in vocabulary order. We apply that
rule ONCE, label-free, with variance computed on the TCGA development matrix and restricted to
genes observed in every sample of every dataset to be embedded (TCGA, CPTAC, METABRIC, CCLE), and
reuse the same panel for all datasets. One shared panel is needed so that a model trained on TCGA
embeddings can be applied to CPTAC/METABRIC embeddings. Selection uses no outcome data, but it is
transductive with respect to TCGA test folds; this is disclosed (the authors' PRIMO protocol made
the same choice) and a training-fold panel is a possible sensitivity analysis.

Readouts: "cls" = native CLS output before the projection head (the authors' sample feature);
"mean" = mean of the panel-gene output tokens (our addition, for symmetry with BulkRNABert).
"""
from __future__ import annotations

import json
import logging
import shutil
from pathlib import Path

import numpy as np

from .registry import get

log = logging.getLogger(__name__)
SPEC = get("bulkformer_atlas")


def ensure_weights(local_dir: Path, cache_dir: Path | None = None) -> Path:
    """Weights in `local_dir` (fast disk), downloading once and caching a copy on Drive."""
    from bulkformer import download_model
    from bulkformer.inference import verify_bundle

    local_dir = Path(local_dir)
    try:
        verify_bundle(local_dir, "atlas")
        return local_dir
    except Exception:
        pass
    if cache_dir is not None and (Path(cache_dir) / "model.pt").exists():
        log.info("Copying BulkFormer-Atlas weights from Drive cache %s", cache_dir)
        shutil.copytree(cache_dir, local_dir, dirs_exist_ok=True)
        try:
            verify_bundle(local_dir, "atlas")
            return local_dir
        except Exception as e:  # corrupted cache: re-download
            log.warning("Drive cache failed verification (%s); downloading again", e)
    log.info("Downloading BulkFormer-Atlas (~970 MB) from the authors' Google Drive release")
    download_model("atlas", model_dir=local_dir)  # sha256-verified by the package
    if cache_dir is not None:
        Path(cache_dir).mkdir(parents=True, exist_ok=True)
        shutil.copytree(local_dir, cache_dir, dirs_exist_ok=True)
        log.info("Cached weights on Drive at %s", cache_dir)
    return local_dir


def load(local_dir: Path, device: str):
    from bulkformer import load_atlas
    model, vocab, norm_vocab = load_atlas(local_dir, device=device)
    manifest = json.loads((Path(local_dir) / "manifest.json").read_text())
    return model, vocab, norm_vocab, manifest


def prepare(df, vocab, norm_vocab):
    """samples x Ensembl (linear TPM, NaN = unavailable) -> (n x 22,636 float32, coverage frame)."""
    from bulkformer import prepare_atlas_input
    return prepare_atlas_input(df, vocab, norm_vocab, input_scale="tpm")


class PanelAccumulator:
    """Streaming version of bulkformer.select_variable_genes (identical selection rule).

    `observe(x)` records which genes are observed (>= 0) in every sample of any dataset;
    `add_variance(x)` accumulates float64 sums for the variance source (TCGA).
    """

    def __init__(self, n_genes: int):
        self.observed = np.ones(n_genes, dtype=bool)
        self.n = 0
        self.s1 = np.zeros(n_genes)
        self.s2 = np.zeros(n_genes)

    def observe(self, x: np.ndarray) -> None:
        self.observed &= (x >= 0).all(axis=0)

    def add_variance(self, x: np.ndarray) -> None:
        self.observe(x)
        xd = np.where(x >= 0, x, 0).astype(np.float64)
        self.n += len(x)
        self.s1 += xd.sum(0)
        self.s2 += (xd * xd).sum(0)

    def select(self, n_genes: int = 4096) -> np.ndarray:
        if self.n < 2:
            raise ValueError("need at least two samples for variance")
        mean = self.s1 / self.n
        var = np.maximum(self.s2 / self.n - mean * mean, 0.0)  # population variance, as np.var
        available = np.flatnonzero(self.observed)
        v = var[available]
        available, v = available[v > 0], v[v > 0]
        if len(available) < n_genes:
            raise ValueError(f"only {len(available)} observed variable genes; need {n_genes}")
        order = np.lexsort((available, -v))
        return np.sort(available[order[:n_genes]])


def embed(model, x: np.ndarray, panel: np.ndarray, device, precision: str = "fp32") -> dict:
    """Mirror of bulkformer.extract_atlas for one batch; also returns the token mean."""
    import torch
    if (x[:, panel] < 0).any():
        raise ValueError("Atlas panel genes must be observed in every sample")
    n_genes = model.num_genes
    ids = torch.as_tensor(np.r_[n_genes, panel], dtype=torch.long, device=device)
    vals = torch.as_tensor(np.ascontiguousarray(x[:, panel]), dtype=torch.float32, device=device)
    vals = torch.cat([vals.new_zeros(len(vals), 1), vals], dim=1)
    gene_ids = ids[None].expand(len(vals), -1)
    mask = torch.ones_like(gene_ids, dtype=torch.bool)
    if precision == "fp32":
        ctx = torch.autocast(device_type=device.type, enabled=False)
    else:
        dtype = torch.bfloat16 if precision == "bf16" else torch.float16
        ctx = torch.autocast(device_type=device.type, dtype=dtype)
    with torch.inference_mode(), ctx:
        hidden = model.encode(gene_ids, vals, mask)
    hidden = hidden.float()
    return {"cls": hidden[:, 0].cpu().numpy(), "mean": hidden[:, 1:].mean(dim=1).cpu().numpy()}
