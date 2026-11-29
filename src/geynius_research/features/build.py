"""Simple derived feature blocks for the runner data contract (protocol §4)."""
from __future__ import annotations

import os
from pathlib import Path

import numpy as np
import pandas as pd

INPUTS = {"tcga": ("tcga_tpm.parquet", "tpm"), "cptac": ("cptac_tpm.parquet", "tpm"),
          "metabric": ("metabric_expr.parquet", "log2"), "ccle": ("ccle_tpm.parquet", "tpm")}


def build_rna(dataset: str, data: str | Path | None = None, overwrite: bool = False) -> Path:
    """features/<dataset>/rna.parquet = log2(TPM+1) (RNA-seq) or the log2 intensity as given (microarray)."""
    data = Path(data or os.environ.get("GEYNIUS_DATA", "data"))
    fname, scale = INPUTS[dataset]
    out = data / "features" / dataset / "rna.parquet"
    if out.exists() and not overwrite:
        return out
    out.parent.mkdir(parents=True, exist_ok=True)
    X = pd.read_parquet(data / "processed" / fname)
    X.index = X.index.astype(str)
    X.index.name = "sample_id"
    X = X.astype("float32")
    if scale == "tpm":
        X = np.log2(X + 1.0).astype("float32")
    X.to_parquet(out)
    return out
