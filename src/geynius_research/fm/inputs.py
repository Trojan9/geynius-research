"""Locate, (re)build and fingerprint the expression matrices used for FM embedding.

Look-up order for `<name>.parquet` (samples x Ensembl IDs without version, float32):
  1. $GEYNIUS_DRIVE/geynius-research/inputs/<name>.parquet      (placed by hand or by the founder)
  2. $GEYNIUS_DRIVE/geynius-research/data/processed/<name>.parquet (written by scripts/data)
  3. Build it with the Data department's pipeline (scripts/data/fetch_all.py --only <step>),
     run from a local copy of the code with GEYNIUS_DATA on local disk; fetch_all copies the
     result (sha256-verified) to $GEYNIUS_DRIVE/geynius-research/data/processed/ so later runs
     reuse it. Preprocessing is therefore identical on the laptop and on Colab:
     GENCODE v36 protein-coding genes, Ensembl IDs without version, linear TPM float32,
     primary tumour, one sample per patient (METABRIC: log2 microarray intensity).

Platform harmonisation (METABRIC only): Illumina HT-12 log2 intensities are not TPM. Both FMs
were pretrained on RNA-seq, so each METABRIC sample is quantile-mapped onto the reference
distribution of log2(TPM+1) in TCGA-BRCA (mean of sorted profiles over the shared genes) and
back-transformed to pseudo-TPM. This is sample-wise and label-free, so it is fold-safe; it is
recorded in the run manifest. Set `metabric_mode="none"` to disable (sensitivity analysis).
"""
from __future__ import annotations

import hashlib
import json
import logging
import os
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

log = logging.getLogger(__name__)

DATASETS = {  # dataset key -> (file name, scripts/data/fetch_all.py step, value type)
    "tcga": ("tcga_tpm.parquet", "tcga", "tpm"),
    "cptac": ("cptac_tpm.parquet", "cptac", "tpm"),
    "metabric": ("metabric_expr.parquet", "metabric", "log2_microarray"),
    "ccle": ("ccle_tpm.parquet", "depmap", "tpm"),
}


def sha256(path: str | Path, chunk: int = 1 << 23) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(chunk), b""):
            h.update(b)
    return h.hexdigest()


def project_root(drive: str | Path | None = None) -> Path:
    drive = drive or os.environ.get("GEYNIUS_DRIVE")
    if not drive:
        raise RuntimeError("Set GEYNIUS_DRIVE (the folder that contains 'geynius-research')")
    return Path(drive).expanduser() / "geynius-research"


def find_input(dataset: str, drive=None) -> Path | None:
    fname = DATASETS[dataset][0]
    cands = []
    if drive or os.environ.get("GEYNIUS_DRIVE"):
        root = project_root(drive)
        cands += [root / "inputs" / fname, root / "data" / "processed" / fname]
    if os.environ.get("GEYNIUS_DATA"):  # laptop: ./data/processed via GEYNIUS_DATA=data
        cands.append(Path(os.environ["GEYNIUS_DATA"]).expanduser() / "processed" / fname)
    for p in cands:
        if p.exists() and p.stat().st_size > 0:
            return p
    return None


def build_with_data_pipeline(datasets: list[str], code_dir: str | Path, drive=None,
                             work_dir: str | Path = "/content/geynius-build") -> None:
    """Run the Data department's fetch_all.py for the missing datasets (see module doc)."""
    code_dir = Path(code_dir)
    script = code_dir / "scripts" / "data" / "fetch_all.py"
    if not script.exists():
        raise FileNotFoundError(f"{script} not found: sync the code to Drive first "
                                "(scripts/sync_to_drive.sh on the laptop)")
    work = Path(work_dir)
    run_code = work / "code"
    if run_code.exists():
        shutil.rmtree(run_code)
    # local copy: the pipeline writes provenance into <code>/docs/data, keep Drive's mirror clean
    shutil.copytree(code_dir, run_code, ignore=shutil.ignore_patterns(
        "data", "results", ".git", "__pycache__", "*.egg-info", ".venv"))
    env = dict(os.environ)
    env["GEYNIUS_DATA"] = str(work / "data")
    env["GEYNIUS_DRIVE"] = str(project_root(drive).parent)
    steps = [DATASETS[d][1] for d in datasets]
    cmd = [sys.executable, str(run_code / "scripts" / "data" / "fetch_all.py"), "--only", *steps]
    log.info("Building missing inputs with the data pipeline: %s", " ".join(cmd))
    proc = subprocess.Popen(cmd, cwd=run_code, env=env, stdout=subprocess.PIPE,
                            stderr=subprocess.STDOUT, text=True, bufsize=1)
    for line in proc.stdout:
        log.info("[data] %s", line.rstrip())
    if proc.wait() != 0:
        raise RuntimeError(f"data pipeline failed (exit {proc.returncode}); see log above")
    prov = run_code / "docs" / "data" / "downloads.json"
    if prov.exists():  # keep the provenance of what Colab downloaded, for the lead
        dest = project_root(drive) / "logs" / "data_provenance_colab.json"
        dest.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(prov, dest)


def ensure_inputs(datasets: list[str], code_dir: str | Path, drive=None,
                  work_dir: str | Path = "/content/geynius-build") -> dict[str, Path]:
    missing = [d for d in datasets if find_input(d, drive) is None]
    if missing:
        log.warning("Inputs missing on Drive, will build them now: %s", missing)
        build_with_data_pipeline(missing, code_dir, drive, work_dir)
    out = {}
    for d in datasets:
        p = find_input(d, drive)
        if p is None:
            raise FileNotFoundError(f"{DATASETS[d][0]} still missing after the build step")
        out[d] = p
    return out


def fingerprint(path: Path) -> dict:
    import pyarrow.parquet as pq
    md = pq.ParquetFile(path).metadata
    return {"path": str(path), "bytes": path.stat().st_size, "sha256": sha256(path),
            "rows": md.num_rows, "columns": md.num_columns}


def read_matrix(path: Path) -> pd.DataFrame:
    df = pd.read_parquet(path)
    df.columns = df.columns.astype(str).str.replace(r"\.\d+$", "", regex=True)
    if not df.columns.is_unique or not df.index.is_unique:
        raise ValueError(f"{path.name}: duplicate gene or sample IDs")
    df.index = df.index.astype(str)
    return df.astype(np.float32, copy=False)


# ------------------------------------------------------------------------------------------
# METABRIC platform harmonisation
# ------------------------------------------------------------------------------------------
def tcga_reference_quantiles(tcga: pd.DataFrame, genes: pd.Index, samples_csv: Path | None,
                             cohort: str = "BRCA") -> tuple[np.ndarray, pd.Index, dict]:
    """Mean sorted log2(TPM+1) profile of TCGA-<cohort> over `genes` (falls back to all TCGA)."""
    sub = tcga
    used = "all TCGA"
    if samples_csv is not None and samples_csv.exists():
        meta = pd.read_csv(samples_csv)
        col = "cohort" if "cohort" in meta else ("project" if "project" in meta else None)
        if col is not None:
            ids = meta.loc[meta[col].astype(str).str.replace("TCGA-", "") == cohort, "sample"]
            ids = tcga.index.intersection(ids.astype(str))
            if len(ids) >= 50:
                sub, used = tcga.loc[ids], f"TCGA-{cohort}"
    x = np.log2(sub[genes].to_numpy(np.float64) + 1.0)
    ok = ~np.isnan(x).any(axis=0)  # genes measured in every reference sample
    genes, x = genes[ok], x[:, ok]
    ref = np.sort(x, axis=1).mean(axis=0)
    return ref, genes, {"reference": used, "n_reference_samples": int(len(sub)),
                        "n_genes": int(len(genes))}


def quantile_map_to_pseudo_tpm(log2_expr: pd.DataFrame, ref_sorted: np.ndarray) -> pd.DataFrame:
    """Replace each sample's values by the reference quantile of its within-sample rank.

    NaNs stay NaN (treated as unavailable genes downstream); with k observed values the i-th
    smallest maps to the reference quantile at i/(k-1) (linear interpolation).
    """
    x = log2_expr.to_numpy(np.float64)
    grid = np.linspace(0.0, 1.0, len(ref_sorted))
    mapped = np.full_like(x, np.nan)
    for i in range(x.shape[0]):
        obs = ~np.isnan(x[i])
        k = int(obs.sum())
        if k < 2:
            continue
        r = np.argsort(np.argsort(x[i, obs], kind="stable"), kind="stable")
        mapped[i, obs] = np.interp(r / (k - 1), grid, ref_sorted)
    tpm = np.exp2(mapped) - 1.0
    return pd.DataFrame(np.clip(tpm, 0, None).astype(np.float32), index=log2_expr.index,
                        columns=log2_expr.columns)


def load_for_embedding(dataset: str, paths: dict[str, Path], metabric_mode: str = "quantile_tcga_brca"
                       ) -> tuple[pd.DataFrame, dict]:
    """Return (linear TPM-like samples x genes, notes) ready for model-specific preprocessing."""
    df = read_matrix(paths[dataset])
    notes = {"value_type": DATASETS[dataset][2], "harmonisation": "none",
             "nan_values": int(np.isnan(df.to_numpy()).sum())}
    if dataset != "metabric":
        if (df.to_numpy() < 0).any():
            raise ValueError(f"{dataset}: negative values in a TPM matrix")
        return df, notes
    if metabric_mode == "none":
        # treat log2 intensity as log2(TPM+1): crude, sensitivity analysis only
        notes["harmonisation"] = "none: log2 intensity treated as log2(TPM+1)"
        return (np.exp2(df) - 1).clip(lower=0).astype(np.float32), notes
    if "tcga" not in paths:
        raise ValueError("METABRIC harmonisation needs the TCGA matrix as reference")
    tcga = read_matrix(paths["tcga"])
    shared = df.columns.intersection(tcga.columns)
    samples_csv = paths["tcga"].parent / "tcga_samples.csv"
    ref, shared, info = tcga_reference_quantiles(tcga, shared, samples_csv)
    del tcga
    out = quantile_map_to_pseudo_tpm(df[shared], ref)
    notes["harmonisation"] = "per-sample quantile mapping onto TCGA log2(TPM+1) reference, " \
                             "back-transformed to pseudo-TPM"
    notes.update(info)
    notes["metabric_genes_dropped_not_in_tcga"] = int(len(df.columns) - len(shared))
    return out, notes


def save_json(obj, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(obj, indent=2, default=str) + "\n")
    os.replace(tmp, path)
