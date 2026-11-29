"""Shared helpers for the data pipeline (downloads, gene reference, parquet output, Drive copy).

Every download goes through `download()`, which streams to disk, computes sha256 and appends a
record (url, file, bytes, sha256, accessed date) to docs/data/downloads.json so the provenance is
committed even though data/raw is gitignored.
"""
from __future__ import annotations

import datetime as _dt
import gzip
import hashlib
import json
import os
import re
import shutil
from pathlib import Path

import numpy as np
import pandas as pd
import requests

ROOT = Path(__file__).resolve().parents[2]
# Data root: $GEYNIUS_DATA (on Colab: /content/drive/MyDrive/geynius-research/data), else ./data
DATA = Path(os.environ.get("GEYNIUS_DATA", str(ROOT / "data"))).expanduser().resolve()
RAW = DATA / "raw"
PROC = DATA / "processed"
DOCS = ROOT / "docs" / "data"
LOG = DOCS / "downloads.json"

UA = {"User-Agent": "geynius-research-data-pipeline/0.1 (python-requests)"}


def _rel(path: Path) -> str:
    """Path relative to the data root (never an absolute, possibly personal, path)."""
    try:
        return "data/" + str(Path(path).resolve().relative_to(DATA))
    except ValueError:
        return Path(path).name


def sha256(path: Path, chunk: int = 1 << 22) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(chunk), b""):
            h.update(b)
    return h.hexdigest()


def _load_log() -> dict:
    if LOG.exists():
        return json.loads(LOG.read_text())
    return {}


def _save_log(log: dict) -> None:
    DOCS.mkdir(parents=True, exist_ok=True)
    LOG.write_text(json.dumps(log, indent=2, sort_keys=True) + "\n")


def log_file(key: str, url: str, path: Path, note: str = "") -> dict:
    log = _load_log()
    rec = {
        "url": url,
        "file": _rel(path),
        "bytes": path.stat().st_size,
        "sha256": sha256(path),
        "accessed": _dt.date.today().isoformat(),
    }
    if note:
        rec["note"] = note
    log[key] = rec
    _save_log(log)
    return rec


def download(url: str, dest: Path, key: str | None = None, force: bool = False,
             note: str = "", params: dict | None = None, timeout: int = 120) -> Path:
    """Stream `url` to `dest` (skips if present unless force) and log its sha256."""
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 0 and not force:
        print(f"  [cached] {_rel(dest)}")
    else:
        print(f"  [get] {url}")
        tmp = dest.with_suffix(dest.suffix + ".part")
        with requests.get(url, stream=True, headers=UA, params=params, timeout=timeout,
                          allow_redirects=True) as r:
            r.raise_for_status()
            with open(tmp, "wb") as fh:
                for b in r.iter_content(1 << 20):
                    fh.write(b)
        tmp.rename(dest)
    log_file(key or dest.name, url, dest, note)
    return dest


def discard_raw(path: Path) -> None:
    """Delete an intermediate raw file after conversion (provenance stays in downloads.json)."""
    if path.exists():
        path.unlink()
        print(f"  [deleted raw] {_rel(path)}")


# ----------------------------------------------------------------------------------------------
# Gene reference: GENCODE v36 protein-coding genes (the annotation of the GDC STAR pipeline used for TCGA and CPTAC),
# with current HGNC symbols. All datasets are projected onto this gene universe.
# ----------------------------------------------------------------------------------------------
GENCODE_URL = ("https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_36/"
               "gencode.v36.annotation.gtf.gz")
HGNC_URL = "https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt"


def build_gene_reference() -> pd.DataFrame:
    out = PROC / "genes_protein_coding.tsv"
    if out.exists():
        return pd.read_csv(out, sep="\t")
    ref = RAW / "reference"
    gtf = download(GENCODE_URL, ref / "gencode.v36.annotation.gtf.gz", "gencode_v36_gtf")
    hg = download(HGNC_URL, ref / "hgnc_complete_set.txt", "hgnc_complete_set")
    rows = []
    pat = re.compile(r'(\w+) "([^"]*)"')
    with gzip.open(gtf, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.split("\t", 9)
            if f[2] != "gene":
                continue
            a = dict(pat.findall(f[8]))
            if a.get("gene_type") != "protein_coding":
                continue
            rows.append((a["gene_id"].split(".")[0], a["gene_id"], a["gene_name"], f[0]))
    g = pd.DataFrame(rows, columns=["ensembl_gene_id", "ensembl_gene_id_version",
                                    "gencode_v36_name", "chrom"])
    # PAR_Y duplicates (ENSG..._PAR_Y) collapse to the same stable ID: keep chrX copy
    g = g.drop_duplicates("ensembl_gene_id", keep="first")
    h = pd.read_csv(hg, sep="\t", dtype=str, usecols=["hgnc_id", "symbol", "ensembl_gene_id",
                                                     "entrez_id", "locus_group"])
    h = h.dropna(subset=["ensembl_gene_id"]).drop_duplicates("ensembl_gene_id")
    g = g.merge(h, on="ensembl_gene_id", how="left")
    g["hgnc_symbol"] = g["symbol"].fillna(g["gencode_v36_name"])
    g = g.drop(columns=["symbol"])
    g = g.sort_values("ensembl_gene_id").reset_index(drop=True)
    PROC.mkdir(parents=True, exist_ok=True)
    g.to_csv(out, sep="\t", index=False)
    print(f"  gene reference: {len(g)} GENCODE v36 protein-coding genes")
    return g


def symbol_to_ensembl(genes: pd.DataFrame) -> dict:
    """Map HGNC symbols (current, previous, alias), Entrez IDs and GENCODE v36 names to the
    reference Ensembl ID. Priority: current symbol > GENCODE name > previous > alias; ambiguous
    previous/alias symbols (pointing to >1 gene) are dropped."""
    hg = pd.read_csv(RAW / "reference" / "hgnc_complete_set.txt", sep="\t", dtype=str,
                     usecols=["symbol", "prev_symbol", "alias_symbol", "ensembl_gene_id",
                              "entrez_id"])
    universe = set(genes["ensembl_gene_id"])
    hg = hg[hg["ensembl_gene_id"].isin(universe)]
    m: dict[str, str] = {}

    def add_unique(pairs):
        s = pd.DataFrame(pairs, columns=["k", "v"]).drop_duplicates()
        s = s[~s["k"].isin(m)]
        cnt = s.groupby("k")["v"].nunique()
        for k, v in s[s["k"].isin(cnt[cnt == 1].index)].values:
            m[k] = v

    add_unique(list(zip(hg["symbol"], hg["ensembl_gene_id"])))
    add_unique(list(zip(genes["gencode_v36_name"], genes["ensembl_gene_id"])))
    for col in ["prev_symbol", "alias_symbol"]:
        pairs = []
        for syms, e in zip(hg[col], hg["ensembl_gene_id"]):
            if isinstance(syms, str):
                pairs += [(s.strip(), e) for s in syms.split("|")]
        add_unique(pairs)
    return m


def entrez_to_ensembl(genes: pd.DataFrame) -> dict:
    g = genes.dropna(subset=["entrez_id"])
    return dict(zip(g["entrez_id"].astype(str), g["ensembl_gene_id"]))


def harmonise_columns(df: pd.DataFrame, mapping: dict, genes: pd.DataFrame,
                      how: str = "sum") -> pd.DataFrame:
    """df: samples x original gene keys. Map keys to Ensembl (drop unmapped), collapse duplicates
    (sum for TPM-like linear values, mean for log-scale/microarray), order by reference."""
    keys = pd.Index(df.columns.astype(str))
    ens = keys.map(lambda k: mapping.get(k))
    keep = ~pd.isna(ens)
    sub = df.loc[:, keep.tolist()]
    sub.columns = ens[keep]
    if sub.columns.duplicated().any():
        sub = sub.T.groupby(level=0).agg(how).T
    order = [e for e in genes["ensembl_gene_id"] if e in set(sub.columns)]
    return sub[order].astype(np.float32)


def write_parquet(df: pd.DataFrame, name: str) -> Path:
    PROC.mkdir(parents=True, exist_ok=True)
    p = PROC / name
    df.columns = df.columns.astype(str)
    df.index = df.index.astype(str)
    df.to_parquet(p, compression="zstd")
    print(f"  wrote {_rel(p)}  shape={df.shape}  {p.stat().st_size/1e6:.1f} MB")
    return p


# ----------------------------------------------------------------------------------------------
# Google Drive (for Colab GPU steps). Drive root comes from $GEYNIUS_DRIVE only; never hard-coded.
# Processed files live in $GEYNIUS_DRIVE/geynius-research/data/processed/ (on Colab that IS the
# processed dir, because GEYNIUS_DATA points into Drive). A sha256 manifest of the expression
# matrices is written to $GEYNIUS_DRIVE/geynius-research/inputs/manifest.json and alongside the
# processed files.
# ----------------------------------------------------------------------------------------------
DRIVE_FILES = ["tcga_tpm.parquet", "cptac_tpm.parquet", "metabric_expr.parquet",
               "ccle_tpm.parquet"]


def drive_root() -> Path | None:
    root = os.environ.get("GEYNIUS_DRIVE")
    return Path(root).expanduser() / "geynius-research" if root else None


def copy_to_drive(delete_local_after_verify: bool = False) -> None:
    root = drive_root()
    if root is None:
        print("GEYNIUS_DRIVE not set: skipping copy to Google Drive.")
        return
    dest = root / "data" / "processed"
    dest.mkdir(parents=True, exist_ok=True)
    same = dest.resolve() == PROC.resolve()
    files = sorted(p for p in PROC.iterdir() if p.is_file() and not p.name.startswith("."))
    manifest = {"created": _dt.datetime.now().isoformat(timespec="seconds"),
                "location": "geynius-research/data/processed", "files": {}}
    for src in files:
        h = sha256(src)
        if not same:
            target = dest / src.name
            if not (target.exists() and target.stat().st_size == src.stat().st_size
                    and sha256(target) == h):
                shutil.copy2(src, target)
                if sha256(target) != h:
                    raise RuntimeError(f"Drive copy of {src.name} failed sha256 check")
            print(f"  [drive] {src.name} verified")
        manifest["files"][src.name] = {"bytes": src.stat().st_size, "sha256": h,
                                       "expression_matrix": src.name in DRIVE_FILES}
    txt = json.dumps(manifest, indent=2) + "\n"
    (dest / "manifest.json").write_text(txt)
    (root / "inputs").mkdir(parents=True, exist_ok=True)
    (root / "inputs" / "manifest.json").write_text(txt)
    print(f"  [drive] manifest written ({len(manifest['files'])} files)")
    if delete_local_after_verify and not same:
        for src in files:
            if src.suffix == ".parquet":
                src.unlink()
                print(f"  [local] removed {src.name} (verified copy on Drive)")
