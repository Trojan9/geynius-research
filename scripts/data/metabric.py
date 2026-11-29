"""METABRIC (cBioPortal study brca_metabric): Illumina HT-12 v3 expression + clinical/OS.

Source: cBioPortal datahub GitHub repo (git-LFS objects), pinned to a datahub commit. The LFS
pointer's sha256 is checked against the downloaded file.

Outputs: metabric_expr.parquet (sample x gene, log2 intensity, float32; NOT TPM: microarray),
         metabric_clinical.csv (patient + sample attributes, OS/RFS/DSS).
"""
from __future__ import annotations

import numpy as np
import pandas as pd
import requests

from common import (PROC, RAW, UA, build_gene_reference, discard_raw, download,
                    entrez_to_ensembl, sha256, symbol_to_ensembl, write_parquet)

DATAHUB_COMMIT = "1f0dbae0c4b335fabf6b836f4be1ecd560e21f8f"  # cBioPortal/datahub HEAD, 2026-11-29
BASE = f"https://media.githubusercontent.com/media/cBioPortal/datahub/{DATAHUB_COMMIT}/public/brca_metabric"
POINTER = f"https://raw.githubusercontent.com/cBioPortal/datahub/{DATAHUB_COMMIT}/public/brca_metabric"
FILES = ["data_mrna_illumina_microarray.txt", "data_clinical_patient.txt",
         "data_clinical_sample.txt"]


def _get(name: str):
    dest = RAW / "metabric" / name
    p = download(f"{BASE}/{name}", dest, f"metabric_{name}",
                 note=f"cBioPortal datahub commit {DATAHUB_COMMIT}")
    ptr = requests.get(f"{POINTER}/{name}", headers=UA, timeout=60).text
    if ptr.startswith("version https://git-lfs"):
        oid = [l.split(":")[1] for l in ptr.splitlines() if l.startswith("oid sha256:")][0]
        if oid != sha256(p):
            raise RuntimeError(f"{name}: sha256 differs from git-LFS pointer")
    return p


def clinical() -> pd.DataFrame:
    pat = pd.read_csv(_get("data_clinical_patient.txt"), sep="\t", comment="#")
    smp = pd.read_csv(_get("data_clinical_sample.txt"), sep="\t", comment="#")
    d = smp.merge(pat, on="PATIENT_ID", how="left")
    d["OS_event"] = d["OS_STATUS"].astype(str).str.startswith("1").astype("Int64")
    d.loc[d["OS_STATUS"].isna(), "OS_event"] = pd.NA
    d["OS_days"] = d["OS_MONTHS"] * 30.4375
    if "RFS_STATUS" in d:
        d["RFS_event"] = d["RFS_STATUS"].astype(str).str.startswith("1").astype("Int64")
        d.loc[d["RFS_STATUS"].isna(), "RFS_event"] = pd.NA
        d["RFS_days"] = d["RFS_MONTHS"] * 30.4375
    # disease-specific death from vital status ("Died of Disease" = event; other death censored)
    vs = d.get("VITAL_STATUS")
    if vs is not None:
        d["DSS_event"] = np.where(vs.isna(), np.nan, (vs == "Died of Disease").astype(float))
    d.to_csv(PROC / "metabric_clinical.csv", index=False)
    return d


def expression(keep_raw: bool = False) -> None:
    if (PROC / "metabric_expr.parquet").exists():
        print("  [done] metabric_expr.parquet")
        return
    genes = build_gene_reference()
    raw = _get("data_mrna_illumina_microarray.txt")
    ez, sym = entrez_to_ensembl(genes), symbol_to_ensembl(genes)
    parts = []
    for chunk in pd.read_csv(raw, sep="\t", chunksize=2000, dtype={"Entrez_Gene_Id": str}):
        e = chunk["Entrez_Gene_Id"].str.replace(r"\.0$", "", regex=True).map(ez)
        e = e.fillna(chunk["Hugo_Symbol"].map(sym))
        vals = chunk.drop(columns=["Hugo_Symbol", "Entrez_Gene_Id"]).astype(np.float32)
        vals.index = e.values
        parts.append(vals[~pd.isna(e.values)])
    m = pd.concat(parts)
    m = m.groupby(level=0).mean()  # several probes/rows per gene -> mean log2 intensity
    m = m.reindex([g for g in genes["ensembl_gene_id"] if g in m.index]).T.astype(np.float32)
    m.index.name = "sample"
    print(f"  METABRIC: {m.shape[0]} samples x {m.shape[1]} genes "
          f"(mapped from {sum(len(p) for p in parts)} rows)")
    write_parquet(m, "metabric_expr.parquet")
    if not keep_raw:
        discard_raw(raw)


def run(keep_raw: bool = False) -> None:
    print("== METABRIC ==")
    clinical()
    expression(keep_raw)


if __name__ == "__main__":
    run()
