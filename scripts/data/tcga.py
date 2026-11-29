"""TCGA: expression (GDC STAR-TPM via the UCSC Xena GDC hub), TCGA-CDR clinical endpoints, cohort inclusion table.

Outputs (data/processed):
  tcga_tpm.parquet      primary tumours (sample type 01), one per patient x GENCODE v36
                        protein-coding genes; linear TPM, float32
  tcga_samples.csv      sample barcode, patient, GDC project, cohort (CDR `type`)
  tcga_clinical.csv     TCGA-CDR patient-level clinical + OS/PFI/DSS/DFI
  cohort_table.csv      pre-specified inclusion rule (>= 60 events for the primary endpoint)
"""
from __future__ import annotations

import gzip
from pathlib import Path

import numpy as np
import pandas as pd

from common import (PROC, RAW, build_gene_reference, discard_raw, download,
                    write_parquet)

TPM_URL = "https://gdc.xenahubs.net/download/TCGA-{cohort}.star_tpm.tsv.gz"
CDR_URL = "https://api.gdc.cancer.gov/data/1b5f413e-a8d1-4d10-92eb-7c4ae739ed81"
MIN_EVENTS = 60
REC = Path(__file__).with_name("cdr_endpoint_recommendations.csv")


TCGA_PROJECTS = ["ACC", "BLCA", "BRCA", "CESC", "CHOL", "COAD", "DLBC", "ESCA", "GBM", "HNSC",
                 "KICH", "KIRC", "KIRP", "LAML", "LGG", "LIHC", "LUAD", "LUSC", "MESO", "OV",
                 "PAAD", "PCPG", "PRAD", "READ", "SARC", "SKCM", "STAD", "TGCT", "THCA", "THYM",
                 "UCEC", "UCS", "UVM"]


def _cohort_matrix(cohort: str, pc: set, keep_raw: bool) -> pd.DataFrame | None:
    url = TPM_URL.format(cohort=cohort)
    raw = download(url, RAW / "tcga" / f"TCGA-{cohort}.star_tpm.tsv.gz", f"tcga_{cohort}_star_tpm",
                   note="UCSC Xena GDC hub, GDC STAR-TPM, log2(TPM+1), GENCODE v36, "
                        "GDC data release 40 (Xena version 05-20-2024)")
    with gzip.open(raw, "rt") as fh:
        header = fh.readline().rstrip("\n").split("\t")
    # primary solid tumour (sample type 01) only; one sample per patient (lowest vial letter)
    prim = sorted(s for s in header[1:] if s[13:15] == "01")
    keep, seen = [], set()
    for s in prim:
        if s[:12] not in seen:
            seen.add(s[:12])
            keep.append(s)
    if not keep:
        print(f"  TCGA-{cohort}: no sample-type-01 tumours in matrix")
        if not keep_raw:
            discard_raw(raw)
        return None
    blocks, ids = [], []
    for chunk in pd.read_csv(raw, sep="\t", usecols=[header[0]] + keep, index_col=0,
                             chunksize=5000, dtype={s: np.float32 for s in keep}):
        stable = chunk.index.str.split(".").str[0]
        m = np.asarray(stable.isin(pc))
        if m.any():
            blocks.append(chunk.values[m])
            ids += list(stable[m])
    x = np.vstack(blocks)
    x = np.exp2(x, dtype=np.float32) - np.float32(1.0)  # undo log2(TPM+1)
    np.maximum(x, 0, out=x)
    df = pd.DataFrame(x.T, index=keep, columns=ids)
    df = df.loc[:, ~df.columns.duplicated()]
    print(f"  TCGA-{cohort}: {len(header)-1} samples, {len(keep)} primary tumours kept")
    if not keep_raw:
        discard_raw(raw)
    return df


def expression(keep_raw: bool = False) -> None:
    out = PROC / "tcga_tpm.parquet"
    if out.exists():
        print("  [done] tcga_tpm.parquet")
        return
    genes = build_gene_reference()
    order = list(genes["ensembl_gene_id"])
    pc = set(order)
    parts, meta = [], []
    for c in TCGA_PROJECTS:
        df = _cohort_matrix(c, pc, keep_raw)
        if df is None:
            continue
        parts.append(df.reindex(columns=order).astype(np.float32))
        meta.append(pd.DataFrame({"sample": df.index, "patient": df.index.str[:12],
                                  "project": f"TCGA-{c}"}))
    df = pd.concat(parts, axis=0)
    del parts
    meta = pd.concat(meta, ignore_index=True)
    # a patient should appear in one project only; keep the first if not
    dup = meta["patient"].duplicated()
    if dup.any():
        print(f"  dropping {int(dup.sum())} duplicate patients across projects")
        df = df[~dup.values]
        meta = meta[~dup]
    missing = df.columns[df.isna().all()].tolist()
    df = df.drop(columns=missing)
    print(f"  {len(missing)} reference genes absent from the GDC matrix were dropped")
    df.index.name = "sample"
    write_parquet(df, "tcga_tpm.parquet")
    meta.to_csv(PROC / "tcga_samples.csv", index=False)


def clinical() -> pd.DataFrame:
    raw = download(CDR_URL, RAW / "tcga" / "TCGA-CDR-SupplementalTableS1.xlsx", "tcga_cdr",
                   note="Liu et al. Cell 2018 TCGA-CDR Supplemental Table S1 (GDC PanCanAtlas)")
    cdr = pd.read_excel(raw, sheet_name="TCGA-CDR").drop(columns=["Unnamed: 0"])
    cdr = cdr.rename(columns={"bcr_patient_barcode": "patient", "type": "cohort"})
    for c in cdr.columns:
        if cdr[c].dtype == object:
            cdr[c] = cdr[c].replace(r"^\[.*\]$", np.nan, regex=True)
    cdr.to_csv(PROC / "tcga_clinical.csv", index=False)
    return cdr


def reverse_km_median(time: np.ndarray, event: np.ndarray) -> float:
    """Median follow-up by the reverse Kaplan-Meier method (censoring treated as the event)."""
    t = np.asarray(time, float)
    c = 1 - np.asarray(event, int)
    order = np.argsort(t)
    t, c = t[order], c[order]
    s, n = 1.0, len(t)
    for ut in np.unique(t):
        at_risk = (t >= ut).sum()
        d = c[t == ut].sum()
        if d:
            s *= 1 - d / at_risk
            if s <= 0.5:
                return float(ut)
    return float("nan")


def cohort_table() -> pd.DataFrame:
    cdr = clinical()
    samples = pd.read_csv(PROC / "tcga_samples.csv").drop(columns=["cohort"], errors="ignore")
    rec = pd.read_csv(REC)
    samples = samples.merge(cdr[["patient", "cohort"]], on="patient", how="left")
    samples["cohort"] = samples["cohort"].fillna(samples["project"].str[5:])
    samples.to_csv(PROC / "tcga_samples.csv", index=False)
    d = samples.merge(cdr.drop(columns=["cohort"]), on="patient", how="left")
    rows = []
    for _, r in rec.iterrows():
        # Pre-specified rule: OS unless CDR Table 3 flags OS (caution / not recommended) while
        # recommending PFI -> use PFI. If CDR recommends neither, the cohort is excluded.
        if r["OS"] == "yes":
            ep, why = "OS", "CDR recommends OS"
        elif r["PFI"] in ("yes", "caution"):
            ep, why = "PFI", f"CDR flags OS as '{r['OS']}' ({r['cdr_note']}); PFI recommended"
        else:
            ep, why = None, f"CDR recommends no endpoint ({r['cdr_note']})"
        sub = d[d["cohort"] == r["cohort"]]
        if ep:
            sub = sub.dropna(subset=[ep, f"{ep}.time"])
            sub = sub[sub[f"{ep}.time"] >= 0]
            n, ev = len(sub), int(sub[ep].sum())
            fu = reverse_km_median(sub[f"{ep}.time"].values, sub[ep].values) if n else np.nan
        else:
            n, ev, fu = len(sub), 0, np.nan
        rows.append({"cohort": r["cohort"], "n": n, "events": ev, "endpoint": ep or "none",
                     "median_followup_days": round(fu, 1) if fu == fu else np.nan,
                     "median_followup_years": round(fu / 365.25, 2) if fu == fu else np.nan,
                     "included": bool(ep) and ev >= MIN_EVENTS, "endpoint_reason": why})
    t = pd.DataFrame(rows).sort_values(["included", "events"], ascending=[False, False])
    t.to_csv(PROC / "cohort_table.csv", index=False)
    print(t.to_string(index=False))
    return t


def run(keep_raw: bool = False) -> None:
    print("== TCGA ==")
    expression(keep_raw)
    cohort_table()


if __name__ == "__main__":
    run()
