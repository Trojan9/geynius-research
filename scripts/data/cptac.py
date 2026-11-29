"""CPTAC external validation cohorts (10 cancers): GDC STAR-TPM RNA + harmonised survival.

RNA:      GDC open-access STAR - Counts files (column tpm_unstranded), projects CPTAC-2 / CPTAC-3,
          primary tumour, one file per case; same GDC pipeline and GENCODE v36 as TCGA.
Survival: CPTAC pan-cancer harmonised data freeze v1.2 (Li et al. Cancer Cell 2023; LinkedOmics),
          {COHORT}_survival.txt (OS_days, OS_event, PFS_days, PFS_event) + {COHORT}_meta.txt.

Outputs: cptac_tpm.parquet (case x gene, TPM float32), cptac_clinical.csv,
         docs/data/cptac_gdc_files.csv (file_id + GDC md5 for every RNA file used).
Streams 20 files per request, 8 requests in parallel, from the GDC /data endpoint; nothing is kept on disk.
"""
from __future__ import annotations

import io
import hashlib
import tarfile
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pandas as pd
import requests

from common import DOCS, PROC, RAW, UA, build_gene_reference, download, log_file, write_parquet

GDC = "https://api.gdc.cancer.gov"
FREEZE = "https://cptac-pancancer-data.s3.us-west-2.amazonaws.com/data_freeze_v1.2_reorganized"
COHORTS = ["BRCA", "CCRCC", "COAD", "GBM", "HNSCC", "LSCC", "LUAD", "OV", "PDAC", "UCEC"]
BATCH = 20
WORKERS = 8  # parallel GDC requests (single stream is ~1 MB/s)


def clinical() -> pd.DataFrame:
    rows = []
    for c in COHORTS:
        s = download(f"{FREEZE}/{c}/{c}_survival.txt", RAW / "cptac" / f"{c}_survival.txt",
                     f"cptac_{c}_survival")
        m = download(f"{FREEZE}/{c}/{c}_meta.txt", RAW / "cptac" / f"{c}_meta.txt",
                     f"cptac_{c}_meta")
        sv = pd.read_csv(s, sep="\t")
        mt = pd.read_csv(m, sep="\t")
        mt = mt[mt["case_id"] != "data_type"]  # second header row holds variable types
        d = sv.merge(mt, on="case_id", how="left")
        d.insert(1, "cohort", c)
        rows.append(d)
    clin = pd.concat(rows, ignore_index=True)
    clin.to_csv(PROC / "cptac_clinical.csv", index=False)
    return clin


def file_manifest(cases: set) -> pd.DataFrame:
    filt = {"op": "and", "content": [
        {"op": "in", "content": {"field": "cases.project.project_id",
                                 "value": ["CPTAC-2", "CPTAC-3"]}},
        {"op": "in", "content": {"field": "data_type",
                                 "value": ["Gene Expression Quantification"]}},
        {"op": "in", "content": {"field": "analysis.workflow_type", "value": ["STAR - Counts"]}},
        {"op": "in", "content": {"field": "cases.samples.tissue_type", "value": ["Tumor"]}}]}
    r = requests.post(f"{GDC}/files", headers=UA, timeout=120, json={
        "filters": filt, "size": 10000, "format": "json",
        "fields": "file_id,file_name,md5sum,file_size,cases.submitter_id,"
                  "cases.project.project_id,cases.samples.submitter_id,cases.samples.sample_type"})
    r.raise_for_status()
    rows = []
    for f in r.json()["data"]["hits"]:
        case = f["cases"][0]
        types = {s.get("sample_type") for s in case["samples"]}
        if case["submitter_id"] not in cases or types != {"Primary Tumor"}:
            continue
        rows.append({"case_id": case["submitter_id"], "project": case["project"]["project_id"],
                     "samples": ";".join(sorted(s["submitter_id"] for s in case["samples"])),
                     "file_id": f["file_id"], "file_name": f["file_name"],
                     "md5": f["md5sum"], "bytes": f["file_size"]})
    m = pd.DataFrame(rows).sort_values(["case_id", "samples", "file_id"])
    # one RNA file per case: first by sample submitter ID then file ID (deterministic)
    m = m.drop_duplicates("case_id", keep="first").reset_index(drop=True)
    return m


def _parse(buf: bytes, pc: set) -> pd.Series:
    df = pd.read_csv(io.BytesIO(buf), sep="\t", comment="#", usecols=["gene_id", "tpm_unstranded"])
    df = df[df["gene_id"].str.startswith("ENSG")]
    df["gene_id"] = df["gene_id"].str.split(".").str[0]
    df = df[df["gene_id"].isin(pc)].drop_duplicates("gene_id")
    return df.set_index("gene_id")["tpm_unstranded"].astype(np.float32)


def expression() -> None:
    out = PROC / "cptac_tpm.parquet"
    if out.exists():
        print("  [done] cptac_tpm.parquet")
        return
    genes = build_gene_reference()
    order = list(genes["ensembl_gene_id"])
    pc = set(order)
    clin = pd.read_csv(PROC / "cptac_clinical.csv")
    man = file_manifest(set(clin["case_id"]))
    man = man.merge(clin[["case_id", "cohort"]], on="case_id", how="left")
    DOCS.mkdir(parents=True, exist_ok=True)
    man.to_csv(DOCS / "cptac_gdc_files.csv", index=False)
    print(f"  {len(man)} CPTAC cases with a primary-tumour STAR file "
          f"({man['bytes'].sum()/1e9:.2f} GB to stream)")
    by_id = man.set_index("file_id")
    ids = list(man["file_id"])
    batches = [ids[i:i + BATCH] for i in range(0, len(ids), BATCH)]

    def fetch(chunk: list) -> dict:
        for attempt in range(4):
            try:
                r = requests.post(f"{GDC}/data", headers=UA, json={"ids": chunk}, timeout=900)
                r.raise_for_status()
                break
            except requests.RequestException:
                if attempt == 3:
                    raise
        got = {}
        with tarfile.open(fileobj=io.BytesIO(r.content), mode="r:gz") as tar:
            for mem in tar.getmembers():
                if not mem.isfile() or not mem.name.endswith(".tsv"):
                    continue
                fid = mem.name.split("/")[0]
                buf = tar.extractfile(mem).read()
                if hashlib.md5(buf).hexdigest() != by_id.loc[fid, "md5"]:
                    raise RuntimeError(f"md5 mismatch for GDC file {fid}")
                got[by_id.loc[fid, "case_id"]] = _parse(buf, pc)
        if len(got) != len(chunk):
            raise RuntimeError(f"GDC returned {len(got)}/{len(chunk)} files")
        return got

    cols, done = {}, 0
    with ThreadPoolExecutor(max_workers=WORKERS) as ex:
        for got in ex.map(fetch, batches):
            cols.update(got)
            done += len(got)
            print(f"  streamed {done}/{len(ids)} files")
    df = pd.DataFrame(cols).T
    df = df.reindex(columns=[g for g in order if g in df.columns]).astype(np.float32)
    df.index.name = "case_id"
    write_parquet(df, "cptac_tpm.parquet")
    log_file("cptac_gdc_file_manifest", f"{GDC}/files (CPTAC-2/3 STAR - Counts, tumour)",
             DOCS / "cptac_gdc_files.csv",
             note="list of GDC file_ids + md5 used; each file md5-verified on download")


def run() -> None:
    print("== CPTAC ==")
    clinical()
    expression()


if __name__ == "__main__":
    run()
