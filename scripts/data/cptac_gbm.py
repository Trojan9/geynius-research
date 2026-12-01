"""CPTAC-GBM (Wang et al. Cancer Cell 2021) proteome, plus metabolome/lipidome when available.

Proteome: CPTAC pan-cancer harmonised freeze v1.2 (LinkedOmics), GBM tumour protein abundance
          (log2 reference-intensity normalised, Ensembl gene rows) -> cptac_gbm_proteome.parquet
          (case x gene, float32; reference protein-coding genes only).

Metabolome / lipidome: the per-tumour quantified tables are published only as the paper's
Supplementary Table S2 (PMC8044053, file NIHMS1665743-supplement-3.xlsx; also Cell Press mmc3).
PMC and cell.com serve supplements behind a browser proof-of-work/bot check, so they cannot be
fetched by script. PDC studies PDC000552 (metabolome) and PDC000553 (lipidome) hold only raw and
CDF spectra, not quantified tables. Route: download the xlsx in a browser from
https://pmc.ncbi.nlm.nih.gov/articles/PMC8044053/ and save it as
$GEYNIUS_DATA/raw/cptac_gbm/wang2021_tableS2.xlsx; this script then logs its sha256 and converts
any metabolome/lipidome sheets to parquet.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from common import RAW, PROC, build_gene_reference, download, log_file, write_parquet

FREEZE = "https://cptac-pancancer-data.s3.us-west-2.amazonaws.com/data_freeze_v1.2_reorganized"
PROT = "GBM_proteomics_gene_abundance_log2_reference_intensity_normalized_Tumor.txt"
SUPP_URL = ("https://pmc.ncbi.nlm.nih.gov/articles/instance/8044053/bin/"
            "NIHMS1665743-supplement-3.xlsx")


def proteome() -> None:
    if (PROC / "cptac_gbm_proteome.parquet").exists():
        print("  [done] cptac_gbm_proteome.parquet")
        return
    genes = build_gene_reference()
    p = download(f"{FREEZE}/GBM/{PROT}", RAW / "cptac_gbm" / PROT, "cptac_gbm_proteome",
                 note="CPTAC pan-cancer data freeze v1.2 (LinkedOmics), GBM tumour proteome")
    df = pd.read_csv(p, sep="\t", index_col=0)
    df.index = df.index.str.split(".").str[0]
    df = df[df.index.isin(set(genes["ensembl_gene_id"]))]
    df = df[~df.index.duplicated()]
    df = df.reindex([g for g in genes["ensembl_gene_id"] if g in df.index]).T.astype(np.float32)
    df.index.name = "case_id"
    write_parquet(df, "cptac_gbm_proteome.parquet")


def metabolome() -> None:
    x = RAW / "cptac_gbm" / "wang2021_tableS2.xlsx"
    if not x.exists():
        print("  CPTAC-GBM metabolome/lipidome: not scriptable (publisher bot check). Manual step:\n"
              "    open https://pmc.ncbi.nlm.nih.gov/articles/PMC8044053/ , download Table S2\n"
              f"    (NIHMS1665743-supplement-3.xlsx) and save it as {x}")
        return
    log_file("cptac_gbm_wang2021_tableS2", SUPP_URL, x, note="manual browser download")
    for name in pd.ExcelFile(x).sheet_names:
        low = name.lower()
        if ("metabol" in low or "lipid" in low) and not low.startswith("cbttc"):
            out = f"cptac_gbm_{low.replace('_normalized', '')}.parquet"   # metabolome, lipidome_positive/negative
            if (PROC / out).exists():
                print(f"  [done] {out}")
                continue
            d = pd.read_excel(x, sheet_name=name)
            d.columns = d.columns.astype(str)
            d.to_parquet(PROC / out)
            print(f"  wrote {out} from sheet '{name}' shape={d.shape}")


def run() -> None:
    print("== CPTAC-GBM ==")
    proteome()
    metabolome()


if __name__ == "__main__":
    run()
