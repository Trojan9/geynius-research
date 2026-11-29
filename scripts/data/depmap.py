"""CCLE / DepMap validation data: RNA-seq TPM, CRISPR Chronos gene effect, CCLE metabolomics.

Release: DepMap Public 24Q4 (figshare article 27993248, CC BY 4.0). Newer releases (25Q2 onward)
are only served from depmap.org behind a Cloudflare browser-verification page that blocks
scripted downloads (checked 2026-11-29), so 24Q4 is the newest release reproducible from a script.
Metabolomics: Li et al. Nat Med 2019 (doi:10.1038/s41591-019-0404-8) Supplementary Table 1,
sheet "1-clean data" (225 metabolites x 928 cell lines, normalised log10 abundances).

Outputs: ccle_tpm.parquet (ModelID x gene, linear TPM float32), crispr_gene_effect.parquet
         (ModelID x gene, Chronos), ccle_metabolomics.parquet (ModelID x metabolite),
         ccle_models.csv (Model.csv subset).
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from common import (PROC, RAW, build_gene_reference, discard_raw, download, entrez_to_ensembl,
                    harmonise_columns, symbol_to_ensembl, write_parquet)

RELEASE = "DepMap Public 24Q4"
FIGSHARE = "https://ndownloader.figshare.com/files/{}"
FILES = {  # name -> figshare file id (article 27993248)
    "OmicsExpressionProteinCodingGenesTPMLogp1.csv": 51065489,
    "CRISPRGeneEffect.csv": 51064667,
    "Model.csv": 51065297,
}
LI2019 = ("https://static-content.springer.com/esm/art%3A10.1038%2Fs41591-019-0404-8/"
          "MediaObjects/41591_2019_404_MOESM2_ESM.xlsx")


def _get(name: str):
    return download(FIGSHARE.format(FILES[name]), RAW / "depmap" / name, f"depmap24q4_{name}",
                    note=f"{RELEASE}, figshare article 27993248")


def _gene_map(cols: pd.Index, genes: pd.DataFrame) -> dict:
    """DepMap columns are 'SYMBOL (ENTREZ)'. Map by Entrez first, then symbol."""
    ez, sym = entrez_to_ensembl(genes), symbol_to_ensembl(genes)
    m = {}
    for c in cols:
        s, _, e = c.partition(" (")
        e = e.rstrip(")")
        hit = ez.get(e) or sym.get(s)
        if hit:
            m[c] = hit
    return m


def _wide(name: str, genes: pd.DataFrame, how: str, keep_raw: bool) -> pd.DataFrame:
    raw = _get(name)
    head = pd.read_csv(raw, nrows=0).columns
    df = pd.read_csv(raw, index_col=0, dtype={c: np.float32 for c in head[1:]})
    df.index.name = "ModelID"
    out = harmonise_columns(df, _gene_map(df.columns, genes), genes, how=how)
    print(f"  {name}: {df.shape} -> {out.shape} after mapping to reference genes")
    if not keep_raw:
        discard_raw(raw)
    return out


def run(keep_raw: bool = False) -> None:
    print("== DepMap / CCLE ==")
    genes = build_gene_reference()
    models = pd.read_csv(_get("Model.csv"))
    models.to_csv(PROC / "ccle_models.csv", index=False)
    if not (PROC / "ccle_tpm.parquet").exists():
        tpm = _wide("OmicsExpressionProteinCodingGenesTPMLogp1.csv", genes, "mean", keep_raw)
        tpm = (np.exp2(tpm) - 1).clip(lower=0).astype(np.float32)  # log2(TPM+1) -> TPM
        write_parquet(tpm, "ccle_tpm.parquet")
    if not (PROC / "crispr_gene_effect.parquet").exists():
        write_parquet(_wide("CRISPRGeneEffect.csv", genes, "mean", keep_raw),
                      "crispr_gene_effect.parquet")
    if not (PROC / "ccle_metabolomics.parquet").exists():
        x = download(LI2019, RAW / "ccle" / "li2019_nat_med_supp_table1.xlsx",
                     "ccle_metabolomics_li2019", note="Li et al. Nat Med 2019 Supplementary Table 1")
        met = pd.read_excel(x, sheet_name="1-clean data", index_col=0)
        met.index.name = "CCLEName"
        name2id = models.dropna(subset=["CCLEName"]).drop_duplicates("CCLEName")
        name2id = dict(zip(name2id["CCLEName"], name2id["ModelID"]))
        met.insert(0, "ModelID", met.index.map(name2id))
        print(f"  metabolomics: {met.shape[0]} lines x {met.shape[1]-1} metabolites; "
              f"{met['ModelID'].notna().sum()} matched to a DepMap ModelID")
        met = met.reset_index().set_index("CCLEName")
        met[met.columns[1:]] = met[met.columns[1:]].astype(np.float32)
        write_parquet(met, "ccle_metabolomics.parquet")


if __name__ == "__main__":
    run()
