# Data: FM embeddings vs metabolic fluxes for cancer prognosis

Data department, study branch `study/fm-vs-flux`. Data accessed on **2026-11-29**.

Re-create everything from scratch with one command:

```bash
python scripts/data/fetch_all.py            # local: data root ./data
# Colab: notebooks/colab/00_fetch_data.ipynb (sets GEYNIUS_DATA / GEYNIUS_DRIVE, logs to Drive)
```

- `GEYNIUS_DATA` sets the data root. The default is `./data`. On Colab it is `/content/drive/MyDrive/geynius-research/data`.
- `GEYNIUS_DRIVE` sets the Google Drive root. When it is set, every processed file is copied to `$GEYNIUS_DRIVE/geynius-research/data/processed/` and checked by sha256. A `manifest.json` is written there and also to `.../inputs/manifest.json`. The path is never written into the repo.
- Every step streams or chunks its input. Peak RAM was 1.65 GB, measured for the TCGA step. Large raw files are deleted after conversion. The URL, sha256, byte size and access date of every file downloaded are recorded in [`downloads.json`](downloads.json). The per-file list for CPTAC RNA, with GDC md5 values, is in [`cptac_gdc_files.csv`](cptac_gdc_files.csv).
- Scripts: `scripts/data/{common,tcga,cptac,metabric,depmap,cptac_gbm,fetch_all}.py`. The CDR endpoint table is `scripts/data/cdr_endpoint_recommendations.csv`.

## Gene universe and conventions

- **Reference genes:** the 19,944 GENCODE **v36** `protein_coding` genes (GTF gene records, stable Ensembl ID without version; PAR_Y copies collapsed). GENCODE v36 is the annotation of the GDC STAR pipeline, so TCGA and CPTAC need no ID conversion. HGNC symbols come from the HGNC complete set downloaded on the same day (`hgnc_symbol`; falls back to the GENCODE name). The table is in `data/processed/genes_protein_coding.tsv`.
- **Symbol- and Entrez-keyed datasets** (METABRIC, DepMap) are mapped in this order: Entrez ID → Ensembl through HGNC, then current HGNC symbol, then GENCODE v36 name, then an unambiguous previous symbol, then an unambiguous alias. Keys that point to more than one gene are dropped. Duplicate genes are averaged.
- **Matrices** are parquet (zstd), **samples × genes**, float32, with Ensembl IDs as column names.
- **TPM** is linear. It is *not* renormalised after restricting to protein-coding genes, so the GDC TPM values over all genes are kept as they are. Downstream code should apply its own transform, e.g. log1p, or renormalise if the model needs it.

## Processed outputs (`data/processed/`)

| File | Content | Samples | Genes / features | Size |
|---|---|---|---|---|
| `tcga_tpm.parquet` | TCGA primary tumours (type 01), 1 per patient, linear TPM | 9,837 | 19,944 | 847 MB |
| `tcga_samples.csv` | sample barcode, patient, GDC project, CDR cohort | 9,837 | | |
| `tcga_clinical.csv` | TCGA-CDR (all 11,160 patients; `[Not Available]`-style codes → NA) | 11,160 | 32 cols | 2.2 MB |
| `cohort_table.csv` | pre-specified inclusion rule (below) | 33 cohorts | | |
| `cptac_tpm.parquet` | CPTAC primary tumours, GDC STAR TPM, 1 per case | 1,036 | 19,944 | 102 MB |
| `cptac_clinical.csv` | harmonised OS/PFS + meta (age, sex, stage, grade, ...) | 1,042 | | |
| `metabric_expr.parquet` | METABRIC Illumina HT-12 v3, **log2 intensity (not TPM)** | 1,980 | 18,304 | 177 MB |
| `metabric_clinical.csv` | cBioPortal patient + sample attributes, OS/RFS/DSS derived | 2,509 | | |
| `ccle_tpm.parquet` | DepMap 24Q4 protein-coding expression, linear TPM | 1,673 | 19,192 | 100 MB |
| `crispr_gene_effect.parquet` | DepMap 24Q4 CRISPR Chronos gene effect | 1,178 | 17,914 | 117 MB |
| `ccle_metabolomics.parquet` | Li et al. 2019 CCLE metabolomics, "clean data" | 928 (909 with ModelID) | 225 metabolites | 1 MB |
| `ccle_models.csv` | DepMap 24Q4 Model.csv | 2,105 | | |
| `cptac_gbm_proteome.parquet` | CPTAC-GBM tumour proteome, log2 ref-intensity | 99 | 11,994 | 12 MB |
| `genes_protein_coding.tsv` | gene reference | | 19,944 | |

## 1. TCGA RNA-seq (TPM)

- **Source:** UCSC Xena **GDC hub**, one matrix per project: `https://gdc.xenahubs.net/download/TCGA-{PROJECT}.star_tpm.tsv.gz` (33 projects). Xena dataset version `05-20-2024`, built from **GDC Data Release 40**, GDC mRNA pipeline (STAR 2-pass, GENCODE v36), unit `log2(TPM+1)`. Xena averages aliquots of the same sample.
- **Why not the Toil `tcga_RSEM_gene_tpm` matrix?** We tried it first (`https://toil.xenahubs.net/download/tcga_RSEM_gene_tpm.gz`, 741 MB, GENCODE v23). It lacks about two-thirds of UCEC and a third of COAD/READ primaries: UCEC 180 vs 545, COAD 286 vs 458. With those gaps UCEC and COAD fall below the 60-event threshold. The GDC STAR data are complete and use the same pipeline as the CPTAC validation RNA, so CPTAC validation needs no cross-pipeline correction.
- **Processing:**
  1. Read each cohort's header and keep only barcodes with sample type `01`. Keep one sample per patient: the lowest vial letter (01A before 01B).
  2. Read rows in 5,000-row chunks and keep the GENCODE v36 protein-coding genes.
  3. Compute `TPM = 2^x − 1`, clip at 0, cast to float32.
  4. Concatenate the cohorts and delete the raw `.gz` files.
- **Counts:** 9,837 patients in total, 9,815 of them with a CDR record.
- **Sample-type caveats:**
  - **LAML** has no type-01 samples (its tumours are type 03, blood), so it has n = 0 under the pre-specified rule.
  - **SKCM** keeps only 103 of 473 samples, because most SKCM samples are metastases (type 06).
- **Licence:** TCGA open-access tier, NIH GDC Data Access policies. Cite TCGA and the GDC.

## 2. TCGA clinical endpoints (TCGA-CDR)

- **Source:** Liu et al., *Cell* 2018;173:400 (doi:10.1016/j.cell.2018.02.052), `TCGA-CDR-SupplementalTableS1.xlsx`, GDC PanCanAtlas publication page: `https://api.gdc.cancer.gov/data/1b5f413e-a8d1-4d10-92eb-7c4ae739ed81` (sha256 in `downloads.json`, key `tcga_cdr`).
- **Fields kept:** sheet `TCGA-CDR` (11,160 patients): `cohort` (CDR `type`), age, gender, race, AJCC stage, clinical stage, histological type and grade, OS/OS.time, DSS/DSS.time, DFI/DFI.time, PFI/PFI.time (days), and `Redaction`. The sheet `ExtraEndpoints` (PFI.1/PFI.2/PFS, competing-risk versions) is not exported. It is still available in the raw xlsx.
- **CDR endpoint advice:** the workbook's Notes sheet says PFI is generally preferred over OS "given the relatively short follow-up". Per-cancer advice is in **Table 3** of the paper, transcribed to `scripts/data/cdr_endpoint_recommendations.csv`. Codes: yes = recommended; caution = use with caution; no = not recommended; approx/accurate = for DSS. Per endpoint:
  - **OS flagged "caution":** BRCA, LGG, PRAD, READ, THCA, KICH. For PRAD the paper's text goes further and does not recommend OS or DSS.
  - **OS "not recommended":** DLBC, PCPG, TGCT, THYM.
  - **No endpoint recommended:** PCPG.
  - **OS only:** LAML.

## 3. Cohort inclusion rule → `data/processed/cohort_table.csv`

**Pre-specified rule:**
- A cohort's primary endpoint is **OS** unless CDR Table 3 flags OS (caution or not recommended) while recommending PFI. In that case the endpoint is **PFI**, and the reason is recorded in `endpoint_reason`.
- A cohort is **included** if it has **≥ 60 events** for its primary endpoint among patients with both RNA (type-01 primary) and a non-missing endpoint and time ≥ 0.
- Median follow-up is computed with the reverse Kaplan–Meier method on the endpoint time.

**19 cohorts are included: 7,923 patients, 2,672 events.**

| cohort | n | events | endpoint | median FU (y) |
|---|---|---|---|---|
| OV | 419 | 261 | OS | 6.40 |
| HNSC | 519 | 220 | OS | 2.89 |
| LUSC | 495 | 212 | OS | 3.03 |
| LGG | 514 | 192 | PFI | 2.34 |
| LUAD | 507 | 183 | OS | 2.41 |
| BLCA | 405 | 177 | OS | 2.44 |
| KIRC | 533 | 175 | OS | 4.56 |
| STAD | 406 | 157 | OS | 1.86 |
| BRCA | 1093 | 145 | PFI | 2.55 |
| LIHC | 370 | 130 | OS | 2.24 |
| GBM | 155 | 122 | OS | 2.62 |
| COAD | 455 | 102 | OS | 2.20 |
| SARC | 259 | 98 | OS | 3.78 |
| PAAD | 178 | 93 | OS | 2.02 |
| PRAD | 497 | 93 | PFI | 2.57 |
| UCEC | 544 | 91 | OS | 2.92 |
| ESCA | 184 | 77 | OS | 1.52 |
| MESO | 86 | 73 | OS | 5.25 |
| CESC | 304 | 71 | OS | 2.27 |

**PFI cohorts and why:**
- **LGG and BRCA:** CDR says OS needs longer follow-up.
- **PRAD:** OS is flagged with caution in Table 3 and not recommended in the text.

**Excluded cohorts (events):** THCA 52 (PFI), KIRP 44, READ 37 (PFI), TGCT 35 (PFI), UCS 35, SKCM 29, ACC 28, UVM 23, THYM 21 (PFI), CHOL 18, DLBC 12 (PFI), KICH 11 (PFI), LAML 0 (no type-01 RNA), PCPG (CDR recommends no endpoint).

## 4. External validation cohorts

### CPTAC (10 cancers)

**RNA:**
- **Source:** GDC open-access `STAR - Counts` files (column `tpm_unstranded`), projects CPTAC-2 and CPTAC-3, `tissue_type = Tumor`.
- **Cases kept:** only files whose samples are all `Primary Tumor`, and only cases present in the harmonised survival tables. One file per case: the first by sample submitter ID, then by file ID.
- **Download:** files are streamed 50 per request from `https://api.gdc.cancer.gov/data`. Each file's md5 is checked against GDC metadata, the file is parsed in memory and nothing is written to disk.
- **Pipeline and genes:** same GDC pipeline as TCGA, GENCODE v36.
- **Provenance:** `docs/data/cptac_gdc_files.csv` lists every file_id and md5. GDC data release current on 2026-11-29.

**Survival and clinical:**
- **Source:** CPTAC pan-cancer harmonised **data freeze v1.2** (Li et al., *Cancer Cell* 2023, "Pan-cancer proteogenomics connects oncogenic drivers to functional states"; served by LinkedOmics): `https://cptac-pancancer-data.s3.us-west-2.amazonaws.com/data_freeze_v1.2_reorganized/{COHORT}/{COHORT}_survival.txt` (OS_days, OS_event, PFS_days, PFS_event) and `{COHORT}_meta.txt`. The meta file covers age, sex, tumour size, grade, pT/pN, stage, BMI and smoking. Its second "data_type" header row is dropped.
- **Cohorts and events:**

| cohort | n (RNA + survival) | OS events | PFS events | median OS time (days) |
|---|---|---|---|---|
| BRCA | 121 | 2 | 1 | 377 |
| CCRCC | 103 | 20 | 19 | 1036 |
| COAD | 105 | 7 | 7 | 365 |
| GBM | 99 | 69 | 52 | 407 |
| HNSCC | 108 | 34 | 19 | 729 |
| LSCC | 108 | 25 | 20 | 1022 |
| LUAD | 110 | 24 | 23 | 477 |
| OV | 82 | 7 | 14 | 358 |
| PDAC | 105 | 75 | 55 | 435 |
| UCEC | 95 | 10 | 12 | 848 |
| **total** | **1036** | **273** | **222** | |

**Caveat:** BRCA, COAD, OV and UCEC have ≤ 10 OS events, so they cannot be used for survival validation and are useful for distribution checks only. Usable for OS validation: GBM, PDAC, HNSCC, LSCC, LUAD and CCRCC.

- **Licence:** CPTAC open access (GDC/PDC data use policies); cite the CPTAC pan-cancer papers.

### METABRIC

- **Source:** cBioPortal datahub `public/brca_metabric`, pinned to datahub commit `1f0dbae0c4b335fabf6b836f4be1ecd560e21f8f`, downloaded as git-LFS media from `https://media.githubusercontent.com/media/cBioPortal/datahub/<commit>/public/brca_metabric/`. The files are `data_mrna_illumina_microarray.txt` (689 MB, deleted after conversion), `data_clinical_patient.txt` and `data_clinical_sample.txt`. Each file's sha256 is checked against its git-LFS pointer. The cBioPortal S3 tarball (`cbioportal-datahub.s3.amazonaws.com/brca_metabric.tar.gz`) returned HTTP 403.
- **Processing:**
  1. Map Entrez IDs, then symbols, to the reference genes.
  2. Average rows that map to the same gene.
  3. Keep the values as **log2 intensity**. This is microarray data, so it cannot be TPM. Models that need TPM-like input must handle the platform shift, for example by rank- or z-scoring within each cohort.
- **Clinical:**
  - `OS_days = OS_MONTHS × 30.4375`. `OS_event` comes from `OS_STATUS` (1:DECEASED).
  - `RFS_event` and `RFS_days` are derived the same way from the RFS fields.
  - `DSS_event = 1` when VITAL_STATUS is "Died of Disease". Deaths from other causes are censored.
- **Counts:** all 1,980 expression samples have OS: 1,143 deaths (any cause), 646 disease-specific deaths, 803 RFS events.
- **Licence:** ODC Open Database License (ODbL) for the cBioPortal datahub. Cite Curtis et al. 2012 and Pereira et al. 2016.

## 5. "Do fluxes match measured metabolism" validation data

- **DepMap release:** **DepMap Public 24Q4**, figshare article 27993248 (CC BY 4.0):
  - `OmicsExpressionProteinCodingGenesTPMLogp1.csv` (figshare file 51065489)
  - `CRISPRGeneEffect.csv` (51064667; Chronos)
  - `Model.csv` (51065297)
- **Why 24Q4:** releases 25Q2 to 26Q2 exist, but depmap.org now serves downloads, including `/portal/api/download/files`, behind a Cloudflare browser-verification page. That blocks scripted download (checked 2026-11-29). 24Q4 is the newest release that can be reproduced from a script. To use a newer release, download it in a browser and change `FILES` in `depmap.py`.
- **DepMap processing:**
  1. Columns `SYMBOL (ENTREZ)` are mapped to Ensembl by Entrez ID first.
  2. Expression is converted `2^x − 1`, i.e. linear TPM.
  3. The CRISPR values are left as they are.
- **CCLE metabolomics:** Li et al., *Nat Med* 2019;25:850 (doi:10.1038/s41591-019-0404-8), Supplementary Table 1 (`41591_2019_404_MOESM2_ESM.xlsx`, Springer static content), sheet `1-clean data`: 928 lines × 225 metabolites, normalised values as published. Lines are matched to DepMap `ModelID` through `Model.csv` `CCLEName`: 909 of 928 match.
- **Overlaps:**
  - metabolomics ∩ RNA: 895 lines
  - metabolomics ∩ CRISPR: 646 lines
  - RNA ∩ CRISPR: 1,103 lines
- **Licence:** Nature supplementary material; the data were released openly with the paper (also on the DepMap portal as `CCLE_metabolomics_20190502.csv`).

### CPTAC-GBM (Wang et al., *Cancer Cell* 2021;39:509)

- **Proteome (obtained):** harmonised freeze v1.2 `GBM_proteomics_gene_abundance_log2_reference_intensity_normalized_Tumor.txt`: 99 tumours × 11,994 reference genes.
- **Metabolome and lipidome (not scriptable):**
  - The quantified per-tumour tables are only in the paper's **Table S2**: PMC8044053, file `NIHMS1665743-supplement-3.xlsx`, also on Cell Press as mmc3.
  - PMC, Europe PMC and cell.com put supplements behind a browser proof-of-work or bot check, so a script cannot fetch them.
  - PDC studies **PDC000552** (metabolome) and **PDC000553** (lipidome) hold only raw and CDF spectra, not quantified matrices. Re-quantifying from the spectra would be a separate project.
  - **Route:** download Table S2 in a browser and save it as `$GEYNIUS_DATA/raw/cptac_gbm/wang2021_tableS2.xlsx`. `cptac_gbm.py` then logs its sha256 and writes `cptac_gbm_metabolome.parquet` / `cptac_gbm_lipidome.parquet`.
  - PDC also lists quantified-study candidates for later: CCRCC metabolome PDC000534/535 and STAD PDC000621.

## 6. Download provenance (sha256)

| key | URL | bytes | sha256 | accessed | kept on disk |
|---|---|---|---|---|---|
| ccle_metabolomics_li2019 | https://static-content.springer.com/esm/art%3A10.1038%2Fs41591-019-0404-8/MediaObjects/41591_2019_404_MOESM2_ESM.xlsx | 25,133,786 | `214a31514d813687c2c7b0786c0c57e8c6fc9aaafc3a160418c06774a73f3fea` | 2026-11-29 | yes |
| cptac_BRCA_meta | https://cptac-pancancer-data.s3.us-west-2.amazonaws.com/data_freeze_v1.2_reorganized/BRCA/BRCA_meta.txt | 7,369 | `16d00a3022fbafa9d29e74c0ee689ae63279911f04aeef2d21344ed51a0a5cb7` | 2026-11-29 | yes |
| cptac_BRCA_survival | https://cptac-pancancer-data.s3.us-west-2.amazonaws.com/data_freeze_v1.2_reorganized/BRCA/BRCA_survival.txt | 2,444 | `5fbd6f8e00efb747f3a0c8b98415ab77914f65e086f0db11bf14d2c2ea90dc30` | 2026-11-29 | yes |
| cptac_CCRCC_meta | https://cptac-pancancer-data.s3.us-west-2.amazonaws.com/data_freeze_v1.2_reorganized/CCRCC/CCRCC_meta.txt | 10,979 | `c332231f3cbd204094236dfd302977e70bbdddcf0049e862b60dd10244d04dae` | 2026-11-29 | yes |
| cptac_CCRCC_survival | https://cptac-pancancer-data.s3.us-west-2.amazonaws.com/data_freeze_v1.2_reorganized/CCRCC/CCRCC_survival.txt | 2,365 | `79a02dd8f4bea4a5246d26c5d1433d4289961b34461f914ba305d1ec3bce9120` | 2026-11-29 | yes |
| cptac_COAD_meta | https://cptac-pancancer-data.s3.us-west-2.amazonaws.com/data_freeze_v1.2_reorganized/COAD/COAD_meta.txt | 11,672 | `5242103f57fb5d919ab7e228dd36c97b669915d6bee88ae1e5a43c3aa270295e` | 2026-11-29 | yes |
| cptac_COAD_survival | https://cptac-pancancer-data.s3.us-west-2.amazonaws.com/data_freeze_v1.2_reorganized/COAD/COAD_survival.txt | 2,196 | `42cb95dde9c4f67fd2cb33d30c86de0a3483bd9bec8f69ca024e44d514f51acb` | 2026-11-29 | yes |
| cptac_GBM_meta | https://cptac-pancancer-data.s3.us-west-2.amazonaws.com/data_freeze_v1.2_reorganized/GBM/GBM_meta.txt | 6,809 | `6617ef2f9010acec1eba09a765ca3e35e4ba2ea7ba75ba9e8734ed9ad94feecc` | 2026-11-29 | yes |
| cptac_GBM_survival | https://cptac-pancancer-data.s3.us-west-2.amazonaws.com/data_freeze_v1.2_reorganized/GBM/GBM_survival.txt | 2,206 | `92db5ea227ada51cecf14d9f3f8a79cb99489d30ac05e0cc071d1461ca6e659c` | 2026-11-29 | yes |
| cptac_HNSCC_meta | https://cptac-pancancer-data.s3.us-west-2.amazonaws.com/data_freeze_v1.2_reorganized/HNSCC/HNSCC_meta.txt | 12,087 | `3c9e32ff8b51b4a22f967ca753185e01d79f69d860f9530f5587314bd06c80ac` | 2026-11-29 | yes |
| cptac_HNSCC_survival | https://cptac-pancancer-data.s3.us-west-2.amazonaws.com/data_freeze_v1.2_reorganized/HNSCC/HNSCC_survival.txt | 2,476 | `fad996eb4d0744421b47bbda1b993b1430e917c78995b41f2f21e6ec7576a2c7` | 2026-11-29 | yes |
| cptac_LSCC_meta | https://cptac-pancancer-data.s3.us-west-2.amazonaws.com/data_freeze_v1.2_reorganized/LSCC/LSCC_meta.txt | 12,051 | `6c334bbd8c9c4acfc94709a7fea5fd0181efa0881cee8ce1793085a5281a9d99` | 2026-11-29 | yes |
| cptac_LSCC_survival | https://cptac-pancancer-data.s3.us-west-2.amazonaws.com/data_freeze_v1.2_reorganized/LSCC/LSCC_survival.txt | 2,471 | `58561010e511669bb8f5484f51aaad50862454c57de12a8f9ab02c73b31edc75` | 2026-11-29 | yes |
| cptac_LUAD_meta | https://cptac-pancancer-data.s3.us-west-2.amazonaws.com/data_freeze_v1.2_reorganized/LUAD/LUAD_meta.txt | 12,232 | `f9facf713af130ad097c56794f1fbc9107334e02ad9bf0df3958b40d68b6af10` | 2026-11-29 | yes |
| cptac_LUAD_survival | https://cptac-pancancer-data.s3.us-west-2.amazonaws.com/data_freeze_v1.2_reorganized/LUAD/LUAD_survival.txt | 2,485 | `ec420eae54ddc38eb4edc2b9ec5522f066f28f8e37675dde9394f59518de3080` | 2026-11-29 | yes |
| cptac_OV_meta | https://cptac-pancancer-data.s3.us-west-2.amazonaws.com/data_freeze_v1.2_reorganized/OV/OV_meta.txt | 6,029 | `ab6b3bb70460c682492a98f7620cbbeda61baab6e4d8bc1e25d19c0580390123` | 2026-11-29 | yes |
| cptac_OV_survival | https://cptac-pancancer-data.s3.us-west-2.amazonaws.com/data_freeze_v1.2_reorganized/OV/OV_survival.txt | 1,689 | `b1f5907fafb1594e39c6e3b196dfa791c3b8086ce0a9c6e4c93ad724553d3bb8` | 2026-11-29 | yes |
| cptac_PDAC_meta | https://cptac-pancancer-data.s3.us-west-2.amazonaws.com/data_freeze_v1.2_reorganized/PDAC/PDAC_meta.txt | 11,358 | `ce53f0acf92cbbbf165c8c27425c27b7b6de301c2e95279eaf124c37a2316d33` | 2026-11-29 | yes |
| cptac_PDAC_survival | https://cptac-pancancer-data.s3.us-west-2.amazonaws.com/data_freeze_v1.2_reorganized/PDAC/PDAC_survival.txt | 2,340 | `d953102e92d1cd8749d47b85fba99ad6fe67ff70737edf5bbbbe945033510ed4` | 2026-11-29 | yes |
| cptac_UCEC_meta | https://cptac-pancancer-data.s3.us-west-2.amazonaws.com/data_freeze_v1.2_reorganized/UCEC/UCEC_meta.txt | 13,972 | `4058a8420129dd37f4d9035e1d87beb70a800ce9cb42754f74e7ad3d35f3020b` | 2026-11-29 | yes |
| cptac_UCEC_survival | https://cptac-pancancer-data.s3.us-west-2.amazonaws.com/data_freeze_v1.2_reorganized/UCEC/UCEC_survival.txt | 2,212 | `2f5b5396a65d86a057275abf8f8ec9c3b3d6cd721179f705f8c19b74a19f4088` | 2026-11-29 | yes |
| cptac_gbm_proteome | https://cptac-pancancer-data.s3.us-west-2.amazonaws.com/data_freeze_v1.2_reorganized/GBM/GBM_proteomics_gene_abundance_log2_reference_intensity_normalized_Tumor.txt | 18,033,471 | `d7393915eb8ec10c1c48bea03d78cd9ee2a3477f7bb4b93f808ffade03c2f01b` | 2026-11-29 | yes |
| cptac_gdc_file_manifest | https://api.gdc.cancer.gov/files (CPTAC-2/3 STAR - Counts, tumour) | 204,032 | `d533c8d0962e3bc14b8ba03ed33897fb9042d00b89e171136b827ca267d86dc5` | 2026-11-29 | no (deleted after conversion) |
| depmap24q4_CRISPRGeneEffect.csv | https://ndownloader.figshare.com/files/51064667 | 428,678,699 | `3d8f3ec6dbf2db7ff834b79b508622ec0b226f3518003fe96ecf5a4fcf167e3b` | 2026-11-29 | no (deleted after conversion) |
| depmap24q4_Model.csv | https://ndownloader.figshare.com/files/51065297 | 645,696 | `b7a0c1385e6cef30132b56aff61f1261d11e3f490490b355c430d32ee0dbdcfa` | 2026-11-29 | yes |
| depmap24q4_OmicsExpressionProteinCodingGenesTPMLogp1.csv | https://ndownloader.figshare.com/files/51065489 | 506,628,654 | `2a71dc94110efcc0221eae821bb93a9f03b54bea16f005818911a09d33383d56` | 2026-11-29 | no (deleted after conversion) |
| gencode_v36_gtf | https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_36/gencode.v36.annotation.gtf.gz | 44,507,458 | `81359865bab048361cbeaf91c9441aac4c700b63978e6691d579d78bf2322d30` | 2026-11-29 | yes |
| hgnc_complete_set | https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt | 17,037,207 | `46b83736ec351f15e22331575dce2f08416c5233765b26a08c65e6b42e56b651` | 2026-11-29 | yes |
| metabric_data_clinical_patient.txt | https://media.githubusercontent.com/media/cBioPortal/datahub/1f0dbae0c4b335fabf6b836f4be1ecd560e21f8f/public/brca_metabric/data_clinical_patient.txt | 408,387 | `2a6bbadc6e4b2b07c0505559d438da959fc5c9aba55c7194abc394e2d6454995` | 2026-11-29 | yes |
| metabric_data_clinical_sample.txt | https://media.githubusercontent.com/media/cBioPortal/datahub/1f0dbae0c4b335fabf6b836f4be1ecd560e21f8f/public/brca_metabric/data_clinical_sample.txt | 299,020 | `9a2291e065e2a0a5337b4eaeb09836e70b1bc3e1ed17714a013b53515697e6dc` | 2026-11-29 | yes |
| metabric_data_mrna_illumina_microarray.txt | https://media.githubusercontent.com/media/cBioPortal/datahub/1f0dbae0c4b335fabf6b836f4be1ecd560e21f8f/public/brca_metabric/data_mrna_illumina_microarray.txt | 689,254,846 | `4470069455a4ed38ffed5d12513e468bbf5b9a57d66fa1162e7bd9a64889ab7a` | 2026-11-29 | no (deleted after conversion) |
| tcga_ACC_star_tpm | https://gdc.xenahubs.net/download/TCGA-ACC.star_tpm.tsv.gz | 20,537,076 | `7428a0dae182a9edfa838098761cd0afa5d791e024653090a3b35965b2d1a67a` | 2026-11-29 | no (deleted after conversion) |
| tcga_BLCA_star_tpm | https://gdc.xenahubs.net/download/TCGA-BLCA.star_tpm.tsv.gz | 116,449,832 | `491a4e6035599dded8655d0bcb36abb7d54f9814a7a4fa0255ea00cb6d84c239` | 2026-11-29 | no (deleted after conversion) |
| tcga_BRCA_star_tpm | https://gdc.xenahubs.net/download/TCGA-BRCA.star_tpm.tsv.gz | 342,300,776 | `d14b127a98e71e4aef15196bdee0f6b0c4d5a236a61fbc7b99ae7e825ed052cc` | 2026-11-29 | no (deleted after conversion) |
| tcga_CESC_star_tpm | https://gdc.xenahubs.net/download/TCGA-CESC.star_tpm.tsv.gz | 84,704,732 | `977137fde408f880c24ec866801e6ebc0b65aa62c0400857c98adc1c46446cae` | 2026-11-29 | no (deleted after conversion) |
| tcga_CHOL_star_tpm | https://gdc.xenahubs.net/download/TCGA-CHOL.star_tpm.tsv.gz | 11,957,443 | `37c5dc4e05a94cbb3e1cb226edea4fe428a4dff328d571da5d8fa0e3dab3c033` | 2026-11-29 | no (deleted after conversion) |
| tcga_COAD_star_tpm | https://gdc.xenahubs.net/download/TCGA-COAD.star_tpm.tsv.gz | 134,941,644 | `037e559cc9c3e34c979b9e75e7a5b2d31305127d638eea6963a737c8181cc603` | 2026-11-29 | no (deleted after conversion) |
| tcga_DLBC_star_tpm | https://gdc.xenahubs.net/download/TCGA-DLBC.star_tpm.tsv.gz | 13,359,971 | `bb0eca1aaa00e872e611ed1837280fd7a78928413706680fd0d62603d37cf0a0` | 2026-11-29 | no (deleted after conversion) |
| tcga_ESCA_star_tpm | https://gdc.xenahubs.net/download/TCGA-ESCA.star_tpm.tsv.gz | 67,189,685 | `2b2ea55e1c8e7f8dae5c3a9d5d5976d5360cde8ea0b34ce3438faa27acd91cda` | 2026-11-29 | no (deleted after conversion) |
| tcga_GBM_star_tpm | https://gdc.xenahubs.net/download/TCGA-GBM.star_tpm.tsv.gz | 52,431,838 | `22252a1f5c69bc27e45915e04a37321784b3622341f3a27e7789243a4c9b2652` | 2026-11-29 | no (deleted after conversion) |
| tcga_HNSC_star_tpm | https://gdc.xenahubs.net/download/TCGA-HNSC.star_tpm.tsv.gz | 151,842,761 | `a9edac563fbb8a6de251047f1ea571abdcc4d69cb7b352cda713b217c80c6d7d` | 2026-11-29 | no (deleted after conversion) |
| tcga_KICH_star_tpm | https://gdc.xenahubs.net/download/TCGA-KICH.star_tpm.tsv.gz | 24,942,297 | `4b433fcba9becbb3ca4e0829d2686d8a2dbd3d0a7ed1061511fe7a5ede0e02ec` | 2026-11-29 | no (deleted after conversion) |
| tcga_KIRC_star_tpm | https://gdc.xenahubs.net/download/TCGA-KIRC.star_tpm.tsv.gz | 178,315,217 | `70ab9bb0faa27cc76003626546c2f87658606a240781f591552d88176de3c3b9` | 2026-11-29 | no (deleted after conversion) |
| tcga_KIRP_star_tpm | https://gdc.xenahubs.net/download/TCGA-KIRP.star_tpm.tsv.gz | 89,010,323 | `f106735ddc6e4c1e26cef9fd0961c9b9bf17bdae6853da3091ceed14ba7fbccf` | 2026-11-29 | no (deleted after conversion) |
| tcga_LAML_star_tpm | https://gdc.xenahubs.net/download/TCGA-LAML.star_tpm.tsv.gz | 50,303,117 | `cf3c45d8be0899e71dc7d0decf4830deecc279d787e30a1fec3922b591298b05` | 2026-11-29 | no (deleted after conversion) |
| tcga_LGG_star_tpm | https://gdc.xenahubs.net/download/TCGA-LGG.star_tpm.tsv.gz | 154,741,311 | `19b43eba185ef5fa599177209ea6eea7315eddf559e4920054eaf318ef0f8904` | 2026-11-29 | no (deleted after conversion) |
| tcga_LIHC_star_tpm | https://gdc.xenahubs.net/download/TCGA-LIHC.star_tpm.tsv.gz | 103,292,380 | `90bff7e2227ecccf80e41b201a126260423100e16835eafe72ade73a360e2df8` | 2026-11-29 | no (deleted after conversion) |
| tcga_LUAD_star_tpm | https://gdc.xenahubs.net/download/TCGA-LUAD.star_tpm.tsv.gz | 168,463,406 | `460dab5f84d8fa7da8ef17c913d2816cd66a34e837908e64e0b3c7d65e3d40ee` | 2026-11-29 | no (deleted after conversion) |
| tcga_LUSC_star_tpm | https://gdc.xenahubs.net/download/TCGA-LUSC.star_tpm.tsv.gz | 160,216,338 | `ba4cc22264ef56bc6f53644223c815837e7a0a4e008677b9bc72b46ae89ec6bf` | 2026-11-29 | no (deleted after conversion) |
| tcga_MESO_star_tpm | https://gdc.xenahubs.net/download/TCGA-MESO.star_tpm.tsv.gz | 24,225,551 | `5a0478508499629cfd7f54ffeea84d42eaffdb477cf30f91045d556bd830dbd0` | 2026-11-29 | no (deleted after conversion) |
| tcga_OV_star_tpm | https://gdc.xenahubs.net/download/TCGA-OV.star_tpm.tsv.gz | 132,552,458 | `fced19956ba76ac133608fd9eb3cd4ba0cc5f452ac1eae65fd3e331371540f8a` | 2026-11-29 | no (deleted after conversion) |
| tcga_PAAD_star_tpm | https://gdc.xenahubs.net/download/TCGA-PAAD.star_tpm.tsv.gz | 52,024,338 | `ba3a9c263486c8c52942a338cc2b95cc1ea9031b66a8462d7e20579fd6d4add7` | 2026-11-29 | no (deleted after conversion) |
| tcga_PCPG_star_tpm | https://gdc.xenahubs.net/download/TCGA-PCPG.star_tpm.tsv.gz | 50,450,206 | `276560c1e42221ab7da8b9d4a80664c610272bac833941dff1bbfce659ace7e4` | 2026-11-29 | no (deleted after conversion) |
| tcga_PRAD_star_tpm | https://gdc.xenahubs.net/download/TCGA-PRAD.star_tpm.tsv.gz | 153,677,507 | `ec9ef713e6c876bdb29441938435f76fdecf2d1a67b35ecb4cafbff677300dec` | 2026-11-29 | no (deleted after conversion) |
| tcga_READ_star_tpm | https://gdc.xenahubs.net/download/TCGA-READ.star_tpm.tsv.gz | 46,687,874 | `afe14c978aae69a691104c44c45062cd4ffad1e3cc9a9fa31c4c82f9ad26f45c` | 2026-11-29 | no (deleted after conversion) |
| tcga_SARC_star_tpm | https://gdc.xenahubs.net/download/TCGA-SARC.star_tpm.tsv.gz | 71,379,190 | `2a0a88d111f1cd87057b432de27546c1b182e714e1f7c2df0895c63877946dc0` | 2026-11-29 | no (deleted after conversion) |
| tcga_SKCM_star_tpm | https://gdc.xenahubs.net/download/TCGA-SKCM.star_tpm.tsv.gz | 126,448,471 | `09be254086cabbdbe7ef2ef5e1d8f497eaee0c03591f3f86bf49d0dc9ec70b6f` | 2026-11-29 | no (deleted after conversion) |
| tcga_STAD_star_tpm | https://gdc.xenahubs.net/download/TCGA-STAD.star_tpm.tsv.gz | 147,329,295 | `6c0d00fe28a25e1fd41905f9c818ec39bd6f15694f85bde4609a1522adde665c` | 2026-11-29 | no (deleted after conversion) |
| tcga_TGCT_star_tpm | https://gdc.xenahubs.net/download/TCGA-TGCT.star_tpm.tsv.gz | 46,623,754 | `f056e1495f9c2652d44e2306ebd18490840ecb684d3c2ee5817296cd3619f96f` | 2026-11-29 | no (deleted after conversion) |
| tcga_THCA_star_tpm | https://gdc.xenahubs.net/download/TCGA-THCA.star_tpm.tsv.gz | 157,428,562 | `65fa6229fb0eb17c035ed733bf57a77d21517624bdf1efdb8c4a4b1b9da98454` | 2026-11-29 | no (deleted after conversion) |
| tcga_THYM_star_tpm | https://gdc.xenahubs.net/download/TCGA-THYM.star_tpm.tsv.gz | 34,879,453 | `6c6611d6a6d590127cef4b0601db792dabd0fdfd94ca7f6c4e0b652cc09312e8` | 2026-11-29 | no (deleted after conversion) |
| tcga_UCEC_star_tpm | https://gdc.xenahubs.net/download/TCGA-UCEC.star_tpm.tsv.gz | 159,929,741 | `0a23ba6fa2e999ac5c64f4e8d104e6374c2aa957420a18317257e528df004806` | 2026-11-29 | no (deleted after conversion) |
| tcga_UCS_star_tpm | https://gdc.xenahubs.net/download/TCGA-UCS.star_tpm.tsv.gz | 16,763,520 | `df359ef7a35c9b0b4bd9ab268dd7e9983588d1c04316734af233239f8541e251` | 2026-11-29 | no (deleted after conversion) |
| tcga_UVM_star_tpm | https://gdc.xenahubs.net/download/TCGA-UVM.star_tpm.tsv.gz | 19,340,486 | `acac86a115e4e443202ded7b6efbeeb52a2ba779c24673841096729d394a2673` | 2026-11-29 | no (deleted after conversion) |
| tcga_cdr | https://api.gdc.cancer.gov/data/1b5f413e-a8d1-4d10-92eb-7c4ae739ed81 | 2,945,129 | `ea594c0fbb6731477c7ac511fab449ca9c38b0d42d269591ed9f5c4090e75a5a` | 2026-11-29 | yes |

CPTAC RNA files are not listed here; they are in `cptac_gdc_files.csv` with their GDC md5 values. Each was verified on download.

## Disk and transfer footprint

- **Downloaded:** about 4.9 GB of logged files (sum of `bytes` in `downloads.json`). The CPTAC RNA stream adds about 4.4 GB uncompressed; it arrives gzip-tarred, so the wire size is smaller. In addition, 0.74 GB was downloaded and discarded when we evaluated the Toil matrix. The largest raw files never exist on disk together, because each TCGA cohort file is deleted right after conversion.
- **On Drive** (`$GEYNIUS_DRIVE/geynius-research/data/processed/`): 1.3 GB of processed files. Their sha256 values are in `manifest.json`, which is copied to `inputs/manifest.json`.
- **On the laptop after cleanup:** `data/processed` holds 6.7 MB of CSV/TSV tables. The parquet files were deleted locally after the Drive copies passed the sha256 check. `data/raw` holds under 30 MB of small clinical and reference files. Re-running `fetch_all.py` locally rebuilds anything that is missing.
- **Peak RAM:** 1.65 GB (TCGA step).
- **Wall time on the laptop:** TCGA about 9 min, CPTAC about 8 min (8 parallel GDC requests; a single stream ran at about 1 MB/s), DepMap about 3 min, METABRIC about 1 min.
