# Foundation-model embeddings (arm E): model choice, preprocessing and run protocol

**Owner:** Foundation Model department · **Date:** 2026-11-29 · **Protocol:** v1.0 §4 (arm E), §4 leakage rule 3
**Code:** `src/geynius_research/fm/`, `notebooks/colab/01_embed_bulk_fm.ipynb`, `scripts/fm/embed_local.py`
**Outputs (data contract):** `$GEYNIUS_DATA/features/<dataset>/emb.parquet` (primary), `emb2.parquet` (secondary), `path.parquet` (arm P). Full provenance goes to `MyDrive/geynius-research/outputs/` (`embeddings_<model>_<dataset>.parquet`, `*.manifest.json`, `run_manifest.json`).

## 1. Decision

| Role | Model | Pretraining data | TCGA in pretraining? | Licence | Readout used | Dim |
|---|---|---|---|---|---|---|
| **Primary (`emb`)** | **BulkFormer-Atlas** (`atlas-infonce-epoch10-update320000`) | 1,028,046 ARCHS4 human bulk RNA-seq profiles | **No** | MIT | native CLS (authors' sample feature) | 1,024 |
| **Secondary (`emb2`)** | **BulkRNABert, GTEx+ENCODE checkpoint** (`bulk_rna_bert_gtex_encode`) | GTEx + ENCODE bulk RNA-seq | **No** | Apache-2.0 | mean of layer-4 gene tokens (authors' readout) | 256 |
| Reference only | BulkRNABert, TCGA checkpoint (`bulk_rna_bert_tcga`) | TCGA bulk RNA-seq (label-free MLM) | **Yes** | Apache-2.0 | mean of layer-4 tokens | 256 |

**Why this choice.**
1. *Clean external validity.* Neither the primary nor the secondary model saw TCGA during pretraining, so TCGA cross-validation is not inflated by unsupervised memorisation of the test patients. Protocol leakage rule 3 then becomes a non-issue for the primary analysis rather than a caveat. The TCGA-pretrained BulkRNABert is still embedded as a *reference*. It costs about 30 minutes of GPU time and allows (a) direct comparison with published numbers (Song et al. 2026, BulkRNABert C-index about 0.75) and (b) a leakage probe: the TCGA-minus-GTEx/ENCODE BulkRNABert gap on TCGA folds versus on CPTAC/METABRIC.
2. *Strength and recency.* BulkFormer-Atlas is the newest and largest public bulk model (242 M parameters; released 2026-11-04). The authors report that "Atlas + HVG" is ranked 1st of 19 entries on the PRIMO patient-level bulk benchmark, and Atlas alone 8th; these are the authors' own figures from a leaderboard snapshot. BulkRNABert is the established bulk-RNA baseline in the prognosis literature (ML4H 2025; used by Song et al. 2026).
3. *Different inductive biases.* The two models differ in architecture (16-layer, 1,024-wide encoder on a 4,096-gene panel vs a 4-layer, 256-wide encoder on all 19,062 genes), tokenisation (linear projection of log2 TPM vs 64 expression bins) and pretraining corpus (ARCHS4 vs GTEx/ENCODE). If the conclusion about flux redundancy holds for both, it does not depend on one model.
4. *Runs on free Colab.* Both fit a T4 (16 GB) with room to spare, with weights of 970 MB and 24 MB.

## 2. Candidate review (verified 2026-11-29)

| Model | Modality | Weights / code | Licence | Framework | Input | Embedding | Fits free T4? | Verdict |
|---|---|---|---|---|---|---|---|---|
| **BulkFormer-Atlas** (Kang et al., *Cell Systems* 2026, [doi:10.1016/j.cels.2026.101657](https://doi.org/10.1016/j.cels.2026.101657)) | bulk | [github.com/KangBoming/BulkFormer](https://github.com/KangBoming/BulkFormer) (commit `cec8b905`); weights on the authors' [Google Drive](https://drive.google.com/drive/folders/1OTLnUnnorCqL3nNVK0hfk0Om006WCsrJ), sha256-pinned in the package manifest | MIT | PyTorch | Ensembl IDs; log2(TPM+1) on a 41,623-gene normalisation axis; 22,636 coding-gene vocabulary; fixed panel of ≤ 4,096 observed genes + CLS; missing = −10 | CLS 1,024 (we also save the token mean) | Yes: 970 MB fp32, 4,097 tokens | **Primary** |
| BulkFormer-Latest (same repo) | bulk | same, [Drive](https://drive.google.com/drive/folders/1wKXEgKk_oPkmaCITi4ASs-05FHl6qkvZ) | MIT | PyTorch + torch-geometric | ln(TPM+1), all 19,973 genes | 768 per gene (mean-pooled) | Yes (2.7 GB peak at batch 2 on A800) | Not used. The authors recommend Atlas for sample-level tasks, Latest scored lower on PRIMO (14th, or 6th + HVG), and the epoch-20 checkpoint has not been benchmarked |
| BulkFormer original 37M–147M (2025 preprint models) | bulk | same repo, `docs/original-paper.md` | MIT | PyTorch | 20,010 genes | 640 | Yes | Superseded by Atlas/Latest |
| **BulkRNABert** (Gélard et al., [PMLR 259, 2025](https://proceedings.mlr.press/v259/gelard25a.html)) | bulk | JAX checkpoints in [instadeepai/multiomics-open-research](https://github.com/instadeepai/multiomics-open-research) (commit `bfdc2ab8`): `bulk_rna_bert_tcga`, `bulk_rna_bert_gtex_encode`, `bulk_rna_bert_gtex_encode_tcga`; PyTorch port on [HF InstaDeepAI/BulkRNABert](https://huggingface.co/InstaDeepAI/BulkRNABert) | Apache-2.0 | JAX/Haiku (official); PyTorch (HF; ours) | 19,062 Ensembl genes (`common_gene_id.txt`); log10(1+TPM) / normalisation factor; 64 equal-width bins | mean of layer-4 tokens, 256 | Only with memory-efficient attention (see §4.2) | **Secondary** (GTEx+ENCODE); reference (TCGA) |
| scFoundation (Hao et al., *Nat Methods* 2024) | single-cell (has a `--input_type bulk` mode) | [biomap-research/scFoundation](https://github.com/biomap-research/scFoundation); weights on SharePoint | code Apache-2.0; **weights: non-commercial research only, revocable, governed by PRC law** ([MODEL_LICENSE](https://github.com/biomap-research/scFoundation/blob/main/MODEL_LICENSE)) | PyTorch | 19,264 gene symbols | 512 (pooled to cell vector) | Yes | Rejected: restrictive licence; pretrained on single cells; bulk TCGA survival C-index about 0.62 alone (Liu et al. 2026, *Bioinf Adv* vbag076) |
| Geneformer / scGPT / GeneCompass / UCE | single-cell | HF / GitHub | Apache/MIT/various | PyTorch | rank or binned tokens over about 2–4k expressed genes per cell | 256–1,280 | Yes | Rejected: single-cell pretraining. The BulkFormer paper shows lower performance on bulk tasks, and UCE on bulk TCGA gives C-index about 0.64 (Song et al. 2026, [arXiv:2505.07683](https://arxiv.org/abs/2505.07683)). Modality mismatch with bulk RNA-seq |
| MOJO (InstaDeep, PMLR 306, 2026) | bulk RNA + methylation | same InstaDeep repo | Apache-2.0 | JAX | needs paired methylation | — | Yes | Out of scope (needs methylation; TCGA-pretrained) |

## 3. Does BulkFormer's pretraining include TCGA or CPTAC samples?

**Short answer.** To the best of what can be checked, no for the model we use (Atlas). It cannot be audited at the sample level.

- **Atlas** (our primary). The released model card and `training_config.json` (files in the authors' Drive bundle, sha256-pinned) state: *"Training used 1,028,046 ARCHS4 profiles and 1,548 validation profiles, with no GSE overlap between those splits."* ARCHS4 ([Lachmann et al., *Nat Commun* 2018](https://doi.org/10.1038/s41467-018-03751-6); [maayanlab.cloud/archs4](https://maayanlab.cloud/archs4/)) re-aligns public raw reads from GEO/SRA. TCGA (dbGaP phs000178) and CPTAC (phs001287) RNA-seq reads are **controlled access** at the GDC and are not deposited in GEO/SRA, so TCGA and CPTAC patient profiles are not expected to be in ARCHS4. METABRIC is a microarray study (EGA), so it is not in ARCHS4 either.
- **Caveats.** (1) The list of training samples is not released, so this cannot be verified sample by sample. (2) ARCHS4 does contain public cancer cell-line RNA-seq. CCLE/DepMap lines, or GEO re-sequencing of them, may be present, so **CCLE embeddings are not guaranteed to be pretraining-free**. CCLE is used only for the Q5 metabolism validation, not for survival. (3) The authors state that overlap between pretraining and the anonymised PRIMO cohorts "has not been fully audited".
- **Original BulkFormer** (2025 preprint models; not used). PreBULK has 522,769 profiles "from public repositories including the Gene Expression Omnibus (GEO)" and ARCHS4 ([bioRxiv 10.1101/2025.06.11.659222](https://www.biorxiv.org/content/10.1101/2025.06.11.659222.full)). TCGA appears only in downstream tasks. However, the original release ships a gene graph file named `G_tcga.pt`, which suggests that the GCN's co-expression graph may have been computed from TCGA expression. That is a weak, label-free form of exposure. It does **not** affect Atlas, which has no graph module.
- **BulkRNABert-GTEx+ENCODE** (secondary). GTEx (normal tissue) and ENCODE contain no TCGA/CPTAC patients. ENCODE includes cancer cell lines (for example K562 and HepG2).

## 4. Preprocessing, exactly as in each paper

**Common input** (from `scripts/data`, identical on the laptop and on Colab): samples × GENCODE v36 protein-coding Ensembl IDs (no version), linear TPM, float32. TCGA/CPTAC come from GDC STAR `tpm_unstranded`, so TPM is computed over all genes and **not renormalised after subsetting**. Primary tumour, one sample per patient. Every input's sha256 is written to `outputs/inputs_fingerprint.json` and to each manifest.

### 4.1 BulkFormer-Atlas
- `bulkformer.prepare_atlas_input(df, input_scale="tpm")` → log2(TPM+1) aligned to 22,636 coding positions. Genes absent from a dataset are −10 (unavailable). Already-normalised TPM is not rescaled.
- **Input panel.** We use the official selection rule (`select_variable_genes`: the 4,096 highest-variance observed genes, stable ties, vocabulary order), applied **once**: variance is computed on TCGA, genes are restricted to those observed in every sample of TCGA, CPTAC, METABRIC and CCLE, and the panel is shared by all datasets (`outputs/bulkformer_atlas_panel.json`). A shared panel is needed so that a model trained on TCGA can be applied to CPTAC and METABRIC. The selection is label-free, but it is transductive with respect to TCGA test folds. The authors' PRIMO protocol makes the same choice. We disclose this; a training-fold panel is possible as a sensitivity analysis.
- **Readout.** CLS before the projection head, encoded with no masking or noise. Our batch loop reproduces `bulkformer.extract_atlas` **exactly** (max abs diff 0.0 on CPU, checked 2026-11-29). We also store the mean of the gene tokens (`mean_*`).
- **Measured vocabulary coverage** (GENCODE v36 protein-coding inputs): TCGA 19,804 / 22,636 (87.5 %), METABRIC 18,252 (80.6 %), CCLE 19,114 (84.4 %); CPTAC is pending its data build. The panel needs only 4,096 genes observed everywhere, so coverage is not limiting.

### 4.2 BulkRNABert
- Official preprocessing (`preprocess_omic` + `BinnedOmicTokenizer`): x = log10(1+TPM) / *f*, ids = digitize(x, linspace(0,1,64)), clipped to [0, 63], TPM = 0 → bin 0. *f* = 5.8736 for GTEx+ENCODE and 5.5472 for TCGA. Genes are ordered as in `common_gene_id.txt` (19,062). **Missing genes = TPM 0**, as in the official `preprocess_tcga_rna_seq_dataset`.
- **Implementation.** We use our own PyTorch port (`fm/bulkrnabert.py`) that loads the official JAX checkpoints, for two reasons. (a) The official PyTorch code materialises the 19,062² attention matrix (8 heads × 363 M floats ≈ 11.6 GB per sample per layer in fp32), which does not fit a T4. We use `scaled_dot_product_attention`, which is mathematically identical and memory-efficient. (b) The TCGA-free GTEx+ENCODE model exists only as JAX parameters. Against the official JAX/Haiku implementation (512-gene truncation of the real checkpoints), our port has relative L2 error 1.1 × 10⁻⁶ and the tokenizer is identical (`scripts/fm/embed_local.py --check-jax`).
- **Note.** The Hugging Face `model.safetensors` is **not** the JAX `bulk_rna_bert_tcga` checkpoint: it has 66 vs 64 expression rows, and every tensor differs (checked 2026-11-29; the HF `jax_params/params.joblib` is byte-identical to the GitHub TCGA checkpoint). We use the GitHub checkpoints described in the paper.
- **Measured coverage:** TCGA 16,905 / 19,062 (88.7 %), METABRIC 16,450 (86.3 %), CCLE 16,870 (88.5 %). The 2,157 vocabulary genes missing from our inputs are **non-coding** (1,244 lncRNA, about 570 pseudogenes, 131 snoRNA, 87 miRNA, …), because the study inputs are protein-coding only. They are zero-filled, as in the official code, but this shifts the input away from the pretraining distribution (about 11 % of tokens set to bin 0). See risk R2.

### 4.3 METABRIC (microarray) harmonisation
Illumina HT-12 log2 intensities are not TPM. Each METABRIC sample is **quantile-mapped** onto the TCGA-BRCA reference distribution of log2(TPM+1): the mean sorted profile over shared genes, using `tcga_samples.csv` cohorts. The result is back-transformed to pseudo-TPM before either model's own preprocessing. The mapping is sample-wise and label-free, so it is fold-safe, and it is recorded in the manifest. `METABRIC_MODE="none"` is available as a sensitivity analysis.

## 5. Run protocol (Colab) and expected runtime

- `notebooks/colab/01_embed_bulk_fm.ipynb` performs: Drive mount → `pip install -e MyDrive/geynius-research/code` (GIT_COMMIT logged) → build any missing inputs with `scripts/data/fetch_all.py` from the public sources → sha256 of the inputs → arm P → three models × four datasets → publish to `$GEYNIUS_DATA/features`.
- **Resumable.** Each chunk of 256 samples is written atomically to `outputs/_chunks/`. A restart skips finished chunks, and a fingerprint (input sha256, weights sha256, panel, precision) stops the run rather than mixing incompatible chunks. Resume was tested locally: deleting a chunk and re-running gives a byte-identical output parquet.
- **Precision.** fp32 by default. On a GPU, half precision (fp16 on T4, bf16 on Ampere and newer) is used only if it reproduces fp32 on a probe batch (minimum cosine ≥ 0.999 and relative L2 ≤ 1 %). The decision is made once per model and recorded.
- **Seeds.** Python, NumPy and torch are seeded at 0, with deterministic cuDNN and TF32 off. Inference has no stochastic step.
- **Runtime.** About 14,600 samples: TCGA 9,837, METABRIC 1,980, CCLE 1,673, CPTAC about 1,100. Figures are from FLOP counts (Atlas about 2.8 TFLOP/sample; BulkRNABert about 1.6 TFLOP/sample, dominated by 19k-token attention), cross-checked with measured M1-MPS speeds (Atlas 8.0 s/sample, BulkRNABert 4.7 s/sample):

| Model | T4 fp16 (expected if the probe passes) | T4 fp32 (fallback) |
|---|---|---|
| BulkFormer-Atlas | about 0.1–0.2 s/sample → **25–50 min** | about 0.5–0.7 s → 2–3 h |
| BulkRNABert (each checkpoint) | about 0.1–0.15 s/sample → **25–40 min** | about 0.4 s → 1.5–2 h |
| **All three models** | **about 1.5–2.5 h** | about 5–7 h (2–3 sessions; resumes automatically) |

Add about 10 min for loading and the Atlas panel pass, about 5 min for arm P, and 30–60 min **once** if the inputs must be downloaded and built on Colab. The notebook logs measured seconds per sample and an ETA after the first chunk; the manifest stores the actual runtime.

## 6. Risks

| # | Risk | Mitigation / status |
|---|---|---|
| R1 | Atlas panel is transductive across TCGA folds (label-free) | Disclosed. The same choice is made in the authors' protocol. A training-fold panel can be run as a sensitivity analysis (one more embedding pass per fold). |
| R2 | BulkRNABert vocabulary includes 2,157 non-coding genes that are absent from our protein-coding inputs and zero-filled | Matches the official code but is off-distribution. *Optional fix:* the Data department adds those genes (GDC STAR TPM has them) to a TCGA/CPTAC FM-only matrix. This is not possible for METABRIC or CCLE. Coverage is reported per dataset. |
| R3 | METABRIC is a microarray and both FMs are RNA-seq models | Quantile mapping to TCGA-BRCA (§4.3); "none" mode as sensitivity analysis. METABRIC FM results should be interpreted as a platform-shift stress test (protocol Q4). Pathway scores (arm P) are rank- or within-sample-based and use the raw log2 intensities. |
| R4 | CCLE may overlap with ARCHS4 pretraining | Only affects the Q5 validation, not survival; disclosed. |
| R5 | Google Drive download quota for the 970 MB Atlas weights (gdown) | The first successful download is cached in `MyDrive/geynius-research/models/` and sha256-verified, so later runs copy from Drive. If gdown is blocked, open the authors' Drive folder, use "Add shortcut to Drive", and copy the files into `models/bulkformer_atlas/`. |
| R6 | Gene-ID versions: our inputs use GENCODE v36; Atlas vocabulary and BulkRNABert gene list come from other releases | Matching is on stable Ensembl IDs without version. Coverage is measured and logged (§4). |
| R7 | GDC STAR TPM differs slightly from each model's pretraining quantification (ARCHS4 uses kallisto; GTEx/ENCODE use RSEM) | Inherent to any frozen FM use. External validation (CPTAC uses the same GDC pipeline as TCGA) checks transfer. |
| R8 | Free Colab disconnects or runtime limits | Chunk checkpoints and an automatic resume. At most one chunk (256 samples) of work is lost. |

## 7. Pathway-activity control (arm P) and PCA baselines (arms R and M)
`src/geynius_research/features/baselines.py`:
- `PCAFeatures` (sklearn transformer): log2(TPM+1) → top-k variance genes → centre → PCA, all fitted in `fit`, so it is fold-safe inside the nested CV. The defaults (5,000 genes, 50 PCs) follow protocol §4; `genes=` restricts to Human-GEM genes for arm M.
- `pathway_activity`: PROGENy (14 pathways, top-500 footprints, univariate linear model per sample; agrees with `decoupler.mt.ulm` to 3 × 10⁻¹⁴) and MSigDB Hallmark (50 sets, ssGSEA with α = 0.25, no between-sample normalisation). Both are sample-wise. The networks come from decoupler-py 2.x / OmniPath and are cached with sha256 in `$GEYNIUS_DATA/raw/networks/`. `scripts/fm/pathway_features.py` (also run inside notebook 01) writes `features/<dataset>/path.parquet`.

## 8. Reproducibility record
Pinned: BulkFormer commit `cec8b90587691341f44e9ac6b46ce18c82c60bcd` (package 2.0.1; Atlas `model.pt` sha256 `7ea977cb…3daeb`); InstaDeep commit `bfdc2ab8d7692aa6fba0f7879b4886a73ec6c700` (GTEx+ENCODE params sha256 `dc5ef813…74fc7`, TCGA params `f78ccef0…2a2`, gene list `ce44c2b5…ec5`). Every run writes model, weights sha256, input sha256, gene coverage, precision check, batch and chunk sizes, runtime, GPU, package versions and git commit to `embeddings_<model>_<dataset>.manifest.json` and `run_manifest.json`.
