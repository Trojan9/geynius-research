# Literature Review: Foundation-model embeddings vs mechanistic metabolic fluxes for cancer prognosis

**Owner:** Writing & Literature department, Geynius Research
**Study branch:** `study/fm-vs-flux`
**Compiled:** 29 November 2026
**Bibliography:** `paper/references.bib` (131 entries; citation keys used below as `[@key]`)

---

## 0. Method (systematic-style)

**Question (PICO-style).** In patients with solid tumours profiled by bulk RNA-seq (P), do features from patient-specific genome-scale metabolic models (GEMs) (I1) or transcriptomic foundation-model (FM) embeddings (I2) predict overall survival better than clinical covariates, raw expression or pathway activity (C)? Do they add to each other? Outcomes (O): discrimination (C-index), calibration (integrated Brier score), transfer to external cohorts, and sample efficiency.

**Sources.** PubMed, Europe PMC, bioRxiv, arXiv and publisher pages, searched through web search plus the Crossref REST API (`query.bibliographic`). Window: 2015 to November 2026. Older papers were included only when they are the canonical method or statistics reference (for example E-Flux 2009, pFBA 2010, Cox 1972, Harrell 1996).

**Search strings (combined with AND/OR).**
- *GEM + ML:* "genome-scale metabolic model" AND (machine learning OR survival OR prognosis); "flux balance analysis" AND cancer AND (TCGA OR patient-specific); "metabolic flux" AND biomarker AND cancer.
- *Foundation models:* (foundation model OR transformer OR "language model") AND (bulk RNA-seq OR transcriptom*) AND (survival OR prognosis); "single-cell foundation model" AND (benchmark OR zero-shot OR baseline).
- *Survival benchmarks:* "survival prediction" AND benchmark AND (multi-omics OR TCGA).
- *Prior knowledge:* (biologically informed OR pathway-guided OR knowledge-primed) AND (neural network OR deep learning); random gene signatures AND outcome.
- *Validation sources:* CCLE metabolomics; DepMap CRISPR essentiality; tumour metabolomics atlas; CPTAC proteogenomic.

**Screening.** Titles and abstracts were screened for relevance to one of five themes (A to E below). Full text or the publisher abstract was read for the core papers, marked **[core]**. Supporting method or statistics references are summarised in a short table (§F).

**Verification rule.** Every entry in `references.bib` was checked to exist:
- DOI entries were resolved against `api.crossref.org/works/{doi}`. The returned title and first author were matched by hand, then the BibTeX was pulled from `doi.org` by content negotiation. Nothing was typed from memory.
- PMLR and arXiv entries were checked on `proceedings.mlr.press` and `export.arxiv.org`.
- One planned DOI (Agren 2014, guessed as `10.1002/msb.20145122`) returned 404. It was corrected through a Crossref search to `10.1002/msb.145122`.
- The Troppo paper turned out to be Vieira et al. 2022, so its key was renamed `vieira2022troppo`.

**Evidence levels used below.**
- **F** = full text or the methods were read for this review.
- **A** = publisher or preprint abstract plus search snippets.
- **K** = a canonical paper whose main claim is widely established. Its existence was verified, but its text was not re-read for this review.

**Limitations.** Google Scholar was not used because it blocks automated access. A "not found" result means not found in several targeted searches. It does not prove absence.

---

## 1. Novelty summary (read this first)

### 1.1 Key prior works that define our novelty

| # | Paper | What it shows | What it leaves open (our gap) |
|---|---|---|---|
| 1 | **FluxAtlas** [@kohli2026fluxatlas] | Builds Human1 + ftINIT + GECKO + pFBA models for more than 10,000 TCGA tumours in 28 types. Survival models on flux reach Uno C about 0.65. Flux beats mutation data but is **worse than transcriptomic and clinical models** and no better than TF activity. Flux features "significantly contributed" to an ensemble. No external validation. | No FM comparison. No metabolic-gene-only or shuffled-network control, so it cannot tell whether mechanism matters. No learning curves. No external cohorts. Fluxes not checked against measured tumour metabolomics. |
| 2 | **Song et al. 2026** [@song2026multimodal] | Zero-shot FM embeddings (including BulkRNABert) across TCGA. Single-modality embeddings are **not substantially better than 5 clinical features**. Fusing modalities helps. | No mechanistic or metabolic features. No small-sample analysis. No external transcriptomic cohort. |
| 3 | **Liu et al. 2026** [@liu2026scfsurv] | scFoundation embeddings of bulk TCGA across 25 cancers. Embeddings alone C about 0.62. Embeddings + expression + clinical about 0.72. | Same gaps as Song et al. Single-cell FM applied out of domain. |
| 4 | **BulkFormer** [@kang2026bulkformer]; **BulkRNABert** [@gelard2025bulkrnabert] | Bulk-RNA FMs claiming gains on prognosis. BulkRNABert is pretrained on TCGA. | Self-benchmarked. Baselines are not tuned to equal budgets. TCGA pretraining makes TCGA-internal evaluation potentially optimistic. No mechanistic comparator. |
| 5 | **FM-vs-baseline critiques** [@kedzierska2025; @ahlmanneltze2025; @boiarsky2024; @csendes2025; @wenteler2024perteval; @gross2024robust; @smith2020] | Across zero-shot cell embedding, perturbation prediction, annotation and bulk survival, FMs or deep representations often **fail to beat simple linear, PCA or identity baselines**. | Not tested on prognosis against a *knowledge-based* comparator. Silent on whether mechanistic priors help where FMs do not. |
| 6 | **Survival benchmarks** [@herrmann2021benchmark; @yuan2014; @wissel2023; @wissel2025survboard] | Molecular data add little over clinical covariates. Many complex models fail to beat penalised Cox. Multi-omics models are not noise-robust. | No flux features. No FMs (except as later benchmark targets). |
| 7 | **Angione–Occhipinti line** [@zampieri2019mlgem; @magazzu2021; @culley2020; @occhipinti2024tcb; @verma2024crossattention; @doan2025breast; @eftekhari2026ovarian] | Flux as a "view" improves multi-view or multimodal models. The opinion piece argues for mechanism-aware AI. | Tested in single cohorts. No FM comparator. No network-shuffling control. Results inside one lab's pipelines. |
| 8 | **Random-signature and prior-knowledge critiques** [@venet2011; @esserskala2023] | Random gene signatures are often prognostic. Biology-inspired network interpretations can be unstable. | Motivates our shuffled-network and metabolic-gene-only controls, which no flux-prognosis paper has run. |
| 9 | **Flux-validation literature** [@machado2014; @opdam2017; @vieira2022troppo; @benedetti2023; @li2019ccle] | Transcriptome-constrained flux predictions often do not beat transcriptome-free pFBA. Gene–metabolite covariation in tumours is limited. | No prognostic flux paper reports agreement between the fluxes it uses and measured metabolism. |
| 10 | **Human2** [@luo2026human2] | Next-generation human GEM reconstructed with LLM assistance, with GTEx-contextualised sex and age models. | Not applied to prognosis. We can report Human-GEM vs Human2 sensitivity if the Human2 model files are public (**TBD**). |

### 1.2 Gap statement (3 sentences)

> Patient-specific metabolic fluxes and transcriptomic foundation-model embeddings are each proposed as better representations of tumour RNA for prognosis. They have only been evaluated in isolation, on different cohorts, splits and baselines, and each has underwhelmed on its own: flux trails transcriptomics in FluxAtlas, and FM embeddings barely beat five clinical covariates. No study has compared the two head-to-head and in combination on identical folds across many cohorts, sample-size regimes and external datasets, with controls that separate the value of mechanistic network structure from metabolic gene selection or random structure. Nor has any prognostic flux study checked its fluxes against measured metabolism. It therefore remains unknown whether mechanism adds anything that large-scale pretraining does not.

### 1.3 Logical core reviewers will press on
Fluxes are a deterministic function of the same RNA (plus a fixed network). By the data-processing inequality, they cannot hold more information about survival than the RNA itself. Any gain must therefore come from **inductive bias**: dimensionality reduction guided by stoichiometry, which helps finite-sample estimation. FM embeddings are also deterministic functions of the RNA, but carry inductive bias learned from pretraining corpora. The study is thus a test of *which inductive bias helps finite-sample survival learning, and when*. The learning curves (Fig 3) and the shuffled-network control (Fig 5) are the decisive experiments. Related literature: the knowledge-vs-data debate [@baker2018; @alber2019; @karniadakis2021] and tabular FMs for small data [@hollmann2025tabpfn].

---

## 2. Theme A: Genome-scale metabolic models (GEMs), flux inference and ML for prognosis

### [core] Kohli et al. 2026, *Cell Reports*: FluxAtlas [@kohli2026fluxatlas] (F)
- **Claim:** A pan-cancer metabolic flux atlas identifies tumour-selective dependencies and prognostic biomarkers.
- **Data:**
  - More than 10,000 TCGA tumours in 28 types.
  - 16 types with at least 10 matched normals for tumour-vs-normal comparisons.
  - DepMap CRISPR, GDSC drug response.
  - A 120-pair colorectal cohort (asparagine synthesis; not survival).
- **Method:**
  - Human1 (13,082 reactions) with ftINIT (TPM > 1).
  - GECKO 3 enzyme constraints.
  - Radial-diffusion nutrient uptake bounds.
  - pFBA (maximise biomass, then minimise total flux).
  - Survival models: RSF, Cox elastic net, GBSA and kernel survival SVM, over five train/test splits stratified by tissue.
- **Result:**
  - RSF on flux reached Uno C about 0.65, described by the authors as "modest".
  - Flux beat mutation data but was worse than transcriptomic and clinical models and did not beat TF activity.
  - Flux "significantly contributed" to the ensemble; biotin uptake was the top feature.
  - Wet-lab validation was of dependencies, not prognosis.
- **Relevance:** Direct precedent. Its survival result is our prior: flux alone is likely weaker than RNA. Our question is therefore about *complementarity, sample efficiency and transfer*, not flux superiority.
- **Gap:** No FM comparator. No ablation of network structure. No external survival validation. Ensemble C-index not reported in the text. Different pipeline (ftINIT + GECKO) from the E-Flux/pFBA family, so we should cite the difference.

### [core] Bucksot et al. 2024, *Cancers* [@bucksot2024] (A)
- **Claim:** A pan-cancer GEM analysis of more than 10,000 patients links metabolic fluxes to survival and chemosensitivity.
- **Data:** 10,915 TCGA patients in 34 types.
- **Method:** Enzyme-constrained (GECKO-style) patient models; flux–survival association testing.
- **Result:** Flux–survival associations, for example growth-rate flux was *inversely* prognostic in KIRC; antifolate sensitivity predictions.
- **Relevance:** Shows univariable flux–survival associations exist. Supports including KIRC.
- **Gap:** Association, not out-of-sample prediction. No comparator representations.

### [core] Lewis & Kemp 2021, *Nat Commun* [@lewis2021radiation] (A)
- **Claim:** Combining ML with GEMs identifies multi-omics biomarkers of radiation resistance.
- **Data:** 915 TCGA tumours with radiation response.
- **Method:** Personalised GEMs (RNA + other omics), FBA, then classifiers on flux and omics features.
- **Result:** Flux-derived metabolic features (for example redox-related) add interpretable biomarkers.
- **Relevance:** Shows a TCGA-scale GEM + ML pipeline is feasible.
- **Gap:** Outcome is radiation response rather than survival. No FM comparator. No shuffled-network control.

### [core] Zampieri et al. 2019, *PLoS Comput Biol* [@zampieri2019mlgem] (F)
- **Claim:** Review and taxonomy of ML and GEM integration: fluxes as features, ML to constrain GEMs, multi-view learning.
- **Relevance:** Canonical framing of "flux as a modality". The lab's own review, so cite it in the Introduction.
- **Gap:** Predates FMs.

### [core] Culley et al. 2020, *PNAS* [@culley2020] (A)
- **Claim:** A mechanism-aware multi-omic ML pipeline (expression + strain-specific fluxes) improves prediction of yeast growth.
- **Data:** 1,143 *S. cerevisiae* mutants.
- **Method:** Strain-specific GEMs; 27 ML methods; multi-view fusion.
- **Result:** Adding flux to expression improves prediction over expression alone.
- **Relevance:** The positive precedent for complementarity.
- **Gap:** Microbial setting, not survival. No FM. No shuffled control.

### [core] Magazzù et al. 2021, *Bioinformatics* [@magazzu2021] (A)
- **Claim:** Multimodal regularised linear models (group and IPF lasso) integrate flux with omics.
- **Method:** Penalised regression with modality-specific penalties.
- **Relevance:** Template for an early-fusion baseline. IPF-lasso is a candidate fusion model for us.
- **Gap:** Not on cancer survival at scale.

### [core] Occhipinti et al. 2024, *Trends Cell Biol* [@occhipinti2024tcb] (F)
- **Claim:** Model-agnostic XAI is blind to mechanism, so the field should combine GEMs, omics and imaging ("mechanism-aware AI").
- **Relevance:** The hypothesis our study turns into a falsifiable test.
- **Gap:** Opinion piece, with no benchmark.

### [core] Verma et al. 2024, *Cell Rep Methods* [@verma2024crossattention] (F)
- **Claim:** Cross-attention lets deep learning work on limited omics-imaging-clinical data (130 lung cancer patients).
- **Data:** NSCLC Radiogenomics; external TCGA-LUAD and LUSC.
- **Method:** Pathway-masked VAE plus CT–gene cross-attention, with a Cox head.
- **Result:** C 0.76 internally and 0.68 externally.
- **Relevance:** The small-n regime and external-validation drop motivate Fig 3 and Fig 4.
- **Gap:** No flux features. No FM.

### [core] Doan et al. 2025, *Comput Biol Med* [@doan2025breast] (F)
- **Claim:** An interpretable multimodal ML (transcriptomics, clinical, GEM fluxes) stratifies breast cancer risk and validates at single-cell and spatial level.
- **Data:** TCGA-BRCA; single-cell and spatial sets.
- **Relevance:** Closest lab precedent for flux in prognosis.
- **Gap:** Single cohort. No FM. No shuffled or metabolic-gene-only control.

### [core] Eftekhari et al. 2026, *Cell Systems* [@eftekhari2026ovarian] (A)
- **Claim:** Fusing imaging with patient-specific metabolic modelling improves ovarian cancer survival stratification over transcriptomics plus imaging.
- **Method:** Human1, expression-bounded FBA (γ and threshold mapping), deep survival.
- **Relevance:** Shows a flux gain over raw RNA in one cohort.
- **Gap:** One cohort and small n. No FM. The gain could come from feature reduction rather than mechanism, which our controls test.

### Napoli et al. 2026, *Bioinformatics Advances* [@napoli2026latent] (A)
- **Claim:** A latent-factor framework jointly models expression, regulons, metabolite features and predicted fluxes from scRNA-seq.
- **Relevance:** The lab states that validating inferred fluxes against measured metabolism is an open need. Supports Fig 6.

### Robles et al. 2025, bioRxiv [@robles2025breastflux] (A)
- **Claim:** Patient-specific fluxes reflect subtype and heterogeneity in breast cancer.
- **Data:** 1,223 TCGA-BRCA tumour and normal samples.
- **Result:**
  - Tumour vs normal ROC-AUC up to 0.989 under patient-grouped nested CV.
  - Fluxes did **not** predict stage, nodal status or age.
- **Relevance:** Independent evidence that flux captures tissue state more than clinical progression. Sets our expectation.
- **Gap:** Preprint. No survival endpoint.

### Larsson et al. 2020, *Front Genet* [@larsson2020] (A)
- **Claim:** 139 patient-specific GBM models reveal drug targets.
- **Relevance:** GBM precedent. Notes that GBM has few RNA-seq cases.
- **Gap:** Association and drug targets; no prognostic ML.

### Agren et al. 2014, *Mol Syst Biol* [@agren2014hcc] (K)
- **Claim:** Personalised GEMs for HCC patients (from proteomics) identify antimetabolite drug candidates.
- **Relevance:** Origin of personalised cancer GEMs. Cite in the Introduction.

### Yizhak et al. 2014, *eLife* [@yizhak2014elife]; Yizhak et al. 2015, *Mol Syst Biol* [@yizhak2015cancermetab]; Nilsson & Nielsen 2017 [@nilsson2017cancergem] (K)
- **Claim:** Phenotype-based cell-specific models (PRIME) predict metabolic liabilities; two reviews of cancer GEM modelling.
- **Relevance:** Background for the Introduction.

### Folger et al. 2011 [@folger2011]; Gatto et al. 2015 [@gatto2015ccrcc]; Gatto et al. 2020 [@gatto2020pancancer] (K/A)
- **Claim:** A generic cancer GEM predicts selective drug targets; FBA predicts ccRCC essential genes; pan-cancer analysis of the metabolic reaction network.
- **Relevance:** Precedent for essentiality validation (Fig 6b).

### Angione et al. 2017, *Bioinformatics* [@angione2017gemsplice]; Hira et al. 2021, *Sci Rep* [@hira2021ovvae] (A)
- **Claim:** GEMsplice adds isoform expression to breast cancer GEMs; VAE integration of TCGA-OV multi-omics.
- **Relevance:** Lab lineage.

### Oruganty et al. 2020, *Cancer Metab* (MetOncoFit) [@oruganty2020metoncofit] (A)
- **Claim:** ML on GEM-derived topological and biochemical features predicts which metabolic genes are dysregulated in tumours, including links to survival.
- **Relevance:** Earlier GEM + ML in cancer, at the gene level rather than the patient level.

### Robinson et al. 2020, *Sci Signal* (Human1/Human-GEM) [@robinson2020human1] (K)
- **Claim:** A consensus, version-controlled human GEM (Human1).
- **Relevance:** Our reference network. Cite its version and release tag in Methods.

### Luo et al. 2026, *PNAS* (Human2) [@luo2026human2] (A)
- **Claim:** Human metabolic models reconstructed with large language models (Human2), including GTEx-contextualised sex- and age-specific tissue models.
- **Relevance:** The newest reference network. Run a Human-GEM vs Human2 sensitivity analysis if the files are public (**TBD**).
- **Gap:** Not applied to prognosis.

### Flux-inference methods
- **Orth et al. 2010** [@orth2010fba] (K): FBA primer.
- **Colijn et al. 2009** [@colijn2009eflux] (K): E-Flux, which scales reaction upper bounds by expression of the genes in each reaction's gene–protein–reaction (GPR) rule. Our primary mapping.
- **Lewis et al. 2010** [@lewis2010pfba] (K): pFBA, which minimises total flux at optimal growth. This picks a unique, parsimonious solution.
- **Machado & Herrgård 2014** [@machado2014] (A):
  - **Claim:** A systematic evaluation of transcriptome-integration methods.
  - **Result:** For flux prediction, no method consistently beat pFBA *without* transcriptomics.
  - **Relevance:** Strong prior that E-Flux fluxes may be little more than a nonlinear transform of expression. Motivates Fig 6.
- **Opdam et al. 2017** [@opdam2017] (A): A systematic evaluation of model-extraction methods (MEMs) on cancer cell lines. Thresholds and the MEM choice drive results, so sensitivity analysis is needed.
- **Vieira et al. 2022** [@vieira2022troppo] (A): The Troppo pipeline built more than 6,000 CCLE context-specific Human-GEM models; reports limited quantitative flux accuracy.
- **Gustafsson et al. 2023** (ftINIT) [@gustafsson2023ftinit] (K): The FluxAtlas pipeline. A secondary sensitivity arm if compute allows.
- **Huang et al. 2023** (METAFlux) [@huang2023metaflux]; **Wagner et al. 2021** (Compass) [@wagner2021compass]; **Alghamdi et al. 2021** (scFEA) [@alghamdi2021scfea] (K): Alternative flux estimators from bulk or single-cell RNA. Discuss as alternatives.
- **Ebrahim et al. 2013** (COBRApy) [@ebrahim2013cobrapy]; **Heirendt et al. 2019** (COBRA Toolbox 3.0) [@heirendt2019cobra] (K): Software.

---

## 3. Theme B: Flux and metabolic biomarkers in cancer; measured-metabolism resources

### [core] Benedetti et al. 2023, *Nat Metab* [@benedetti2023] (A)
- **Claim:** A multimodal atlas of tumour metabolism maps gene–metabolite covariation.
- **Data:** Paired transcriptomic and metabolomic tumour profiles across multiple cancer types.
- **Result:** Gene–metabolite covariation is structured but sparse, and only partly explained by pathway proximity.
- **Relevance:** A measured-metabolism benchmark for Fig 6. A candidate source of tumour metabolomics beyond CPTAC (**TBD**: data access).
- **Gap:** Not linked to GEM-predicted fluxes or prognosis.

### [core] Li et al. 2019, *Nat Med* (CCLE metabolomics) [@li2019ccle] (K)
- **Claim:** The landscape of cancer cell line metabolism: 225 metabolites in about 900 CCLE lines.
- **Relevance:** Ground truth for Fig 6a. We correlate predicted exchange or production fluxes with metabolite levels in matched lines.

### Ghandi et al. 2019 [@ghandi2019ccle]; Tsherniak et al. 2017 [@tsherniak2017depmap]; Meyers et al. 2017 [@meyers2017ceres]; Dempster et al. 2021 [@dempster2021chronos] (K)
- **Claim:** CCLE multi-omics; DepMap; CERES and Chronos CRISPR essentiality scoring.
- **Relevance:** Fig 6b. Compare in silico gene knockouts (growth ratio) with Chronos scores, summarised as AUC per line.

### Hakimi et al. 2016, *Cancer Cell* [@hakimi2016]; Clark et al. 2019, *Cell* [@clark2019ccrcc]; Li et al. 2023, *Cancer Cell* [@li2023cptac] (K)
- **Claim:** A ccRCC metabolic atlas (tumour/normal metabolomics); ccRCC proteogenomics (CPTAC); CPTAC pan-cancer harmonised resources.
- **Relevance:** External validation RNA (CPTAC) and tumour metabolome for Fig 6c (**TBD**: confirm which CPTAC cohorts have metabolomics linked to RNA).

### Gaude & Frezza 2016 [@gaude2016]; Peng et al. 2018 [@peng2018metab]; Rosario et al. 2018 [@rosario2018]; Hu et al. 2013 [@hu2013metab] (A)
- **Claim:** Pan-cancer metabolic gene-expression programmes are tissue-specific and convergent. Metabolic expression subtypes are prognostic across 33 types. Down-regulated mitochondrial metabolism is linked to metastasis and survival.
- **Relevance:** Justifies the **metabolic-gene-only** control (Fig 5a). If metabolic genes alone carry the prognostic signal, the network adds nothing.

### Hallmarks background
- Pavlova & Thompson 2016 [@pavlova2016]; Hanahan 2022 [@hanahan2022]; Faubert et al. 2020 [@faubert2020] (K). Introduction framing.

### Uhlen et al. 2017, *Science* [@uhlen2017pathology] (K)
- **Claim:** The pathology atlas of the human cancer transcriptome; prognostic genes per cancer, including metabolic ones.
- **Relevance:** Background for Introduction and Discussion.

---

## 4. Theme C: Transcriptomic foundation models and their benchmarks

### [core] Kang et al. 2026, *Cell Systems* (BulkFormer) [@kang2026bulkformer] (A)
- **Claim:** A large-scale bulk-transcriptome FM.
- **Data:** About 150M parameters; pretrained on more than 500,000 human bulk profiles; about 20,000 protein-coding genes.
- **Method:** Graph neural network (gene–gene prior) plus Performer.
- **Result:** Reported to outperform single-cell FMs on six downstream tasks, including prognosis. MIT-licensed checkpoints (37M–147M) on Hugging Face.
- **Relevance:** Our primary FM (iv).
- **Gap:** Self-benchmarked. Overlap of the pretraining corpus with TCGA must be checked (**TBD**).
- **Note:** Its GNN prior uses gene-network knowledge, which blurs a clean "knowledge vs data" split. Discuss.

### [core] Gélard et al. 2025, PMLR 259 (BulkRNABert) [@gelard2025bulkrnabert] (A)
- **Claim:** BERT-style pretraining on bulk RNA-seq for cancer type and survival.
- **Data:** TCGA (and a GTEx/ENCODE-pretrained variant).
- **Result:** Survival heads near or above baselines. The GTEx/ENCODE variant was "very close to the baselines".
- **Relevance:** Second FM. Pretrained on TCGA itself, so TCGA-internal scores may be optimistic. External cohorts (Fig 4) are essential.
- **Gap:** Leakage risk. Small baseline set.

### [core] Song et al. 2026, PMLR 297 [@song2026multimodal] (F-abstract + snippet)
- **Claim:** Classical survival models on zero-shot FM embeddings (pathology, expression, report text) in TCGA. Multimodal fusion helps.
- **Result:** Single-modality FM embeddings did not do substantially better than 5 clinical features. Per the topic-scouting notes, BulkRNABert C was about 0.75 and UCE on bulk about 0.64 (verify against Table 1 before quoting).
- **Relevance:** The clinical-only baseline is strong, so our clinical arm and clinical + X fusion are mandatory.
- **Gap:** No mechanistic arm, no small-n analysis, no external RNA cohort.

### [core] Liu et al. 2026, *Bioinformatics Advances* [@liu2026scfsurv] (A)
- **Claim:** Single-cell FM (scFoundation) embeddings help survival prediction from bulk.
- **Data:** TCGA, 25 cancers.
- **Result:** Embeddings alone C 0.624; embeddings + expression + clinical C 0.724.
- **Relevance:** Shows FM embeddings mostly help *in combination*. Supports the combination arm.
- **Gap:** No metabolic or knowledge-based comparator.

### Zhou et al. 2025, arXiv [@zhou2025mmfmprognosis] (A)
- **Claim:** A multimodal FM improves generalisability and data efficiency for pan-cancer prognosis.
- **Relevance:** The "data efficiency" claim is what our learning curves test for transcriptomic FMs vs mechanistic features.

### Bohl et al. 2026, arXiv (GeneICL) [@bohl2026geneicl] (A)
- **Claim:** A tabular in-context FM for bulk transcriptomics matches much larger general tabular FMs on SurvBoard's 28 survival tasks.
- **Relevance:** A possible third FM arm. At minimum, discuss it alongside TabPFN [@hollmann2025tabpfn] as the small-data competitor.

### [core] Kedzierska et al. 2025, *Genome Biol* [@kedzierska2025] (A)
- **Claim:** Zero-shot evaluation reveals limits of single-cell FMs.
- **Method:** Geneformer and scGPT embeddings vs HVG selection, scVI and Harmony for cell-type clustering and batch integration.
- **Result:** FMs often underperform simple baselines, including highly variable genes.
- **Relevance:** Precedent for zero-shot FM embeddings losing to simple features. Our FM arm is zero-shot (frozen) by design.

### [core] Ahlmann-Eltze, Huber & Anders 2025, *Nat Methods* [@ahlmanneltze2025] (A)
- **Claim:** Deep-learning perturbation-effect predictors (including FMs) do not yet beat simple linear baselines.
- **Result:** An additive or linear baseline matched or beat FMs on single and double perturbations.
- **Relevance:** Shows the community accepts "FMs vs simple baselines" negative results in high-tier venues. Supports our equal-budget baseline design.

### [core] Boiarsky et al. 2024, *Nat Mach Intell* [@boiarsky2024] (A)
- **Claim:** A deeper evaluation of scBERT: logistic regression matches it for cell-type annotation, and pretraining contributes little.
- **Relevance:** "Pretraining ablation" logic. We can include a randomly initialised FM embedding as a negative control (**optional**).

### Csendes et al. 2025, *BMC Genomics* [@csendes2025]; Wenteler et al. 2024, bioRxiv (PertEval-scFM) [@wenteler2024perteval] (A)
- **Claim:** On post-perturbation RNA-seq, simple baselines (for example the training mean, or random forests on GO features) match or beat scGPT and scFoundation. Zero-shot scFM embeddings give no consistent gain over baselines.
- **Relevance:** Converging evidence on FM limits.

### [core] Gross et al. 2024, *Sci Rep* [@gross2024robust] (A)
- **Claim:** A robust evaluation of deep representation methods for survival and gene-essentiality prediction on bulk RNA-seq.
- **Result:** Baseline representations were best for survival: identity per cohort, PCA pan-cancer.
- **Relevance:** **The closest bulk-survival negative result.** Raw RNA (arm ii) with PCA is a must-have baseline.

### Smith et al. 2020, *BMC Bioinformatics* [@smith2020] (A)
- **Claim:** Standard ML beats deep representation learning (unsupervised pretraining on large expression compendia) for transcriptomic phenotype prediction.
- **Relevance:** Earlier, pre-FM evidence for the same pattern.

### Theus et al. 2024, bioRxiv (CancerFoundation) [@theus2024cancerfoundation] (A)
- **Claim:** A cancer scRNA FM for drug resistance. On bulk survival it did not beat linear baselines on most datasets.
- **Relevance:** Supporting evidence.

### Foundational single-cell and gene FMs (K)
- Theodoris et al. 2023 (Geneformer) [@theodoris2023]
- Cui et al. 2024 (scGPT) [@cui2024scgpt]
- Hao et al. 2024 (scFoundation) [@hao2024scfoundation]
- Yang et al. 2022 (scBERT) [@yang2022scbert]
- Rosen et al. 2023 (UCE) [@rosen2023uce]
- Yang et al. 2024 (GeneCompass, knowledge-informed) [@yang2024genecompass]
- Chen & Zou 2023 (GenePT) [@chen2023genept]
- Review: Szałata et al. 2024 [@szalata2024]
- Term: Bommasani et al. 2021 [@bommasani2021foundation]

Use these for Introduction framing. GeneCompass and BulkFormer show that FMs increasingly embed prior knowledge, which supports framing the question as a *spectrum* of inductive bias.

---

## 5. Theme D: Survival ML benchmarks on TCGA

### [core] Herrmann et al. 2021, *Brief Bioinform* [@herrmann2021benchmark] (A; Crossref lists the online date as 2020)
- **Claim:** A large-scale benchmark of survival prediction methods on multi-omics data.
- **Data:** 18 TCGA cancer types; 11 methods including CoxBoost, penalised Cox, RSF and blockForest.
- **Result:** Few methods beat a Cox model with clinical variables alone. Multi-omics adds little over clinical + expression. Methods that favour clinical variables (for example blockForest, priority-Lasso) tend to perform better.
- **Relevance:** The design template: many cohorts, repeated CV, clinical baseline, IBS and C-index.

### [core] Yuan et al. 2014, *Nat Biotechnol* [@yuan2014] (K)
- **Claim:** Genomic and proteomic data add modest prognostic value over clinical variables across four TCGA tumour types. mRNA is the most informative molecular layer.
- **Relevance:** A classic reference for "clinical first".

### Wissel et al. 2023, *Cell Rep Methods* [@wissel2023]; Wissel et al. 2025, *Brief Bioinform* (SurvBoard) [@wissel2025survboard] (A)
- **Claim:** Multi-omics survival models lack noise resistance. SurvBoard is a standardised survival benchmark.
- **Relevance:** Use SurvBoard splits or conventions where compatible. Noise resistance argues for the shuffled-network control.

### Liu et al. 2018, *Cell* (TCGA-CDR) [@liu2018cdr] (K)
- **Claim:** The curated pan-cancer clinical data resource. Recommends OS, DSS, DFI or PFI per cancer type and flags cancers with short follow-up.
- **Relevance:** Our endpoint source. Follow its per-type endpoint recommendations.

### Hoadley et al. 2018 [@hoadley2018]; Weinstein et al. 2013 [@weinstein2013tcga]; Grossman et al. 2016 (GDC) [@grossman2016gdc] (K)
- TCGA background and data access.

### Deep and ML survival models
- **Katzman et al. 2018** (DeepSurv) [@katzman2018]; **Ching et al. 2018** (Cox-nnet) [@ching2018coxnnet]; **Yousefi et al. 2017** [@yousefi2017]; **Cheerla & Gevaert 2019** [@cheerla2019]; **Vale-Silva & Rohr 2021** (MultiSurv) [@valesilva2021]; **Chen et al. 2022** (PORPOISE) [@chen2022porpoise]; **Steyaert et al. 2023** (fusion review) [@steyaert2023] (K/A): deep and multimodal survival models. Justify our model families.
- **Ishwaran et al. 2008** (RSF) [@ishwaran2008rsf]; **Simon et al. 2011** (Coxnet) [@simon2011coxnet]; **Cox 1972** [@cox1972] (K): core models.
- **Harrell et al. 1996** [@harrell1996]; **Uno et al. 2011** [@uno2011]; **Graf et al. 1999** [@graf1999] (K): metrics (C-index, Uno's C, Brier/IBS).

### External cohorts
- **Curtis et al. 2012** (METABRIC) [@curtis2012metabric]; **Pereira et al. 2016** [@pereira2016]; **Cerami et al. 2012** (cBioPortal) [@cerami2012cbioportal] (K).
- METABRIC is Illumina microarray, so the platform shift from TCGA RNA-seq is a real stress test. It needs per-gene rank or quantile harmonisation, and the FMs need input mapping (**TBD**).

---

## 6. Theme E: Prior knowledge vs data-driven learning

### [core] Venet et al. 2011, *PLoS Comput Biol* [@venet2011] (K)
- **Claim:** Most random gene-expression signatures are significantly associated with breast cancer outcome, largely through proliferation correlates.
- **Relevance:** **The key rationale for our shuffled-network control.** Any structured reduction of RNA may be prognostic, so mechanism must beat *random structure of equal size*.

### [core] Esser-Skala & Fortelny 2023, *npj Syst Biol Appl* [@esserskala2023] (A)
- **Claim:** Interpretations of biology-inspired deep networks (for example P-NET) are unstable across training runs, and need repeated training and controls.
- **Relevance:** Interpretability claims in Fig 5 must be robust across seeds and benchmarked against shuffled priors.

### Knowledge-primed networks
- Elmarakeby et al. 2021 (P-NET) [@elmarakeby2021]; Ma et al. 2018 (DCell) [@ma2018dcell]; Hao et al. 2018 (PASNet) [@hao2018pasnet]; Lotfollahi et al. 2023 (expiMap) [@lotfollahi2023] (K).
- **Claim:** Prior-knowledge architectures can match black boxes while staying interpretable.
- **Relevance:** Context for "knowledge as inductive bias".

### Pathway-activity methods (arm v)
- Hänzelmann et al. 2013 (GSVA) [@hanzelmann2013gsva]; Schubert et al. 2018 (PROGENy) [@schubert2018progeny]; Badia-i-Mompel et al. 2022 (decoupleR) [@badia2022decoupler]; Liberzon et al. 2015 (Hallmarks) [@liberzon2015]; Subramanian et al. 2005 (GSEA) [@subramanian2005]; Kanehisa & Goto 2000 (KEGG) [@kanehisa2000kegg] (K).
- **Relevance:** The knowledge-based but non-mechanistic control. Separates "any curated prior" from "stoichiometric mechanism".

### Mechanism vs ML debate
- **Baker et al. 2018** [@baker2018]: "Mechanistic models versus machine learning, a fight worth fighting".
- **Alber et al. 2019** [@alber2019]: integrating ML with multiscale modelling.
- **Karniadakis et al. 2021** [@karniadakis2021]: physics-informed ML. The case that priors help most when data are scarce, which is the hypothesis behind Fig 3.
- **Hollmann et al. 2025** (TabPFN) [@hollmann2025tabpfn]: a strong small-data tabular learner, and a competitor on the small-n end.

---

## 7. §F. Methods, statistics and reporting references (supporting)

| Key | Use |
|---|---|
| `walsh2021dome` | DOME checklist ([docs/standards/dome-checklist.md](../standards/dome-checklist.md)) |
| `kapoor2023` | Leakage taxonomy; model info sheet |
| `heil2021` | Gold reproducibility tier |
| `weber2019` | Benchmarking guidelines; avoiding the self-assessment trap |
| `collins2024tripodai` | TRIPOD+AI reporting (clinical prediction model) |
| `riley2020` | Sample-size reasoning for prediction models (learning-curve interpretation) |
| `mukherjee2003` | Learning-curve fitting (inverse power law) |
| `nadeau2003` | Corrected resampled t-test for CV comparisons |
| `benjamini1995` | FDR control |
| `kornblith2019cka` | CKA representational similarity (flux vs FM embeddings) |
| `lundberg2017shap` | SHAP attributions |
| `zhang2020combatseq` | Batch correction for external cohorts (sensitivity only) |
| `davidsonpilon2019lifelines` | Python survival software |
| `gtex2020atlas` | GTEx normal reference (optional normalisation for flux bounds) |

---

## 8. Design implications (for the Methods department)
1. **Clinical-only Cox is the bar** [@herrmann2021benchmark; @yuan2014; @song2026multimodal]. Every arm is reported both alone and as clinical + X.
2. **Raw RNA with PCA or penalised Cox is the second bar** [@gross2024robust; @smith2020].
3. **Controls that isolate mechanism:**
   - Metabolic genes only (the same genes that feed the GEM), using raw expression.
   - Shuffled network: GPR gene labels permuted, or a degree-preserving reaction–gene rewiring, run through the same E-Flux/pFBA pipeline.
   - Pathway activity (GSVA or decoupleR on KEGG metabolic + Hallmark sets).

   Without these, a flux gain cannot be attributed to mechanism [@venet2011; @machado2014].
4. **TCGA-pretrained FMs** (BulkRNABert) leak in TCGA-internal CV, so the headline must rest on external cohorts [@kapoor2023].
5. **Small-n learning curves** at n ∈ {50, 100, 200, 400, full}, with repeated subsampling. This is where the knowledge-vs-pretraining hypothesis differs [@karniadakis2021; @hollmann2025tabpfn; @verma2024crossattention].
6. **Flux validation:**
   - CCLE metabolomics correlation [@li2019ccle].
   - DepMap Chronos essentiality AUC [@dempster2021chronos].
   - Tumour metabolomics [@benedetti2023; @hakimi2016].

   Each is benchmarked against pFBA without expression and against the shuffled network [@machado2014].
7. **Statistics:**
   - Repeated nested CV; corrected resampled t-test [@nadeau2003] or a hierarchical model across cohorts.
   - BH-FDR [@benjamini1995].
   - Report Uno's C, integrated Brier score and time-dependent AUC [@uno2011; @graf1999].

---

## 9. Items to verify before submission
- Song et al. Table 1 exact C-indices (BulkRNABert, UCE, clinical).
- FluxAtlas Figure 7B values for the transcriptomic and clinical comparators (the text does not state them).
- BulkFormer pretraining corpus: does it include TCGA or CPTAC samples? This determines the leakage statement.
- Human2 model availability and licence.
- CPTAC cohorts with tumour metabolomics linked to RNA-seq, and the access route (PDC or supplementary tables).
- Benedetti 2023 data availability for per-sample metabolite and RNA pairs.
