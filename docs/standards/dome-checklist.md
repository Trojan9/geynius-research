# DOME checklist and Nature Reporting Summary: study `fm-vs-flux`

**Updated:** 1 December 2026, against manuscript draft v0.2 (`paper/manuscript.md`) and protocol v1.0 with amendments A1–A10.
**Standards:** DOME (Walsh et al. 2021); Nature Portfolio Reporting Summary (re-check the live form at submission);
TRIPOD+AI (Collins et al. 2024); Kapoor & Narayanan leakage sheet (2023); Heil et al. reproducibility tiers (2021).

**Status:** ☑ done · ◐ partly done or needs a final check · ☐ not done (the reason is stated; a reviewer may ask).
**Where:** M = Methods subsection, R = Results, ST = Supplementary Table, DA/CA = Data/Code availability.

---

## Part A. DOME

### A1. Data

| Item | What was done | Where | Status |
|---|---|---|---|
| Provenance | TCGA (GDC STAR TPM, release 40; TCGA-CDR endpoints), 19 cohorts, 7,844 patients, 2,666 events. External: 6 CPTAC cohorts (GDC STAR TPM) and METABRIC (cBioPortal, microarray). Validation: CCLE expression and metabolomics, DepMap CRISPR (Chronos). All previously published | M "Cohorts and endpoints"; ST1; DA | ☑ |
| Dataset splits | 5-fold CV stratified by event, repeated 5 times (seeds 0–4), 3-fold inner CV for tuning; identical folds for every model; fold files saved (`results/splits/`). Learning curves subsample the outer training folds of repeat 1 and test on the same held-out folds. External cohorts never used in training | M "Survival model and cross-validation", "Learning curves" | ☑ |
| Independence of train and test | One primary-tumour sample per patient (first aliquot alphabetically). External cohorts come from different consortia. Neither FM saw TCGA or CPTAC in pretraining (BulkFormer-Atlas: ARCHS4, which excludes controlled-access TCGA/CPTAC; BulkRNABert: GTEx+ENCODE checkpoint) | M "Feature sets"; `docs/methods/foundation-models.md` §3 | ☑ |
| Availability | Raw data public. Derived features, clinical tables, fold assignments and all results deposited on Zenodo (CC BY 4.0, DOI 10.5281/zenodo.24732980) with a SHA-256 manifest | DA | ☑ |

### A2. Optimisation

| Item | What was done | Where | Status |
|---|---|---|---|
| Algorithm | Elastic-net Cox (scikit-survival `CoxnetSurvivalAnalysis`); early fusion by concatenation. RSF and DeepSurv were pre-specified as secondary learners but not run (A9). The contribution is the comparison and the controls, not a new learner | M "Survival model and cross-validation" | ☑ |
| Meta-predictions | Inputs include outputs of other models: frozen FM embeddings and pFBA flux solutions, both computed one sample at a time without outcome information | M "Feature sets", "Patient-specific fluxes" | ☑ |
| Data encoding | log2(TPM+1); GPR AND = min, OR = sum; E-Flux bounds on log2(1+TPM) scale with floor 0.01 (A6); embeddings: CLS token (BulkFormer) or layer-4 token mean (BulkRNABert); PROGENy ulm + Hallmark ssGSEA; clinical: age, sex, ordinal stage, missing-stage indicator; median imputation in fold | M "Feature sets" | ☑ |
| Parameters (p) and selection | Clinical 4 inputs; R, M, F, F0: 50 principal components each (fitted in fold); P: 64 scores; E: 1,024 (secondary FM 256). Same tuning grid for every model: l1 ratio {0.1, 0.5, 0.9, 1.0} × 50 penalties, 3-fold inner CV | M; `configs/models.yaml` | ☑ |
| Feature selection on training data only | Variance filtering, scaling, imputation, PCA and tuning are fitted inside each training fold (scikit-learn pipelines). Sample-wise features (fluxes, pathway scores, embeddings) need no fitting | M "Feature sets" | ☑ |
| Over/under-fitting | Learning curves (Fig. 3); external calibration slopes (Fig. 4b) show overfitting of E+F. Train-vs-test C gap not tabulated | R; Fig. 3, 4 | ◐ |
| Regularisation | Elastic net with inner-CV tuning; A8 post-hoc variant leaves clinical covariates unpenalised | M | ☑ |
| Configuration availability | `configs/models.yaml`, `configs/external.yaml`, seeds, solver settings in code; versions recorded in every run log | CA; M "Software and reproducibility" | ☑ |

### A3. Model

| Item | What was done | Where | Status |
|---|---|---|---|
| Interpretability | Exact SHAP for the linear predictor; subsystem enrichment among top 5% reactions, per cohort (A7); sensitivity analysis collapsing fully coupled reactions | M "Interpretability"; R; ST5 | ☑ |
| Output | Continuous risk score (Cox linear predictor) | M | ☑ |
| Execution time | Flux engine timings in `results/benchmarks/flux_timing.md`; run logs record wall time per notebook | `docs/methods/flux-engine.md` | ◐ (not yet summarised in SI) |
| Availability | geynius_flux and pipeline, MIT licence; https://github.com/Trojan9/geynius-research; Zenodo concept DOI 10.5281/zenodo.24722569 | CA | ☑ |

### A4. Evaluation

| Item | What was done | Where | Status |
|---|---|---|---|
| Method | Repeated nested CV; frozen-model external validation (descriptive); learning curves; validation of fluxes against CCLE metabolomics and DepMap essentiality. Tumour-metabolome validation (CPTAC-GBM) planned but not done | M; Figs 2–6 | ◐ |
| Performance measures | Harrell's C (primary, pre-registered); Uno's C and integrated Brier score per fold (ST2 CSV); calibration slope externally. Time-dependent AUC computed per fold, not reported in the text | M "Metrics and statistics"; ST2, ST4 | ☑ |
| Baselines | Clinical-only Cox; raw expression; pathway activity; metabolic-gene and shuffled-network controls; two FMs; identical tuning for every model | R; ST2, ST3 | ☑ |
| Confidence and significance | Nadeau–Bengio corrected resampled t-test per cohort; DerSimonian–Laird random-effects pooling with 95% CI and prediction interval; Holm (primary) and BH (secondary); Wilcoxon over cohorts as a check; equivalence margin ±0.01 | M; ST3 | ☑ |
| Evaluation availability | Per-fold results (parquet), all tables and figure source data in the data deposit (10.5281/zenodo.24732980) | DA | ☑ |

### A5. Leakage sheet (Kapoor & Narayanan)

| Type | Risk | Mitigation | Status |
|---|---|---|---|
| L1.1 No train/test split | Low | Nested CV plus external cohorts | ☑ |
| L1.2 Preprocessing on train+test | High in general | All cross-sample steps fitted per training fold; E-Flux bounds and pathway scores are per sample. Disclosed exception: the BulkFormer input panel (4,096 most variable genes) was chosen once on TCGA without labels, as in the authors' protocol | ◐ (disclosed in `docs/methods/foundation-models.md`; add one sentence to M) |
| L1.3 Feature selection on train+test | High in general | In fold only | ☑ |
| L1.4 Duplicates | Medium | One sample per patient | ☑ |
| L2 Illegitimate features | Medium | Clinical covariates limited to diagnosis-time age, sex and stage | ☑ |
| L3.1 Temporal leakage | Low | No temporal claim | ☑ |
| L3.2 Non-independence | Medium | Patient-level folds | ☑ |
| L3.3 Pretraining overlap | Was high for TCGA-pretrained FMs | Both FMs used were pretrained without TCGA; external cohorts | ☑ |

---

## Part B. Nature Portfolio Reporting Summary (draft answers)

### B1. Statistics
| Item | Answer |
|---|---|
| Exact n | Patients and events per cohort (ST1); per external cohort (ST4); 106 metabolites × 895 cell lines; 60 cell lines for DepMap |
| Distinct samples or repeated measures | Distinct patients; repeated CV yields resamples, not replicates (variance corrected by Nadeau–Bengio) |
| Tests and sidedness | Named in Methods and legends; two-sided except the pre-registered one-sided learning-curve test |
| Covariates | Age, sex, stage (+ missing-stage indicator) in every model |
| Assumptions and corrections | Corrected resampled t-test for overlapping training sets; Holm/BH. Proportional-hazards checks were not performed (the C-index does not require them; stated as a limitation if asked) |
| Central tendency and variation | Means/medians with 95% CIs; defined in every legend |
| Test statistics and exact P | ST3 (pooled ΔC, z-based P, adjusted P) |
| Bayesian analysis | Not used |
| Hierarchical designs | Per-cohort estimates pooled by random-effects meta-analysis; learning curves by mixed model with cohort random intercept |
| Effect sizes | ΔC with 95% CI; Spearman ρ; AUROC |

### B2. Software and code
| Item | Answer |
|---|---|
| Data collection | Download scripts in `scripts/data/` (GDC API, cBioPortal, DepMap) |
| Data analysis | Python 3.13; numpy 2.4.6, pandas 2.2.3, scipy 1.16.3, scikit-learn 1.9.1, scikit-survival 0.28.0, lifelines 0.30.3, COBRApy 0.32.1, HiGHS 1.16.0, PyTorch 2.14.1, bulkformer 2.0.1, transformers 5.22.1 (recorded in run logs, 30 Nov–1 Dec 2026); geynius_flux v0.2.0 |
| Custom code | GitHub (public) and Zenodo DOI 10.5281/zenodo.24722569 |

### B3. Data
| Item | Answer |
|---|---|
| Accessions | GDC projects TCGA-* and CPTAC-3/CPTAC-2; cBioPortal `brca_metabric`; DepMap Public 24Q4 (figshare 27993248); Human-GEM v2.1.1; FM checkpoints with commit hashes (`docs/methods/foundation-models.md`) |
| Source data | One CSV per figure (`*_source_data.csv`) |
| Restrictions | None for the processed open-access data used |
| Data generated | Derived features, clinical tables, folds and all results: Zenodo 10.5281/zenodo.24732980 |

### B4. Human participants (secondary use of public data)
| Item | Answer |
|---|---|
| Sex and gender | Sex as recorded by the consortia, used as a covariate. No sex-stratified analysis |
| Race and ethnicity | Not used and not analysed; noted as a limitation on generalisability |
| Population characteristics | Per-cohort n, events, endpoint, follow-up, age, sex and stage (ST1) |
| Recruitment | Not applicable: secondary analysis of consortium data |
| Ethics oversight | De-identified open-access data; no new ethics approval needed. The author is an independent researcher without an institutional review board |

### B5. Life sciences study design
| Item | Answer |
|---|---|
| Sample size | No power calculation; all TCGA cohorts with ≥ 60 events (pre-specified). Learning curves describe sample-size dependence |
| Exclusions | Pre-specified: non-primary samples, duplicate aliquots, time ≤ 0, missing endpoint, zero-biomass flux solutions. Counts in ST1 (79 of 7,923 eligible patients excluded for infeasible flux models) |
| Replication | 5 × 5 repeated CV; 19 cohorts; 7 external cohorts; two FMs; sensitivity analyses A1, A6, A8 |
| Randomisation | Not applicable; folds assigned at random with fixed seeds |
| Blinding | Not applicable; the analysis plan was frozen before outcome modelling (tag `protocol-v1.0`) |

---

## Part C. Pre-submission gate
- [x] Analysis plan frozen and tagged before any outcome model (`protocol-v1.0`); amendments dated, post-hoc ones labelled.
- [x] FM pretraining-corpus overlap documented for each checkpoint.
- [x] No hand-typed results in the manuscript (`scripts/render_manuscript.py`).
- [x] References trimmed to about 70 (73 cited).
- [x] Exclusion counts and age/sex/stage summaries in ST1.
- [x] TRIPOD+AI checklist (`docs/standards/tripod-ai.md`).
- [x] Author details: independent researcher, ORCID, no funding.
- [x] Data DOI deposited (10.5281/zenodo.24732980).
- [ ] v1.0.0 release.
