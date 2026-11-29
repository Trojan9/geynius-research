# DOME checklist and Nature Reporting Summary: study `fm-vs-flux`

**Owner:** Writing & Literature department (draft for Publication Standards and Methods to complete)
**Date:** 29 November 2026
**Manuscript:** `paper/manuscript.md`
**Standards:**
- DOME [@walsh2021dome]
- Nature Portfolio Reporting Summary (flat copy, April 2023: https://www.nature.com/documents/nr-reporting-summary-flat.pdf)
- TRIPOD+AI [@collins2024tripodai]
- Kapoor & Narayanan leakage sheet [@kapoor2023]
- Heil et al. reproducibility tiers [@heil2021]

See `docs/standards/publication-standards.md` §0 and §3.

**Status legend:**
- ☐ = to do
- ◐ = designed but not yet executed
- ☑ = done

**Section map:**

| Code | Section |
|---|---|
| M-x | Methods subsection |
| R-x | Results subsection |
| SI | Supplementary Information |
| DA | Data availability |
| CA | Code availability |

---

## Part A. DOME (Data, Optimisation, Model, Evaluation)

### A1. Data

| DOME item | Our answer (planned) | Where it is reported | Status |
|---|---|---|---|
| **Provenance:** source, n, data points, previous use | TCGA (GDC STAR counts, TCGA-CDR endpoints), {{TBD}} cohorts and {{TBD}} patients; CPTAC; METABRIC (cBioPortal); CCLE/DepMap. All previously published (cite). | M "Cohorts and data acquisition"; SI Table 1 (cohort, n, events, endpoint, median follow-up); DA | ◐ |
| **Dataset splits:** how, sizes, distribution in each split | Repeated stratified nested CV (stratified by event status and follow-up quantile), identical folds for all arms. Learning-curve subsamples with a fixed held-out test set. External cohorts never touched in training. Fold assignment files released. | M "Evaluation and statistics", "Learning curves"; SI Table (fold sizes and event counts); Zenodo | ◐ |
| **Independence** of train and test | One primary-tumour sample per patient; duplicate-patient check across TCGA/CPTAC barcodes. External cohorts independent of TCGA. **FM pretraining overlap** (BulkRNABert on TCGA) disclosed and analysed (Fig 4d). | M "Preprocessing and leakage control", "Feature set (iv)"; R "Transfer"; SI leakage sheet | ◐ |
| **Availability** of data and splits | Raw data public (GDC, cBioPortal, DepMap). Derived features (fluxes, embeddings, pathway scores) plus folds on Zenodo. | DA | ☐ |

### A2. Optimisation

| DOME item | Our answer (planned) | Where | Status |
|---|---|---|---|
| **Algorithm:** class, novelty | Standard survival learners (elastic-net Cox, RSF, gradient-boosted survival, DeepSurv-style MLP; optional in-context tabular learner). Early and late fusion. The novelty is the comparison and the controls, not a new learner. | M "Survival models and fusion" | ◐ |
| **Meta-predictions:** are other models' outputs used as inputs? | Yes: frozen FM embeddings (BulkFormer, BulkRNABert) and pFBA flux solutions are inputs. Late fusion stacks risk scores fitted in inner folds only. | M "Feature set (iii)", "(iv)", "Survival models and fusion" | ◐ |
| **Data encoding** | log-TPM; within-fold gene filtering and PCA; GPR evaluation (AND = min, OR = sum); E-Flux bound scaling; signed-log fluxes; mean-pooled embeddings; GSVA/decoupleR scores; clinical one-hot plus missing indicators. | M "Preprocessing", "Feature sets (i)–(v)" | ◐ |
| **Parameters:** p, selection method | Hyperparameters tuned by inner CV with an **equal budget** across arms ({{TBD}} Optuna trials). Feature counts per arm reported (p vs n table). | M "Survival models"; SI Table (p per arm per cohort) | ☐ |
| **Features:** number, selection, done on training only? | All selection within training folds only. Metabolic-gene and shuffled-network controls are matched for dimension. | M "Preprocessing and leakage control", "Controls" | ◐ |
| **Fitting:** over- and under-fitting checks | Inner-CV curves; train vs validation C gap reported; learning curves (Fig 3). | R "Small-sample regime"; SI | ☐ |
| **Regularisation** | Elastic-net penalties; RSF min-node-size; MLP dropout and weight decay; early stopping on inner folds. | M "Survival models" | ☐ |
| **Config availability:** hyperparameters, schedule, files | Config YAMLs, seeds, solver tolerances and trained model files released. | CA; Zenodo | ☐ |

### A3. Model

| DOME item | Our answer (planned) | Where | Status |
|---|---|---|---|
| **Interpretability** | SHAP over refits with stability metrics; subsystem enrichment against the shuffled null; flux vs embedding attribution agreement. The mechanism-level interpretation is itself tested (Fig 5). | M "Interpretability"; R "Is the flux signal mechanistic?"; Fig 5 | ◐ |
| **Output** | Survival risk score (regression-type, time-to-event). | M "Survival models" | ◐ |
| **Execution time** | Flux inference CPU-hours per 1,000 patients; FM inference time per sample (CPU/MPS); training time per arm. | M "Feature set (iii)", "(iv)"; SI Table | ☐ |
| **Availability** | geynius_flux (licence {{TBD}}), pipeline, container, Code Ocean capsule. | CA | ☐ |

### A4. Evaluation

| DOME item | Our answer (planned) | Where | Status |
|---|---|---|---|
| **Method:** CV, independent set, experiments | Repeated nested CV (internal); frozen-model external validation (CPTAC, METABRIC); orthogonal validation of fluxes (CCLE metabolomics, DepMap, tumour metabolome). | M "Evaluation", "External validation", "Flux validation"; Figs 2, 4, 6 | ◐ |
| **Performance measures** | Uno's C (primary); integrated Brier score; time-dependent AUC; calibration slope and intercept (external). | M "Evaluation and statistics" | ◐ |
| **Comparison to simpler baselines and published methods** | Clinical-only Cox (primary bar); raw expression (identity and PCA); pathway activity; published FMs; FluxAtlas-like flux pipeline as a sensitivity arm. Equal tuning budgets (avoids the self-assessment trap [@weber2019]). | R "Pan-cohort performance"; Fig 2 | ◐ |
| **Confidence and significance** | 95% bootstrap CIs; corrected resampled t-test [@nadeau2003]; Friedman/Nemenyi; BH-FDR [@benjamini1995]; exact P values; two-sided unless pre-specified. | M "Evaluation and statistics"; all legends | ◐ |
| **Evaluation availability** | Per-fold predictions and metrics tables (CSV) released as source data. | DA; Source Data | ☐ |

### A5. Leakage model info sheet (Kapoor & Narayanan [@kapoor2023]): one line per leakage type

| Leakage type | Risk in this study | Mitigation | Where |
|---|---|---|---|
| L1.1 No train/test split | Low | Nested CV plus external cohorts | M |
| L1.2 Preprocessing on train+test | **High** (gene filtering, scaling, PCA, normalisation for E-Flux bounds) | Pipelines fit per training fold. Cohort-level flux normalisation recomputed per fold, or using a fixed external reference (GTEx). | M "Preprocessing", "Feature set (iii)" |
| L1.3 Feature selection on train+test | High | Within-fold only | M |
| L1.4 Duplicates | Medium (multiple aliquots per patient) | One sample per patient; barcode check | M |
| L2 Illegitimate features | Medium (treatment variables, post-diagnosis info) | Clinical covariates restricted to diagnosis-time variables | M "Feature set (i)" |
| L3.1 Temporal leakage | Low | Not applicable (no temporal prediction claim); stated | M |
| L3.2 Non-independence | Medium | Patient-level grouping | M |
| L3.3 Sampling bias in test distribution | **High for FMs** (TCGA in pretraining corpus) | External cohorts as the headline; leakage contrast (Fig 4d) | R "Transfer" |

---

## Part B. Nature Portfolio Reporting Summary: items we must satisfy

The Reporting Summary has three parts: **Statistics**, **Software and code**, and **Data**, followed by field-specific reporting. We are **Life sciences** (computational). Item wording is paraphrased from the April 2023 flat copy. Re-check the live form at submission (**VERIFY**).

### B1. Statistics (confirm each, or explain why not applicable)

| Item | Our plan | Where |
|---|---|---|
| Exact sample size (n) for each experimental group or condition, as a discrete number and unit | n patients and events per cohort and per fold; n cell lines and metabolites for validation | SI Table 1; every legend |
| Whether measurements were taken from distinct samples or the same sample measured repeatedly | Distinct patients. Repeated CV gives resamples, not replicates; stated. | M "Evaluation" |
| Statistical tests used, and whether one- or two-sided | Named in every legend; two-sided by default | Legends; M "Evaluation" |
| Description of all covariates tested | Clinical covariate list per cohort | SI Table; M "Feature set (i)" |
| Assumptions and corrections (normality tests, multiple-comparison adjustment) | Corrected resampled t-test (non-independence of CV folds); BH-FDR; Cox PH assumption checks (Schoenfeld) for the clinical baseline | M "Evaluation" |
| Full description of statistical parameters: central tendency, variation (s.d., s.e.m., CI) | Means or medians plus 95% bootstrap CI; error bars defined per legend | Legends |
| Null-hypothesis testing: test statistic, df, exact P value | Reported in SI tables | SI |
| Bayesian analysis details (priors, MCMC) | Only if hierarchical Bayesian pooling across cohorts is used ({{TBD}}) | M |
| Hierarchical and complex designs: level of tests, full reporting | Cohort-level vs pooled analyses distinguished; meta-analytic pooling described | M "Evaluation" |
| Effect sizes (Cohen's d, Pearson's r) with calculation method | ΔC-index with CI; CKA; Spearman ρ | Results; Legends |

### B2. Software and code

| Item | Our plan | Where |
|---|---|---|
| Data collection software | GDC client/API version, cBioPortal API, DepMap release; download scripts | M "Cohorts"; CA |
| Data analysis software | Python {{TBD}}, COBRApy {{TBD}}, solver {{TBD}}, scikit-survival {{TBD}}, lifelines {{TBD}}, PyTorch {{TBD}}, decoupleR/GSVA {{TBD}}, geynius_flux {{TBD}}; lock file | M "Software"; CA |
| Custom code availability | GitHub + Zenodo DOI + Code Ocean; peer-review access to code | CA |

### B3. Data

| Item | Our plan | Where |
|---|---|---|
| Accession codes and unique identifiers or web links for public datasets | GDC project IDs; cBioPortal study ID; DepMap release; Human-GEM release tag; HF model IDs | DA |
| List of figures with associated raw data | Source Data file per figure | Source Data |
| Restrictions on data availability | None for processed data used. METABRIC raw data are controlled (EGA); we use the open processed data only. Stated. | DA |
| Data generated in the study | Derived features plus fold assignments on Zenodo (CC-BY 4.0) | DA |

### B4. Research involving human participants, their data, or biological material

| Item | Our plan | Where |
|---|---|---|
| Reporting on sex and gender | Sex as reported in TCGA/CPTAC; used as a covariate; sex-stratified sensitivity analysis for non-sex-specific cancers ({{TBD}}) | M "Feature set (i)"; SI |
| Reporting on race, ethnicity or other social groupings | Reported descriptively from TCGA where available. Not used as predictors. Limitation on generalisability noted. | SI Table 1; Discussion |
| Population characteristics | Age, stage and sex distributions per cohort | SI Table 1 |
| Recruitment | Not applicable (secondary analysis of public consortia data); describe consortium recruitment by citation | M |
| Ethics oversight | Secondary use of de-identified open-access data; institutional ethics confirmation or exemption {{TBD}} | M "Study design" |

### B5. Life sciences study design

| Item | Our plan | Where |
|---|---|---|
| Sample size | No a priori power calculation. Determined by data availability (cohorts with at least {{TBD}} events). Learning curves characterise sample-size dependence. Riley-style minimum-n reasoning cited [@riley2020]. | M "Study design", "Learning curves" |
| Data exclusions | Pre-specified: non-primary samples, duplicate aliquots, missing survival, infeasible flux models. Counts reported in a flow diagram. | M; SI Fig (CONSORT-style flow) |
| Replication | Repeated CV ({{TBD}} repeats); multiple cohorts; external cohorts; seed-stability of attributions | M "Evaluation"; R |
| Randomisation | Not applicable (observational); fold assignment random with fixed seeds | M |
| Blinding | Not applicable; analysis plan frozen before outcome modelling | M "Study design" |

### B6. Other items the form or the journal asks for

| Item | Plan |
|---|---|
| Clinical data / TRIPOD+AI | Complete the TRIPOD+AI checklist in the SI (development and external validation of prognostic models) [@collins2024tripodai]. |
| Dual-use, materials, antibodies, cell lines, animals | Not applicable (state N/A). |
| Code Ocean or peer-review code access | Provide a capsule link at submission. |
| Reproducibility tier | Gold target [@heil2021]: one command regenerates all numbers and figures (run in CI). |
| LLM disclosure | Methods statement on any LLM use, per Nature Portfolio AI policy. |

---

## Part C. Pre-submission gate for this study (must all be ☑)
- [ ] Analysis plan frozen and hashed before any outcome model is fit.
- [ ] FM pretraining-corpus overlap documented for each checkpoint.
- [ ] All {{TBD}} placeholders in `paper/manuscript.md` generated by the pipeline (no hand-typed numbers).
- [ ] References trimmed to about 70 in the main text (currently 97 keys cited in the manuscript; move method-only citations to the Methods/SI reference list).
- [ ] TRIPOD+AI, DOME (this file), leakage sheet and Reporting Summary completed and cross-checked against the final text.
