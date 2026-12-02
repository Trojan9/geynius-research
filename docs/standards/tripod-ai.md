# TRIPOD+AI checklist: study `fm-vs-flux`

TRIPOD+AI (Collins et al., BMJ 2024) for development and validation of prediction models. This study compares
feature representations for prognostic models rather than proposing one model for clinical use, so items about
a single deployable model (intended use, model presentation for use) are answered for the benchmark as a whole.
Updated 1 December 2026 against manuscript draft v0.2. ☑ done · ◐ partly · N/A not applicable.

| # | Item | Where / answer | Status |
|---|---|---|---|
| 1 | Title: identifies development/evaluation of prediction models, target population, outcome | Title + Abstract (survival prediction, cancer, TCGA) | ☑ |
| 2 | Abstract (TRIPOD+AI for Abstracts) | Abstract: data, design, models, performance with CI, external validation, conclusion | ☑ |
| 3a | Background: healthcare context and rationale | Introduction ¶1–4 | ☑ |
| 3b | Target population and intended use in the care pathway | Research setting, not intended for clinical use; stated in Discussion (practical guidance) | ◐ |
| 3c | Known health inequalities by sociodemographic group | Not analysed; race/ethnicity not used (Reporting Summary B4) | ◐ |
| 4 | Objectives: development and/or validation | Introduction last ¶; pre-registered Q1–Q6 (protocol §2) | ☑ |
| 5a | Data sources, representativeness | M "Cohorts and endpoints"; ST1 | ☑ |
| 5b | Dates of data collection | Consortium data (TCGA 2006–2014 accrual; GDC release 40); {{TBD: CPTAC/METABRIC dates by citation}} | ◐ |
| 6a | Setting, number and location of centres | Multicentre consortia, by citation | ◐ |
| 6b | Eligibility criteria | M "Cohorts and endpoints"; ST1 caption | ☑ |
| 6c | Treatments received | Not used; stated as not modelled | ◐ |
| 7 | Data preparation and quality checks | M "Feature sets", "Patient-specific fluxes"; flux feasibility check (A6) | ☑ |
| 8a | Outcome definition, time horizon | TCGA-CDR OS/PFI per cohort (ST1); external OS | ☑ |
| 8b | Outcome assessment blinded? | N/A (consortium-curated endpoints) | N/A |
| 9a | Predictors: choice, definition, timing | Clinical at diagnosis; transcriptomic blocks from the primary tumour (M "Feature sets") | ☑ |
| 9b | Predictor assessment blinded to outcome? | All features computed without outcome (sample-wise or in fold) | ☑ |
| 9c | Sociodemographic predictors | Age and sex only | ☑ |
| 10 | Sample size | All cohorts with ≥ 60 events (pre-specified); no power calculation; learning curves (Fig. 3) | ☑ |
| 11 | Missing data | Median imputation in fold; missing-stage indicator; infeasible flux samples excluded (ST1) | ☑ |
| 12a | Data used for development vs evaluation | Nested CV internally; full TCGA cohort for external models | ☑ |
| 12b | Predictor transformations | M "Feature sets"; in-fold standardisation and PCA | ☑ |
| 12c | Model type, building, hyperparameter tuning, internal validation | Elastic-net Cox; 3-fold inner CV; 5 × 5 outer CV | ☑ |
| 12d | Heterogeneity across centres/cohorts | Random-effects pooling, I² and prediction intervals (ST3) | ☑ |
| 12e | Performance measures and model comparison | Harrell's C (primary), Uno's C, IBS, calibration slope; corrected resampled t-test; Holm/BH | ☑ |
| 12f | Model updating/recalibration for external data | None (frozen models); per-dataset standardisation of omics (A5) | ☑ |
| 12g | Fairness assessment | Not done | ◐ |
| 13 | Class imbalance methods | N/A (survival outcome); folds stratified by event | ☑ |
| 14 | Fairness | Not done; stated as limitation | ◐ |
| 15 | Model output and thresholds | Continuous risk score; no thresholds | ☑ |
| 16 | Differences between development and evaluation data | External cohorts differ in platform (METABRIC microarray) and endpoint; stated | ☑ |
| 17 | Ethics | M "Ethics" | ☑ |
| 18a | Funding | None (Funding statement) | ☑ |
| 18b | Conflicts of interest | None declared | ☑ |
| 18c | Protocol | `docs/protocol/study-protocol.md`, tag `protocol-v1.0`, amendments A1–A10 | ☑ |
| 18d | Registration | Git tag and public repository (Zenodo 10.5281/zenodo.24722569); no external registry | ◐ |
| 18e | Data sharing | Data availability; derived data DOI at submission | ◐ |
| 18f | Code sharing | Code availability; GitHub + Zenodo | ☑ |
| 19 | Patient and public involvement | None | ☑ (state "none") |
| 20a | Participant flow, numbers with outcome | ST1 (eligible, excluded, analysed, events; excluded cohorts) | ☑ |
| 20b | Characteristics of participants | ST1 (age, sex, stage) | ☑ |
| 20c | Comparison of development and evaluation data | ST4 (external n/events); platform difference stated | ◐ |
| 21 | Number of participants and events in each analysis | ST1, ST4; learning-curve sizes (Fig. 3b k) | ☑ |
| 22 | Full model specification | Coefficients not reported (benchmark of 10 models × 19 cohorts × folds); code and configuration released | ◐ |
| 23a | Performance with CIs | Results; ST2–ST4 | ☑ |
| 23b | Performance across subgroups/clusters | Per-cohort results (Fig. 2a, ST2) | ☑ |
| 24 | Model updating results | N/A | N/A |
| 25 | Interpretation, including fairness | Discussion | ◐ |
| 26 | Limitations | Discussion ¶5 | ☑ |
| 27a | Handling poor-quality or unavailable input data in use | N/A (not a deployed model) | N/A |
| 27b | User interaction / expertise needed | N/A | N/A |
| 27c | Future research and next steps | Discussion ¶6 | ☑ |
