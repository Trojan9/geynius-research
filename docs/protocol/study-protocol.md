# Study protocol v1.0: Foundation-model embeddings versus mechanistic metabolic fluxes for cancer prognosis

**Status:** frozen before any outcome-linked analysis. Git tag `protocol-v1.0`.
**Decision record:** study topic chosen on 2026-11-29 (benchmark, with flux validation and the geynius_flux library as companion aims).
**Amendments:** every change after the freeze goes in §12, with date, reason and whether results had been seen. This is the protection reviewers look for against charges of HARKing or p-hacking.

---

## 1. Background and rationale
Patient-specific genome-scale metabolic models (GEMs) turn a transcriptome into reaction fluxes constrained by stoichiometry, mass balance and gene–protein–reaction (GPR) logic. Occhipinti, Angione and colleagues argue that such *mechanism-aware* features improve multimodal prognostic models (Trends Cell Biol 2023; Cell Rep Methods 2024; Cell Systems 2026). In parallel, transcriptomic foundation models (FMs) pretrained on very large expression compendia now provide general-purpose embeddings, and they are increasingly used as the default representation of expression data. The two approaches have never been compared head to head, or combined, under a leakage-safe and externally validated protocol. Because fluxes are a deterministic function of the same RNA, any value they add must come from the biological prior knowledge encoded in the network. This study is designed to isolate that contribution.

## 2. Research questions and pre-specified hypotheses
| ID | Question | Primary/Secondary | Hypothesis (H1) |
|---|---|---|---|
| Q1 | Do flux features add prognostic value beyond FM embeddings? | **Primary** | C-index(clinical+FM+Flux) > C-index(clinical+FM) |
| Q2 | Does the metabolic *network* matter, or only the metabolic *genes*? | **Primary** | C-index(Flux) > C-index(MetGenes) **and** C-index(Flux) > C-index(Flux-shuffledGPR) |
| Q3 | Is mechanism most useful when there are few patients? | Secondary | ΔC(Flux vs FM) is larger at n_train ∈ {25, 50, 100} than at the full n |
| Q4 | Do the conclusions transfer to independent cohorts/platforms? | Secondary | The Q1/Q2 direction is reproduced in CPTAC (RNA-seq) and METABRIC (microarray) |
| Q5 | Do the predicted fluxes agree with measured metabolism? | Secondary (validation) | Predicted flux/production capacity correlates with measured metabolite levels (CCLE, CPTAC-GBM) better than shuffled-GPR and metabolic-gene-expression controls; in-silico gene essentiality agrees with DepMap above chance |
| Q6 | Which pathways drive flux-based risk, and are they biologically plausible? | Exploratory | — |

A null result for Q1 still answers the question and is publishable. Q3 and Q5 then define *when* mechanism helps.

## 3. Data
| Role | Dataset | Endpoint |
|---|---|---|
| Development | TCGA primary tumours (one sample per patient), RNA-seq TPM | TCGA-CDR endpoints (Liu et al., Cell 2018) |
| External 1 (same platform family) | CPTAC pan-cancer RNA-seq | OS |
| External 2 (platform shift) | METABRIC (Illumina microarray) | OS (secondary: disease-specific survival) |
| Validation, metabolism | CCLE RNA-seq + CCLE metabolomics (Li et al., Nat Med 2019), DepMap CRISPR Chronos; CPTAC-GBM proteome/metabolome where open | — |

**Cohort inclusion rule (pre-specified):** a TCGA cohort is included if ≥ 60 primary-endpoint events occur among patients who have both RNA and the endpoint. The endpoint is OS, except where the TCGA-CDR authors advise PFI; in that case PFI is used and the reason recorded. The final list is produced mechanically by `scripts/data/` and stored in `data/processed/cohort_table.csv`. No cohort is added or dropped after results are seen.

**Exclusions:** non-primary samples, duplicate patients (keep the first aliquot alphabetically), survival time ≤ 0, missing endpoint.

## 4. Feature sets (the "arms")
Every arm uses exactly the same patients and the same folds.

| Arm | Content | Purpose |
|---|---|---|
| **C** | Age, sex (where relevant), pathological stage (ordinal; missing → own level) | Clinical floor; every other arm is also evaluated as C + X |
| **R** | log2(TPM+1) of protein-coding genes → top 5,000 by variance → PCA (50 comp.), all fitted in the training fold | Raw-data baseline |
| **M** | log2(TPM+1) of Human-GEM genes only → PCA (50), fitted in the training fold | Same genes as Flux, no network. *Q2 control* |
| **F** | Human-GEM patient-specific fluxes (E-Flux bounds + pFBA, sample-wise) → drop blocked reactions → reaction-level (PCA 50, fitted in fold) and subsystem-level (mean abs. flux) | Mechanism |
| **F₀** | As F, but on a GPR-shuffled Human-GEM (seeded, 5 shuffles; results averaged) | Network null. *Q2 control* |
| **P** | Pathway activity (PROGENy / Hallmark ssGSEA-style, sample-wise) | Knowledge-based but non-mechanistic control |
| **E** | Foundation-model embeddings (primary model chosen in `docs/methods/foundation-models.md`; secondary model as sensitivity analysis) | Data-driven representation |
| **E+F**, **E+M**, **E+F₀** | Concatenation (early fusion) and stacking (late fusion) | Q1 |

**Leakage rules:**
1. Flux, pathway-activity and FM embeddings are computed **sample-wise**, with no statistics shared across samples, so computing them once for all samples is fold-safe.
2. Every *cross-sample* step (variance filtering, scaling, PCA, imputation, feature selection, hyper-parameter tuning) is fitted inside the training fold only.
3. The FM may have been pretrained without labels on TCGA. This is label-free, but it is reported, and Q4 external validation exists to rule out memorisation effects.

## 5. Models
1. **Primary:** elastic-net Cox proportional hazards (scikit-survival `CoxnetSurvivalAnalysis`), with α and l1_ratio tuned by inner CV.
2. **Secondary:** random survival forest; a DeepSurv-style MLP (two layers, dropout, early stopping on an inner validation split).
3. **Exploratory:** a cross-attention fusion of E and F, in the style of the lab's Cell Rep Methods 2024 paper. It is reported only if the primary analyses are complete.

Hyper-parameter grids are fixed in `configs/models.yaml` before the analysis runs.

## 6. Validation design
- **Internal:** 5×5 repeated stratified (by event) cross-validation; the outer folds are for testing and an inner 3-fold CV handles tuning. Seeds 0–4. The fold assignments are saved to `results/splits/` and reused by every arm.
- **External (Q4):** train on the full TCGA cohort of the matching cancer type, tune by inner CV, and test once on CPTAC/METABRIC. Gene sets are harmonised to the intersection, and missing genes are reported per arm. No retraining or recalibration is done on the external data.
- **Learning curves (Q3):** n_train ∈ {25, 50, 100, 200, 400, all}, events stratified, with 20 random subsamples per size. Testing uses the same held-out outer folds.

## 7. Metrics
- **Primary:** Harrell's C-index on held-out folds.
- **Secondary:** Uno's C (τ = 5 years or the 90th percentile of follow-up), integrated Brier score (IBS) against Kaplan–Meier, time-dependent AUC at 1/3/5 years, and the calibration slope (external sets).
- Each test fold also gets a log-rank test with Kaplan–Meier curves at the training-median risk cut-off, for illustration only and never as a primary result.

## 8. Statistical analysis
- **Within a cohort:** the paired difference ΔC between two arms across the 25 outer test folds, tested with the Nadeau–Bengio corrected resampled t-test, which accounts for overlapping training sets. The 95% CI comes from the corrected variance.
- **Across cohorts (primary inference for Q1/Q2):** a random-effects meta-analysis (DerSimonian–Laird, with REML as sensitivity) of the per-cohort ΔC. The pooled ΔC is reported with its 95% CI, the I² and the prediction interval. A Wilcoxon signed-rank test over cohorts serves as a non-parametric check.
- **Multiplicity:** the Q1 and Q2 primary tests use Holm correction (3 tests). All secondary and per-cohort tests use Benjamini–Hochberg FDR (q < 0.05). Exact P values are reported (to 2 significant figures; P < 1×10⁻¹⁰ below that).
- **Smallest effect of interest:** ΔC = 0.01. A significant ΔC below 0.01 is reported as statistically detectable but practically negligible. Equivalence (TOST, ±0.01) is tested when the result is non-significant.
- **Q3:** a mixed model ΔC ~ log2(n_train) + (1|cohort). The pre-specified test is a negative slope.
- **Q5:** Spearman ρ between predicted flux/production capacity and measured metabolite abundance, per metabolite across cell lines. The median ρ is compared against both controls with paired Wilcoxon tests. For DepMap, the AUROC of in-silico essential genes against Chronos < −0.5, compared with the shuffled-GPR null.
- **Software:** Python (scikit-survival, lifelines, statsmodels). Versions are pinned in `requirements.lock`.

## 9. Interpretability (Q6)
SHAP values (on the Cox model with F and with E+F) are aggregated to Human-GEM subsystems, and over-representation is tested against all non-blocked reactions (hypergeometric test, BH). The analysis is repeated per cohort, and subsystems significant in ≥ 3 cohorts are reported. Findings are cross-checked against the literature, and the cross-check is labelled as such.

## 10. Reproducibility and reporting
- One command (`make all`) regenerates every number, table and figure from the raw downloads (Heil et al. "gold" standard).
- Every figure goes through `geynius_research.plotting.style` and is saved with its source data, git commit and journal profile.
- Checklists: DOME for ML (`docs/standards/dome-checklist.md`), TRIPOD+AI items relevant to prognostic modelling, and the Nature Reporting Summary.
- Code release: GitHub (made public at submission) with a Zenodo DOI and an MIT licence for `geynius_flux`.
- Compute: an Apple M1 laptop (8 GB RAM) for the GEM and survival modelling; free Google Colab GPU for FM embeddings. All runtimes are logged.

## 11. Planned figures (house style, Nature profile)
1. Study overview schematic (data → arms → models → validation), following the reference-paper recipe.
2. Pan-cohort performance: per-cohort C-index for every arm, and a forest plot of pooled ΔC for Q1/Q2.
3. Learning curves (Q3).
4. External validation (Q4): CPTAC and METABRIC, with calibration.
5. Mechanism controls and interpretability: F vs M vs F₀, plus SHAP subsystems.
6. Flux validation against measured metabolism (Q5): CCLE metabolomics, DepMap, CPTAC-GBM.

Extended Data covers the sensitivity analyses: the secondary FM, the RSF/DeepSurv models, an alternative context method, and per-cohort KM curves.

## 12. Amendment log
| Date | Section | Change | Reason | Results seen? |
|---|---|---|---|---|
| 2026-11-29 | §8 (sensitivity) | **A1:** pre-specified sensitivity analysis. Every block arm is also fitted with elastic-net Cox on the full standardised block (no PCA); the primary analysis is unchanged | The synthetic-data smoke test showed that a 50-component PCA can dilute a single highly predictive reaction | No: synthetic data only |
| 2026-11-29 | §6 (learning curves) | **A2:** learning curves use the outer folds of the first repeat (5 folds × 20 subsamples per size) and the arms C, M, F, F₀, E and E+F | Compute budget on free Colab (about 12 h per session); the primary internal CV is unchanged | No |
| 2026-11-29 | §8 (Q5) | **A3:** Q5 adds a third comparator, expression-free pFBA (the same medium and objective, no expression constraints). For Q5 to count as supported, expression-constrained fluxes must also beat this reference | The literature review found Machado & Herrgård 2014 (PLoS CB): expression-constrained fluxes often fail to beat expression-free pFBA. This is the standard reviewers will apply | No |
| 2026-11-29 | §3, §6 | **A4:** (i) TCGA RNA comes from GDC STAR-TPM (Xena GDC hub, GDC r40) instead of Toil RSEM; (ii) CPTAC cohorts are used for external validation only if they have ≥ 20 OS events (PDAC, GBM, HNSCC, LSCC, LUAD, CCRCC), each mapped to its TCGA counterpart, and METABRIC maps to TCGA-BRCA; (iii) external models are trained on the TCGA cohort's pre-specified endpoint and evaluated on external OS (the C-index is rank-based); (iv) for Q5, DepMap in-silico essentiality is run on 60 cell lines, sampled with seed 0 and stratified by lineage | (i) Toil lacks many TCGA tumours (UCEC 180/545), and GDC matches the CPTAC pipeline; (ii)-(iii) defined from event counts only, with no outcome modelling; (iv) the compute budget: genome-wide knockouts on every line would take more than 1,000 core-hours | No: event counts and data availability only |
| 2026-11-29 | §6 (external) | **A5:** before external validation, every omics feature (genes, fluxes, embeddings, pathways) is z-scored within its own dataset (the TCGA training cohort and the external cohort separately). No outcome information is used, and clinical variables are left unchanged. A sensitivity analysis without harmonisation is also reported | METABRIC is microarray (log2 intensity) and TCGA/CPTAC are RNA-seq, so the absolute scales are not comparable. Per-dataset standardisation is the standard label-free cross-platform step | No |
| 2026-11-30 | §4 (arm F) | **A6:** E-Flux now uses log2(1+TPM) scaling with a minimum bound factor of 0.01 (was linear, floor 0). The rule fixed in advance: take the smallest floor in {0.01, 0.02, 0.05} that gives non-zero biomass in ≥ 95% of a calibration set (40 TCGA tumours + 20 CCLE lines, random seed 1, expression only). 0.01 gave 100%/100%. The original linear E-Flux (floor 0.05) is kept as a sensitivity analysis. Samples with zero biomass are excluded from every arm | With floor 0, 73% of tumours had zero optimal biomass, so pFBA returned all-zero flux vectors (degenerate features). The flux engine's benchmark checked only solver status and missed this | No: expression only, no outcomes |
| 2026-11-30 | §9 (Q6) | **A7:** specification details fixed before any model was fitted on real data: (i) SHAP values are computed exactly for the linear Cox predictor (all preprocessing steps are affine, so each input reaction has one effective coefficient; SHAP = coefficient × centred value); (ii) one model per cohort and arm (F, E+F), refitted on all patients of the shared patient set with the same inner-CV tuning; (iii) the driver set is the top 5% of non-blocked reactions by mean \|SHAP\|; non-blocked = varies across that cohort's patients; (iv) significance q < 0.05 (BH within cohort and arm) | §9 named the test but not the driver-set threshold or how SHAP is computed through PCA | No: no outcome results exist |
| 2026-12-01 | §5, §8 | **A8 (POST HOC):** sensitivity analysis in which clinical covariates enter the elastic-net Cox model unpenalised (penalty factor 0; omics blocks tuned as before; the clinical-only arm becomes an ordinary Cox model). Run for all ten arms on the primary specification with the same splits and seeds; variant `clinunpen`. Reported separately from the pre-registered analyses, BH within its own family; it does not replace any primary result | First full run: every omics arm scored below clinical-only, and the primary specification shrinks clinical covariates together with omics features. Reviewers routinely ask whether this penalisation, rather than the omics, explains the loss | **Yes: decided after primary outcome results were seen. Labelled post hoc everywhere it is reported** |
| 2026-12-01 | §5 | **A9:** the secondary learners (random survival forest, DeepSurv-style MLP) and the exploratory cross-attention fusion are not run. The study reports the primary learner (elastic-net Cox) only, and the manuscript states this as a limitation | The primary, sensitivity and post-hoc analyses all point the same way, and the secondary learners would need about 10× the Colab compute of the primary grid. Reported here so the omission is visible rather than silent | **Yes: decided after primary outcome results were seen** |
| 2026-12-02 | §8 | **A10 (correction, not a change of plan):** two implementation errors in the secondary analysis were found while preparing the supplementary tables and fixed. (i) Secondary contrasts quoted in the manuscript had been taken from Uno's C rows, which overwrote the Harrell's C rows of the same name; they now use Harrell's C, the pre-registered metric (Uno's C is reported separately). (ii) Benjamini–Hochberg had been applied across all secondary tests at once; it is now applied within each family (one per specification and metric), as §8 and A8 specify. The three primary tests (Q1, Q2a, Q2b) were not affected | Brings the code in line with the frozen plan | No: restores the pre-specified analysis; no outcome-dependent choice |
