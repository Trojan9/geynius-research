# Interim results — 30 Nov 2026 (first full Colab run)

Source: `MyDrive/geynius-research/results/` (tables, figures, interpret, validation). Code at commit 6772cea
plus the uncommitted changes listed at the bottom. All notebooks 01-06 completed by 23:45.

## Primary analysis (protocol §8, Holm family of 3) — 19 TCGA cohorts, 5×5 CV, elastic-net Cox
| Test | Contrast | Pooled ΔC (95% CI) | p | p (Holm) | I² |
|---|---|---|---|---|---|
| Q1 | FM + flux vs FM | −0.0002 (−0.0018, 0.0014) | 0.77 | 1.0 | 0 |
| Q2a | Flux vs metabolic genes | +0.00003 (−0.0085, 0.0086) | 0.99 | 1.0 | 0 |
| Q2b | Flux vs shuffled-GPR flux | −0.0002 (−0.0071, 0.0066) | 0.94 | 1.0 | 0 |

Q1: the pooled CI lies inside the pre-registered ±0.01 equivalence margin → flux adds nothing to the
foundation model (equivalence, not just absence of evidence).

## Mean held-out C-index by arm (mean of 19 cohorts, primary variant)
Clinical 0.625 · Pathways 0.608 · RNA 0.603 · Metabolic genes 0.601 · Flux (shuffled) 0.602 ·
Flux 0.598 · FM + metabolic genes 0.589 · FM + shuffled flux 0.588 · FM 0.593 · FM + flux 0.586.

Secondary (BH): adding any omics block to clinical lowers C — E vs C −0.020 (p_BH 1e-4), F vs C −0.011
(p_BH 0.02), C+R vs C −0.011 (p_BH 0.02). F vs E +0.009 (13/19 cohorts; p_BH 0.15, not significant).

**Post-hoc sensitivity (amendment A8, run 1 Dec): clinical covariates unpenalised.** Every arm moves up to
within 0.011 of clinical-only (mean C: C 0.626, P 0.620, M 0.620, R 0.619, E 0.618, F0 0.618, E+M 0.618,
E+F0 0.618, E+F 0.617, F 0.615). No omics arm differs from clinical-only any more (E vs C −0.0009, 95% CI
−0.0022 to 0.0004; F vs C −0.0018, −0.0047 to 0.0010; both p_BH > 0.5), and Q1 tightens to
0.0000 (−0.0004, 0.0005). So the loss in the primary analysis comes from shrinking clinical covariates
together with omics; even without that, no omics representation adds to clinical covariates. The
small-penalty fallback (clinical penalty factor 0.01) was needed in 17 of 8,550 folds.

## Q3 learning curves (mixed model dC ~ log2 n + (1|cohort); pre-registered: negative slope)
| Contrast | Slope per doubling (95% CI) | one-sided p (negative) |
|---|---|---|
| F vs E | +0.0020 (+0.0004, +0.0035) | 0.99 |
| E+F vs E | −0.0004 (−0.0013, +0.0005) | 0.21 |
| F vs M | +0.0028 (+0.0013, +0.0043) | 1.00 |
| F vs F0 | +0.0017 (+0.0002, +0.0033) | 0.99 |
Not supported: mechanism does not help more in small cohorts; flux's small edge grows slightly with n.
Clinical-only stays best at every training size (Fig. 3a).

## Q4 external validation (7 cohorts: 6 CPTAC + METABRIC; harmonised per A5 unless stated)
Median external C: clinical 0.585, pathways 0.605, RNA 0.589, F 0.580, E 0.579, E+F 0.517.
Q1 direction (E+F vs E): median −0.012, positive in 1/7 cohorts (unharmonised −0.018, 1/7) — flux does
not help the FM externally either, and E+F transfers worst (median calibration slope 0.25, i.e. overfit
risk scores). Q2a F vs M: median +0.011, 5/7 (unharmonised −0.007, 2/7: not robust). Q2b F vs F0:
median −0.004, 3/7. Descriptive only: one prediction per cohort, no resampling.

## Q5 flux validation
- **Part A, CCLE metabolomics (895 lines, 106 metabolites):** median Spearman ρ — flux 0.00, shuffled 0.00,
  expression-free pFBA 0.00 (constant by construction), metabolic genes 0.027. F < M (p_BH 1e-4); F vs F0
  p_BH 0.07. Flux turnover does not track metabolite abundance (honest negative; flux ≠ concentration).
  Note: a bug (all-NaN genes → silent ρ = 0 for M) was found and fixed before interpretation.
- **Part B, DepMap essentiality (60 lines, lineage-stratified, seed 0):** median AUROC — line-specific flux
  0.735, generic expression-free model 0.721, shuffled GPR 0.499. F vs F0 p_BH 3e-11; F vs generic p_BH 2e-7.
- CPTAC-GBM metabolome/lipidome converted (`data/processed/cptac_gbm_*.parquet`); tumour-level analysis
  not yet implemented.

## Q6 interpretability (amendment A7; subsystems significant in ≥3 cohorts)
Both F and E+F: ubiquinone synthesis (13/19 cohorts for E+F), fatty-acid biosynthesis (11), acyl-CoA
hydrolysis (10), cytosolic fatty-acid activation (10), vitamin B6 metabolism (3).
Sensitivity (run 1 Dec): fully coupled reaction sets (identical flux up to scale) collapsed to one unit
before the test. Robust: ubiquinone synthesis (E+F 11/19 cohorts, F 9/19; median fold 15.8 and 10.0) and
fatty-acid biosynthesis (6/19, 5/19). Acyl-CoA hydrolysis, cytosolic FA activation and vitamin B6 drop out:
they were artefacts of coupled reactions.

## Figures
All six figures re-rendered 1 Dec in Arial (TrueType embedded); widths ≤183 mm; 600 dpi TIFF/PNG; source data per figure.

## Engineering changes made during the run (all synced to Drive; not yet committed)
- runner: fold-level parallelism (joblib/loky, BLAS 1 thread/worker) — results unchanged (fixed seeds)
- metrics: IBS returns NaN for non-finite survival curves; td-AUC falls back to the training follow-up
  window when IPCW is undefined (flagged `auc_restricted`); `risk_finite` recorded per fold
- q5: parallel knockout screen; lines.json written once; NaN propagation fix in the M comparator
- learning curves skip cohorts without splits
- figures: Fig 1 added; Fig 2–4, 6 layout fixes; Fig 3 uses nominal sizes
- sync_to_drive: only top-level data/results excluded; notebooks excluded unless SYNC_NOTEBOOKS=1
- Colab ops: duplicate same-name Drive folders from parallel VMs were merged (`_duplicates_20261130/`)
