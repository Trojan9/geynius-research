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

**Interpretation / open decision (founder + supervisors):** clinical covariates are penalised together with
omics in the elastic net. A common sensitivity analysis leaves clinical covariates unpenalised. It was not
pre-registered; if run it must be labelled post hoc. Not run.

## Q3 learning curves (mixed model dC ~ log2 n + (1|cohort); pre-registered: negative slope)
| Contrast | Slope per doubling (95% CI) | one-sided p (negative) |
|---|---|---|
| F vs E | +0.0020 (+0.0004, +0.0035) | 0.99 |
| E+F vs E | −0.0004 (−0.0013, +0.0005) | 0.21 |
| F vs M | +0.0028 (+0.0013, +0.0043) | 1.00 |
| F vs F0 | +0.0017 (+0.0002, +0.0033) | 0.99 |
Not supported: mechanism does not help more in small cohorts; flux's small edge grows slightly with n.
Clinical-only stays best at every training size (Fig. 3a).

## Q4 external validation
252 result files (6 CPTAC cohorts + METABRIC, with and without per-dataset harmonisation, A5). See Fig. 4.
Summary statistics to be extracted in the final 06 run.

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
Caveat to address: reactions in linear pathways carry identical flux (fully coupled), so they share SHAP
values and enter the top 5% together, inflating subsystem enrichment. Add a sensitivity analysis that
collapses fully coupled reaction sets before the hypergeometric test.

## Engineering changes made during the run (all synced to Drive; not yet committed)
- runner: fold-level parallelism (joblib/loky, BLAS 1 thread/worker) — results unchanged (fixed seeds)
- metrics: IBS returns NaN for non-finite survival curves; td-AUC falls back to the training follow-up
  window when IPCW is undefined (flagged `auc_restricted`); `risk_finite` recorded per fold
- q5: parallel knockout screen; lines.json written once; NaN propagation fix in the M comparator
- learning curves skip cohorts without splits
- figures: Fig 1 added; Fig 2–4, 6 layout fixes; Fig 3 uses nominal sizes
- sync_to_drive: only top-level data/results excluded; notebooks excluded unless SYNC_NOTEBOOKS=1
- Colab ops: duplicate same-name Drive folders from parallel VMs were merged (`_duplicates_20261130/`)
