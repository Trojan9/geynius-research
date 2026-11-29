# Flux Engine: design note (`geynius_flux`)

Status: implemented on branch `study/fm-vs-flux`, 2026-11-29. Code: `src/geynius_flux/`. Tests: `tests/test_flux_engine.py`.
Colab runner: `notebooks/colab/02_fluxes.ipynb`. Timings: `results/benchmarks/flux_timing.{md,json}` (script `scripts/flux_benchmark.py`).

## 1. Purpose

The study asks whether foundation-model (FM) embeddings make mechanistic metabolic-flux features redundant for cancer
prognosis (topic-scouting Candidate 5). The flux features must be (i) patient-specific, (ii) built with open software,
(iii) free of train/test leakage, and (iv) paired with controls that separate "the network adds information" from
"the metabolic genes add information". `geynius_flux` is the open Python library that produces them (Candidate 6). It
replaces the lab's MATLAB/COBRA Toolbox scripts with COBRApy and HiGHS, and it runs on a laptop or on Colab.

## 2. Model

| Item | Value |
|---|---|
| Model | Human-GEM **v2.1.1** (SysBioChalmers, released 2026-10-07), the current release of Human1 (Robinson et al. 2020) |
| Files | `model/Human-GEM.xml` (SBML L3 FBC v2) and `.yml`, `genes.tsv`, `reactions.tsv`, `metabolites.tsv`, `data/metabolicTasks/metabolicTasks_Essential.txt` |
| Integrity | sha256 for every file pinned in `src/geynius_flux/data/human_gem_manifest.json`; `geynius-flux fetch-model` downloads and verifies (`data/raw` is git-ignored) |
| Size | 12,748 reactions, 8,374 metabolites, 2,870 genes (Ensembl IDs), 7,746 reactions with a GPR, 1,654 exchanges, 146 subsystems |
| Objective | `MAR13082`, "Generic human cell biomass reaction" |
| Licence | CC BY 4.0 |

SBML parsing takes about 40 s, so `load_model` caches a pickle (`Human-GEM.xml.hybrid.pkl`) next to the SBML, and
worker processes load the prepared model in about 1 to 3 s.

## 3. Solver

All optimisation uses **HiGHS** (open source, MIT; Huangfu & Hall 2018), version 1.16.0.

- COBRApy (0.32.1) loads the model, applies the medium, parses GPRs and builds the stoichiometric matrix. The optlang
  HiGHS interface (`model.solver = "hybrid"`, i.e. HiGHS for LP/MILP) is set on every loaded model, and the tests use it
  as the reference implementation of pFBA.
- For cohort runs, `geynius_flux.lp.HighsFluxLP` passes the same LP to `highspy` once per worker and then changes only
  column bounds and costs for each sample. The optlang interface rebuilds the whole HiGHS model from Python
  dictionaries on every solve (about 0.6 s for each LP on Human-GEM). The direct route is about 3 times faster, and it
  gives the same optimum: on the E. coli core model the pFBA objective and total flux match `cobra.flux_analysis.pfba`
  to 1e-6 (unit test), and on Human-GEM the biomass optimum and total flux of an E-Flux sample matched COBRApy to 1e-7.
- **Warm starts are off.** Hot-starting from the previous sample's basis was slower (2 to 9 s per sample) than a cold
  solve with presolve (1 to 2 s), because E-Flux changes nearly every bound. Each solve runs `clearSolver()` first.
- One HiGHS thread for each process. Parallelism comes from one process per core.

## 4. Gene expression to reaction expression (GPR rules)

Input: expression in **linear TPM** (samples x genes). `log2(TPM+1)` input is back-transformed
(`--input-scale log2_tpm1`). METABRIC is microarray log2 intensity, so `--input-scale log2` uses `2^x`, a linear
intensity, not TPM. Ensembl version suffixes are removed and symbols are mapped through Human-GEM gene names.
Duplicate genes are summed on the linear scale.

For reaction *j* with GPR rule *G_j*, the reaction expression *x_j* is the rule evaluated recursively:

- `a AND b` → `min(x_a, x_b)` (a complex needs every subunit)
- `a OR b` → `max(x_a, x_b)` (default), or `x_a + x_b` (`--or-rule sum`; isozymes add capacity, as in Colijn et al. 2009)

A gene missing from the expression matrix counts as unknown (NaN) and min, max and sum ignore it. A reaction with no
GPR, or with only unknown genes, gets NaN, which leaves it unconstrained.

## 5. Methods

Notation: *v* is the flux vector, *S* the stoichiometric matrix, and *lb⁰*, *ub⁰* the model bounds after the medium is
applied. Every per-sample quantity below is computed **from that sample alone** (section 7).

### 5.1 `eflux_pfba` (primary): E-Flux bounds + parsimonious FBA

E-Flux (Colijn et al. 2009) scales each reaction's bounds by its relative expression in the sample:

    e_j = min(1, f(x_j) / Q_q(f(x)))          f = identity (default) or log2(1+·);  Q_q = within-sample q-quantile, q = 0.99
    lb_j = lb⁰_j · e_j,   ub_j = ub⁰_j · e_j  for reactions with a GPR;  unchanged otherwise

The 0.99 quantile, instead of the maximum, stops one extreme transcript (for example a mitochondrially encoded gene)
from compressing every other bound towards zero. `eflux_quantile=1.0` restores the original max-normalisation.

pFBA (Lewis et al. 2010) is then solved as two LPs over the irreversible split *v = p − q*, *p, q ≥ 0*:

    (1)  z* = max v_biomass        s.t.  S v = 0,  lb ≤ v ≤ ub
    (2)  min Σ_j (p_j + q_j)       s.t.  S v = 0,  lb ≤ v ≤ ub,  v_biomass ≥ φ z*      (φ = pfba_fraction = 1.0)

Output: *v* from stage (2), one value per reaction (12,748), plus status and *z** in the status table. pFBA picks a
unique, minimal-enzyme flux distribution from the degenerate FBA optimum, so the features are reproducible.

### 5.2 `pfba_noexpr`: no-expression reference (protocol amendment A3)

This uses the same medium, objective and pFBA as 5.1, with *lb = lb⁰* and *ub = ub⁰*. One solve gives one generic flux
vector, and the runner copies it to every sample. It is the "no expression data" baseline used by Machado & Herrgård
(2014), who found that it often predicted fluxes as well as expression-constrained methods. Any prognostic signal in
`flux` beyond this constant vector must come from the expression constraints. On Human-GEM with the Ham's medium,
*z** = 74.76 h⁻¹ (uptakes unbounded; see section 6).

### 5.3 `gimme`: alternative context method (GIMME; Becker & Palsson 2008)

    θ   = P_p(x)  (within-sample percentile, p = gimme_percentile = 25)
    c_j = max(0, θ − x_j)   (0 if x_j is NaN)
    z⁰  = max v_biomass under lb⁰, ub⁰   (computed once per model; identical for every sample)
    (1) s* = min Σ_j c_j (p_j + q_j)   s.t. S v = 0, lb⁰ ≤ v ≤ ub⁰, v_biomass ≥ f z⁰       (f = gimme_fraction = 0.9)
    (2) min Σ_j (p_j + q_j)           s.t. the same constraints and Σ_j c_j (p_j + q_j) ≤ s*(1 + 10⁻⁶)

Stage (2) is a parsimonious tie-break, because GIMME's optimum is highly degenerate. Output: *v* from (2), with the
inconsistency score *s** as the objective. GIMME is tractable at about 4.7 s per sample (section 9). It is provided
as a sensitivity analysis, not as the primary method.

### 5.4 `imat` (experimental): iMAT (Shlomi et al. 2008)

High (H) and low (L) reaction sets come from within-sample percentiles (75th and 25th). The MILP is:

    max Σ_{j∈H}(y⁺_j + y⁻_j) + Σ_{j∈L} y_j
    v_j + y⁺_j (lb_j − ε) ≥ lb_j,   v_j + y⁻_j (ub_j + ε) ≤ ub_j            j ∈ H   (ε = 1)
    lb_j (1 − y_j) ≤ v_j ≤ ub_j (1 − y_j)                                   j ∈ L
    S v = 0,  y binary

**Dropped from the production runs.** Each Human-GEM sample has about 3,900 to 4,500 binaries. On a real TCGA profile
(4,469 binaries; 3,920 reactions in H ∪ L), HiGHS reached the default 0.1 % relative MIP gap after **150 s**, with 3,374
reactions satisfied against a bound of 3,377. On a synthetic profile it proved no optimality within 300 s: the incumbent
was 3,047 out of at most 3,875. At 150 to 300 s per sample, the 14,480 study samples need 600 to 1,200 core-hours for
*each* pass, and the study needs six passes (flux plus five nulls): 3,600 to 7,200 core-hours. That is 75 to 150 days
on Colab's 2 vCPUs. Truncated MILP solutions would also make the features depend on the time limit and on the machine.
iMAT stays in the library (with `time_limit` and MIP diagnostics in `HighsFluxLP.last_mip`) for small cohorts or for
users with commercial MILP solvers. **GIMME is the alternative context method in the study.**

### 5.5 `metabolic_expression` control (`met.parquet`)

This is `log2(1 + TPM)` of the 2,870 Human-GEM genes only. The columns are every model gene in sorted order, NaN if
absent. These are the genes that drive the flux methods, without the network. If `flux` beats `met`, the stoichiometric
network adds signal beyond simply selecting metabolic genes.

### 5.6 Shuffled-GPR null network (`flux0_s0 … flux0_s4`)

The same `eflux_pfba` pipeline runs on a network whose gene labels inside the GPR rules have been randomly permuted
with seed *k* (`--null-seed k`, *k* = 0..4): gene *i* in every rule is replaced by gene *π_k(i)*. This is
**degree-preserving**. Every rule keeps its AND/OR structure, every gene keeps the same number of reactions, and the
set of reactions with GPRs, the stoichiometry, the medium and the objective are unchanged. Only *which* gene controls
*which* reaction is scrambled. The permutation is fixed for a seed, so every sample sees the same null network. If
`flux` beats the nulls, the biological gene-reaction mapping matters. If not, any gain over `met` comes from generic
network structure or from the transformation.

## 6. Medium

The default `hams` medium is the **Ham's F-12-based medium defined by Human-GEM itself** in the essential metabolic
task "Growth on Ham's media (biomass production)" (`metabolicTasks_Essential.txt`, Human-GEM v2.1.1; Robinson et al.
2020; base medium Ham 1965). Human-GEM and ftINIT (Gustafsson et al. 2023) use this medium to check that generic and
context-specific models can grow. It allows uptake of 44 metabolites:

- **Amino acids (20):** arginine, histidine, lysine, methionine, phenylalanine, tryptophan, tyrosine, alanine, glycine,
  serine, threonine, aspartate, glutamate, asparagine, glutamine, isoleucine, leucine, proline, valine, cysteine.
- **Vitamins and cofactors:** thiamin, folate, biotin, pantothenate, choline, inositol, nicotinamide, pyridoxine,
  riboflavin, aquacob(III)alamin, lipoic acid, retinoate, α- and γ-tocopherol.
- **Nucleobase and nucleoside:** hypoxanthine, thymidine.
- **Fatty acids:** linoleate, linolenate.
- **Other:** glucose, sulfate, Pi, Fe²⁺, O₂, H₂O.

All other uptakes are closed, and every exchange may secrete (≤ 1000), as in the task's `ALLMETSIN[e]`. Exchange
IDs: `geynius_flux.medium.HAMS_MEDIUM`.

Uptake bounds are left open (1000), as in the Human-GEM task. This is deliberate for E-Flux: the expression-scaled
enzyme bounds should be the binding constraints, not arbitrary uptake rates (Colijn et al. 2009 used no measured
uptakes). A concentration-scaled HPLM medium (Cantor et al. 2017) is a possible sensitivity analysis. It was not
adopted because Human-GEM ships no HPLM mapping and the concentration-to-uptake conversion is itself an assumption.
Custom media can be passed as `{exchange_id: max_uptake}`.

## 7. Leakage: why the features are sample-wise

The bounds (5.1), thresholds (5.3, 5.4), GPR evaluation (4) and the expression control (5.5) all use only the sample's
own expression vector and fixed model constants. Nothing is estimated across samples: there is no gene-wise
normalisation, no cohort mean or percentile, and no fitted parameter. The null permutation and *z⁰* are model
constants. The output for a sample is therefore identical whether it is computed alone, inside its CV fold or with the
whole cohort (unit test `test_samplewise_no_leakage`). The only cross-sample step is feature filtering, which drops
blocked and zero-variance reactions (section 8). `FluxFeaturizer` is a fit/transform object, so the filter is fitted
on the training fold and applied to the test fold.

## 8. Feature post-processing (`FluxFeaturizer`)

- **Reaction level.** Drop reactions with training max |v| ≤ 1e-9 (blocked) or training variance ≤ 1e-12.
- **Subsystem level.** For each sample and each of Human-GEM's 146 subsystems, take the sum (default), or the mean, of
  |v| over the subsystem's reactions, or the signed sum. Optionally exclude subsystems (for example
  "Exchange/demand reactions"). Zero-variance subsystems are then dropped.
- `level="both"` returns `rxn:`- and `sub:`-prefixed columns. Infeasible samples stay as NaN rows; imputation is left to
  the modelling code.

## 9. Runtime and memory (benchmark, Apple M1, 8 GB, 2026-11-29)

The benchmark used the first 20 real TCGA primary-tumour profiles from `data/processed/tcga_tpm.parquet` (linear TPM),
with one core per method and a fresh process for each method:

| Method | s/sample, quieter run | s/sample, loaded machine (load ≈ 9.6) | Max s/sample | Peak RAM (GB) | Status |
|---|---|---|---|---|---|
| `metabolic_expression` | 0.007 | 0.004 | — | 0.52–0.58 | 20/20 |
| `pfba_noexpr` (a single solve) | 3.2 | 12.0 | — | 0.47–0.53 | optimal |
| `eflux_pfba` | **1.13** | 3.00 | 11.9–23.6 | 0.42–0.51 | 20/20 optimal |
| `eflux_pfba`, null seed 0 | 0.59 | 0.97 | 2.9–6.9 | 0.54–0.71 | 20/20 optimal |
| `gimme` | 4.69 | 4.00 | 5.3–20.1 | 0.60–0.62 | 20/20 optimal |
| `imat` (300 s limit) | 150 (1 sample) | — | — | 0.59 | 0.09 % gap |

Parallel runner: 6 workers on 60 TCGA samples took 86 s wall including start-up (1.44 s/sample of wall time). The mean
solve time inside the loaded workers was 2.18 s/sample. Per-sample time is heavy-tailed, because a few profiles need
many more simplex iterations, and all samples were optimal.

Peak resident memory is about 0.5 to 0.6 GB per worker. The runner's default `n_jobs` is `os.cpu_count()`, capped at
(RAM − 1.5 GB) / 0.6 GB.

**Projected full-cohort runtime** for 14,480 samples (TCGA 10,000, CPTAC 1,500, CCLE 1,000, METABRIC 1,980) and six
E-Flux passes (`flux` plus 5 nulls; `met` and `flux_noexpr` take seconds). The conservative figure uses 2.2 s/sample per
core for the real network (the in-worker time under 6-way load) and 1.0 s for the nulls:

| Setting | One E-Flux pass | E-Flux + 5 nulls |
|---|---|---|
| Core-hours (conservative) | 8.9 | ~29 |
| Core-hours (quieter laptop run: 1.13 / 0.59 s) | 4.5 | ~16 |
| M1 laptop, 6 workers | 1.5 h | ~5 h |
| Colab standard CPU (2 vCPU; ×1.5–2 for hyperthreads) | 6.6–8.9 h | ~22–29 h over several sessions |
| Colab high-RAM CPU (8 vCPU; ×1.5–2) | 1.7–2.2 h | ~5.5–7 h |
| GIMME sensitivity (one pass, 4–4.7 s/sample) | 16–19 core-h | — |
| iMAT (one pass, ≥ 150 s/sample) | ≥ 600 core-h | not feasible ×6 |

Checkpoints every 100 samples mean that a Colab disconnect loses at most about 2 to 4 minutes of work per worker.

## 10. Runner and outputs

- `run_batch` and `geynius-flux run`: samples are processed in fixed chunks (default 100). Each finished chunk is
  written atomically (`.part`, then rename) to `<out>.chunks/chunk_NNNNN.parquet`. `run.json` pins the configuration,
  the model checksum and the sample-list hash. Re-running resumes, and a changed configuration is refused unless
  `--overwrite` is given.
- Outputs: `<out>.parquet` (samples x 12,748 reactions, float32, index `sample_id` as string) and
  `<out>.status.parquet` (`status`, `objective`, `seconds`). Infeasible samples or errors are logged with their status
  and stored as NaN rows. They never stop a run.
- Colab (`02_fluxes.ipynb`) writes the evaluation contract `data/features/<dataset>/{met, flux, flux0_s0..s4,
  flux_noexpr}.parquet` for TCGA, CPTAC, METABRIC and CCLE. Logs go to `logs/02_fluxes_<dataset>.log`.

## 11. Parameters (defaults)

| Parameter | Default | Meaning |
|---|---|---|
| `medium` | `hams` | Section 6 |
| `or_rule` | `max` | GPR OR operator (AND = min) |
| `eflux_transform` | `linear` | `log1p` is the alternative |
| `eflux_quantile` | 0.99 | Within-sample normaliser |
| `eflux_floor` | 0 | Minimum scaling factor |
| `pfba_fraction` | 1.0 | Biomass kept in pFBA stage 2 |
| `gimme_percentile` / `gimme_fraction` | 25 / 0.9 | GIMME threshold and required biomass |
| `imat_low` / `imat_high` / `imat_epsilon` | 25 / 75 / 1 | iMAT sets and activity threshold |
| `null_seed` | none | Shuffled-GPR network seed |
| `chunk_size` | 100 | Samples per checkpoint |

## 12. Limitations

- **Fluxes are a deterministic function of the same RNA.** They can add only inductive bias, never new information.
  This is the scientific point the controls (5.2, 5.5, 5.6) are designed to test.
- **Biomass maximisation is an assumption.** Tumours need not maximise growth (HyperGenie 2026 makes the same point).
  pFBA picks one optimum; flux sampling would be more complete but is about 100 times more expensive.
- **E-Flux bounds are relative.** With open uptakes the absolute scale of the fluxes is arbitrary within a sample.
  Scale-free models (for example rank-based or standardised within the training fold) are advisable downstream.
- **Bulk tumour RNA mixes stromal and immune cells.** Fluxes partly reflect tissue composition.
- **METABRIC is microarray.** Linear intensities replace TPM, so its fluxes are comparable within METABRIC but not on
  the same scale as the RNA-seq cohorts.

## 13. References

- Colijn C, et al. Interpreting expression data with metabolic flux models: predicting *Mycobacterium tuberculosis* mycolic acid production. *PLoS Comput Biol* 2009;5:e1000489. https://doi.org/10.1371/journal.pcbi.1000489 (E-Flux)
- Lewis NE, et al. Omic data from evolved *E. coli* are consistent with computed optimal growth from genome-scale models. *Mol Syst Biol* 2010;6:390. https://doi.org/10.1038/msb.2010.47 (pFBA)
- Shlomi T, Cabili MN, Herrgård MJ, Palsson BØ, Ruppin E. Network-based prediction of human tissue-specific metabolism. *Nat Biotechnol* 2008;26:1003–1010. https://doi.org/10.1038/nbt.1487 (iMAT)
- Becker SA, Palsson BØ. Context-specific metabolic networks are consistent with experiments. *PLoS Comput Biol* 2008;4:e1000082. https://doi.org/10.1371/journal.pcbi.1000082 (GIMME)
- Machado D, Herrgård M. Systematic evaluation of methods for integration of transcriptomic data into constraint-based models of metabolism. *PLoS Comput Biol* 2014;10:e1003580. https://doi.org/10.1371/journal.pcbi.1003580 (no-expression pFBA reference)
- Robinson JL, et al. An atlas of human metabolism. *Sci Signal* 2020;13:eaaz1482. https://doi.org/10.1126/scisignal.aaz1482 (Human-GEM); repository https://github.com/SysBioChalmers/Human-GEM (release v2.1.1)
- Gustafsson J, et al. Generation and analysis of context-specific genome-scale metabolic models derived from single-cell RNA-Seq data. *PNAS* 2023;120:e2217868120. https://doi.org/10.1073/pnas.2217868120 (ftINIT; Ham's growth task)
- Ham RG. Clonal growth of mammalian cells in a chemically defined, synthetic medium. *PNAS* 1965;53:288–293. https://doi.org/10.1073/pnas.53.2.288 (Ham's F-12)
- Cantor JR, et al. Physiologic medium rewires cellular metabolism and reveals uric acid as an endogenous inhibitor of UMP synthase. *Cell* 2017;169:258–272. https://doi.org/10.1016/j.cell.2017.03.023 (HPLM, not used)
- Ebrahim A, Lerman JA, Palsson BØ, Hyduke DR. COBRApy: COnstraints-Based Reconstruction and Analysis for Python. *BMC Syst Biol* 2013;7:74. https://doi.org/10.1186/1752-0509-7-74
- Jensen K, Cardoso JGR, Sonnenschein N. Optlang: an algebraic modeling language for mathematical optimization. *JOSS* 2017;2:139. https://doi.org/10.21105/joss.00139
- Huangfu Q, Hall JAJ. Parallelizing the dual revised simplex method. *Math Prog Comp* 2018;10:119–142. https://doi.org/10.1007/s12532-017-0130-5 (HiGHS); https://highs.dev
