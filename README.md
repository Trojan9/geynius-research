# Geynius Research

Private research programme of Geynius. It runs computational biology / bioinformatics studies
(genomics, transcriptomics, tissues, multi-omics) from the first question to a paper ready to submit to a journal.

## How the work is organised ("departments")

| Department | Responsibility | Output |
|---|---|---|
| Publication Standards | What journals and reviewers check (Nature Portfolio, Bioinformatics, PLOS CB, Genome Biology, DOME/TRIPOD-AI, FAIR) | `docs/standards/` |
| Figures & Visual Identity | One house style, one palette, used in every figure; analysis of the reference paper | `docs/figures/`, `src/geynius_research/plotting/` |
| Topic Scouting | Candidate research topics, with data, method, artifact and impact | `docs/topics/` and GitHub issues |
| Data & Methods | Pipelines, statistics, validation (starts once a topic is chosen) | `src/`, `results/` |
| Writing | Manuscript, supplementary material, cover letter | `paper/` |

## Flux Engine: `geynius_flux`

Open Python library (COBRApy + the open HiGHS solver) that turns expression profiles into patient-specific
Human-GEM fluxes and ML-ready features. It is the study's code artifact. Methods, equations, medium and references:
[`docs/methods/flux-engine.md`](docs/methods/flux-engine.md). Timings: `results/benchmarks/flux_timing.md`.

```bash
pip install -e .                                   # installs the `geynius-flux` command
geynius-flux fetch-model                           # Human-GEM v2.1.1, sha256-verified, into data/raw/models/
geynius-flux run --expr data/processed/tcga_tpm.parquet --method eflux --out data/features/tcga/flux.parquet
geynius-flux run --expr X.parquet --method eflux --null-seed 0 --out flux0_s0.parquet   # shuffled-GPR null
geynius-flux run --expr X.parquet --method pfba_noexpr --out flux_noexpr.parquet        # no-expression reference
geynius-flux run --expr X.parquet --method metabolic_expression --out met.parquet       # Human-GEM genes only
geynius-flux features --flux flux.parquet --out flux_features.parquet --level both      # reactions + subsystems
```

- Methods: `eflux` (E-Flux bounds + pFBA, primary), `pfba_noexpr`, `gimme`, `imat` (experimental, too slow at scale).
- Every method is sample-wise (no statistic across samples), so fluxes cannot leak between CV folds.
- The runner is parallel (`--n-jobs`, default: all cores capped by RAM), checkpoints every `--chunk-size` samples to
  `<out>.chunks/` and resumes after a crash or a Colab disconnect. Failed samples are logged and kept as NaN rows with
  their solver status in `<out>.status.parquet`.
- Full-cohort runs happen on Colab: `notebooks/colab/02_fluxes.ipynb` writes
  `data/features/<dataset>/{met,flux,flux0_s0..s4,flux_noexpr}.parquet`.

## Rules
- **Figures**: we always use `geynius_research.plotting`. One palette, Arial, sized to Nature's 89 / 183 mm column widths,
  exported as vector PDF + SVG plus a 600 dpi TIFF/PNG. Every plot we produce is kept in `results/figures/` along with the data behind it.
- **Reproducibility**: we use public data with accession IDs, pinned environments, fixed seeds and a script for every number in the paper.
- **Decisions**: if a decision needs the founder (topic, authorship, target journal, spending money) we raise a GitHub issue labelled `needs-founder`.

## Status
Phase 0: standards, lab alignment, house style, topic shortlist. **Waiting for the founder to choose a topic.**
