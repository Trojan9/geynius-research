# Foundation-model embeddings vs mechanistic metabolic fluxes for cancer prognosis

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24722569.svg)](https://doi.org/10.5281/zenodo.24722569)

Code, protocol and manuscript for a pre-registered benchmark of transcriptomic representations for survival
prediction in 19 TCGA cancer cohorts, with external validation in CPTAC and METABRIC and flux validation against
CCLE metabolomics and DepMap essentiality.

- **Protocol** (frozen before outcome modelling, with a dated amendment log): [`docs/protocol/study-protocol.md`](docs/protocol/study-protocol.md)
- **Manuscript**: [`paper/manuscript.md`](paper/manuscript.md), generated from [`paper/manuscript.src.md`](paper/manuscript.src.md)
  by `python scripts/render_manuscript.py`. Every number in the text comes from `paper/manuscript_numbers.json`.
- **Preprint**: Zenodo [10.5281/zenodo.24745462](https://doi.org/10.5281/zenodo.24745462) (manuscript and
  Supplementary Information; not peer reviewed)
- **Derived data** (fluxes, embeddings, pathway scores, clinical tables, folds and all results): Zenodo
  [10.5281/zenodo.24732979](https://doi.org/10.5281/zenodo.24732979)
- **Results summary**: [`docs/results/`](docs/results/)
- **Methods notes**: flux engine [`docs/methods/flux-engine.md`](docs/methods/flux-engine.md), foundation models
  [`docs/methods/foundation-models.md`](docs/methods/foundation-models.md), data [`docs/data/DATA.md`](docs/data/DATA.md)
- **Reporting**: DOME checklist [`docs/standards/dome-checklist.md`](docs/standards/dome-checklist.md)

## Repository layout

| Path | Content |
|---|---|
| `src/geynius_flux/` | Open library: expression → patient-specific Human-GEM fluxes and ML-ready features |
| `src/geynius_research/` | Benchmark pipeline: features, nested CV, statistics, interpretability, flux validation, figures |
| `scripts/` | Data download and preparation, notebook builder, manuscript renderer |
| `notebooks/colab/` | Notebooks 01–06 that run the full study on Google Colab |
| `configs/` | Model grids, CV design and external-cohort mapping, fixed by the protocol |
| `docs/` | Protocol, methods, data, literature review, figure style, standards |
| `paper/` | Manuscript source, rendered text, numbers snapshot, references |

## Flux engine: `geynius_flux`

Python library (COBRApy + the open HiGHS solver) that turns expression profiles into patient-specific
Human-GEM fluxes. Methods, equations, medium and references: [`docs/methods/flux-engine.md`](docs/methods/flux-engine.md).

```bash
pip install -e .                                   # installs the `geynius-flux` command
geynius-flux fetch-model                           # Human-GEM v2.1.1, sha256-verified, into data/raw/models/
geynius-flux run --expr data/processed/tcga_tpm.parquet --method eflux --out data/features/tcga/flux.parquet
geynius-flux run --expr X.parquet --method eflux --null-seed 0 --out flux0_s0.parquet   # shuffled-GPR null
geynius-flux run --expr X.parquet --method pfba_noexpr --out flux_noexpr.parquet        # no-expression reference
geynius-flux run --expr X.parquet --method metabolic_expression --out met.parquet       # Human-GEM genes only
geynius-flux features --flux flux.parquet --out flux_features.parquet --level both      # reactions + subsystems
```

- Methods: `eflux` (E-Flux bounds + pFBA, primary), `pfba_noexpr`, `gimme`, `imat` (experimental, slow at scale).
- Every method is sample-wise, so fluxes cannot leak between CV folds.
- Parallel runner with checkpoints and resume; failed samples are kept as NaN rows with their solver status.

## Reproducing the study

All data are public (TCGA/CPTAC via GDC, METABRIC via cBioPortal, CCLE/DepMap via depmap.org). See
[`docs/RUN_ON_COLAB.md`](docs/RUN_ON_COLAB.md): notebooks 01–06 download the data, compute embeddings and fluxes,
run the cross-validation, external validation, learning curves and validation analyses, and write every table,
figure and `manuscript_numbers.json`. Fixed seeds throughout; figures are saved with their source data.

## Licence

MIT (see `LICENSE`). Third-party data and model weights keep their own licences.
