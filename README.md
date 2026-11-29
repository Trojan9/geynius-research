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

## Rules
- **Figures**: we always use `geynius_research.plotting`. One palette, Arial, sized to Nature's 89 / 183 mm column widths,
  exported as vector PDF + SVG plus a 600 dpi TIFF/PNG. Every plot we produce is kept in `results/figures/` along with the data behind it.
- **Reproducibility**: we use public data with accession IDs, pinned environments, fixed seeds and a script for every number in the paper.
- **Decisions**: if a decision needs the founder (topic, authorship, target journal, spending money) we raise a GitHub issue labelled `needs-founder`.

## Status
Phase 0: standards, lab alignment, house style, topic shortlist. **Waiting for the founder to choose a topic.**
