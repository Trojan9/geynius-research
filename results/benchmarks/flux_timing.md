# geynius_flux timing benchmark

- Date: 2026-11-29
- Machine: arm64 Darwin 15.3.2, 8 cpus
- Profiles: real: first 20 rows of tcga_tpm.parquet

| Method | n | s/sample (mean) | s/sample (max) | peak RAM (GB) | status |
|---|---|---|---|---|---|
| metabolic_expression | 20 | 0.004 | 0.004 | 0.58 | {'ok': 20} |
| pfba_noexpr | 1 | 12.023 | 12.023 | 0.47 | {'optimal': 1} |
| eflux_pfba | 20 | 3.004 | 23.643 | 0.42 | {'optimal': 20} |
| eflux_pfba_null0 | 20 | 0.968 | 6.885 | 0.71 | {'optimal': 20} |
| gimme | 20 | 3.997 | 5.323 | 0.62 | {'optimal': 20} |

Parallel runner: 6 workers on 60 samples: 86 s wall incl. start-up (1.44 s/sample); solve time inside loaded workers 2.18 s/sample (parallel efficiency 1.00).

Projection uses the E-Flux time for the real run and the null time for the 5 null runs; fixed start-up per run is ignored.

Projection for 14,480 samples (TCGA 10,000, CPTAC 1,500, CCLE 1,000, METABRIC 1,980):

| Setting | parallel eff. | h, one E-Flux run | h, E-Flux + 5 nulls |
|---|---|---|---|
| 1 core | 1.0 | 12.1 | 31.6 |
| M1 laptop, 6 workers | 1.0 | 2.0 | 5.3 |
| Colab CPU (2 vCPU) | 1.0 | 6.0 | 15.8 |
| Colab high-RAM CPU (8 vCPU) | 1.0 | 1.5 | 3.9 |

## Notes (added by hand)

- This run was made while other jobs were using the laptop (load average about 9.6 on 8 cores), so timings are inflated
  and noisy. An earlier run on the same 20 TCGA samples, on a less loaded machine, measured 1.13 s/sample for eflux_pfba,
  0.59 s for the null, 4.69 s for gimme and 3.24 s for pfba_noexpr (a single solve that includes the first presolve).
  Peak RAM was 0.51 to 0.60 GB in both runs.
- iMAT (from the earlier run, `--imat-time-limit 300`): 1 real TCGA sample, 4,469 binaries, 150.1 s to reach the 0.1 %
  MIP gap (objective 3,374, bound 3,377, at most 3,920). On a synthetic profile no optimality was proven within 300 s.
  iMAT was not used for the production runs; see docs/methods/flux-engine.md, section 5.4.
- Conservative planning figures: 2.2 s/sample per core for eflux_pfba (the solve time inside 6 loaded workers) and
  1.0 s for the nulls. 14,480 samples x (1 + 5 null) runs comes to about 29 core-hours. Colab vCPUs are hyperthreads,
  typically 1.5 to 2 times slower than an M1 performance core.
