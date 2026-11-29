"""Timing benchmark for geynius_flux on Human-GEM (small, laptop-safe).

Runs each method on N expression profiles (default 20) in a fresh single-core
subprocess, records seconds per sample and peak resident memory, then runs the
batch runner in parallel to measure wall-clock throughput, and projects the
full-cohort runtimes.

Profiles: 20 real TCGA samples if ``$GEYNIUS_DATA/processed/tcga_tpm.parquet``
exists, otherwise synthetic TPM drawn per gene from a lognormal (seeded).

    python scripts/flux_benchmark.py                 # writes results/benchmarks/flux_timing.{json,md}
    python scripts/flux_benchmark.py --n 5 --imat-samples 0
"""

from __future__ import annotations

import argparse
import json
import os
import platform
import resource
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
DATA = Path(os.environ.get("GEYNIUS_DATA", ROOT / "data"))

#: Projected cohort sizes (samples).
COHORTS = {"TCGA": 10_000, "CPTAC": 1_500, "CCLE": 1_000, "METABRIC": 1_980}
#: Flux runs per sample in the study: E-Flux+pFBA once plus 5 shuffled-GPR nulls.
RUNS_PER_SAMPLE = 6


def _peak_rss_gb() -> float:
    r = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return r / 1e9 if sys.platform == "darwin" else r / 1e6  # bytes on macOS, KiB on Linux


def make_profiles(n: int, seed: int = 0) -> tuple[pd.DataFrame, str]:
    tcga = DATA / "processed" / "tcga_tpm.parquet"
    if tcga.exists():
        import pyarrow.parquet as pq

        pf = pq.ParquetFile(tcga)
        df = pf.read_row_group(0).to_pandas().iloc[:n]
        return df, f"real: first {len(df)} rows of tcga_tpm.parquet"
    genes = pd.read_csv(DATA / "raw/models/human-gem-v2.1.1/genes.tsv", sep="\t")["genes"].tolist()
    rng = np.random.default_rng(seed)
    # per-gene mean log-expression varies, per-sample noise on top (TPM-like heavy tail)
    mu = rng.normal(1.5, 1.8, len(genes))
    X = np.exp(mu + rng.normal(0, 0.8, (n, len(genes)))).astype(np.float32)
    df = pd.DataFrame(X, columns=genes, index=[f"SYN{i:03d}" for i in range(n)])
    return df, f"synthetic lognormal TPM, n={n}, seed={seed}"


def child(method: str, expr_path: str, n: int, time_limit: float | None, null_seed: int | None) -> None:
    """Single-core timing of one method (run in a subprocess for a clean RSS reading)."""
    from geynius_flux import FluxConfig, FluxEngine, load_model
    from geynius_flux.features import metabolic_expression

    expr = pd.read_parquet(expr_path).iloc[:n]
    t0 = time.perf_counter()
    model = load_model()
    t_load = time.perf_counter() - t0
    times, statuses, extra = [], [], []
    if method == "metabolic_expression":
        t = time.perf_counter()
        metabolic_expression(expr, model)
        per = (time.perf_counter() - t) / len(expr)
        times = [per] * len(expr)
        statuses = ["ok"] * len(expr)
        t_init = 0.0
    else:
        t = time.perf_counter()
        eng = FluxEngine(model, FluxConfig(method=method, time_limit=time_limit, null_seed=null_seed))
        t_init = time.perf_counter() - t
        R = eng.mapper.map(expr).to_numpy()
        for i in range(len(expr)):
            t = time.perf_counter()
            res = eng.solve_reaction_expression(R[i])
            times.append(time.perf_counter() - t)
            statuses.append(res.status)
            if method == "imat":
                extra.append({**getattr(eng.lp, "last_mip", {}), "objective": res.objective})
    print(json.dumps({
        "method": method + (f"_null{null_seed}" if null_seed is not None else ""),
        "n": len(times), "load_s": t_load, "init_s": t_init,
        "s_per_sample_mean": float(np.mean(times)), "s_per_sample_median": float(np.median(times)),
        "s_per_sample_max": float(np.max(times)), "statuses": {s: statuses.count(s) for s in set(statuses)},
        "peak_rss_gb": _peak_rss_gb(), "imat": extra,
    }))


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=20)
    ap.add_argument("--imat-samples", type=int, default=1)
    ap.add_argument("--imat-time-limit", type=float, default=300.0)
    ap.add_argument("--parallel-jobs", type=int, default=6)
    ap.add_argument("--parallel-n", type=int, default=60)
    ap.add_argument("--out", default=str(ROOT / "results" / "benchmarks"))
    ap.add_argument("--child", nargs=5, help=argparse.SUPPRESS)
    a = ap.parse_args()
    if a.child:
        m, p, n, tl, ns = a.child
        child(m, p, int(n), None if tl == "none" else float(tl), None if ns == "none" else int(ns))
        return

    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    expr, source = make_profiles(a.n)
    tmp = Path(tempfile.mkdtemp(prefix="flux_bench_"))
    expr_path = tmp / "expr.parquet"
    expr.to_parquet(expr_path)

    plan = [("metabolic_expression", a.n, "none", "none"), ("pfba_noexpr", 1, "none", "none"),
            ("eflux_pfba", a.n, "none", "none"), ("eflux_pfba", a.n, "none", "0"),
            ("gimme", a.n, "none", "none")]
    if a.imat_samples:
        plan.append(("imat", a.imat_samples, str(a.imat_time_limit), "none"))
    results = []
    for method, n, tl, ns in plan:
        print(f"[bench] {method} null={ns} n={n}", flush=True)
        cp = subprocess.run([sys.executable, __file__, "--child", method, str(expr_path), str(n), tl, ns],
                            capture_output=True, text=True, check=True)
        res = json.loads(cp.stdout.strip().splitlines()[-1])
        print("   ", {k: res[k] for k in ("s_per_sample_mean", "peak_rss_gb", "statuses")}, flush=True)
        results.append(res)

    # parallel throughput through the real batch runner. Fixed start-up (model load, worker
    # spawn, assembly; ~10-30 s per run) is negligible at cohort scale, so the projection uses the
    # per-sample solve time measured *inside* the loaded workers (which captures the slowdown from
    # shared memory bandwidth / thermal limits) rather than the wall time of a tiny run.
    from geynius_flux import FluxConfig
    from geynius_flux.runner import run_batch

    par_expr, _ = make_profiles(a.parallel_n)
    par_path = tmp / "expr_par.parquet"
    par_expr.to_parquet(par_path)
    t = time.perf_counter()
    summ = run_batch(par_path, tmp / "par" / "flux.parquet", FluxConfig(method="eflux_pfba"),
                     n_jobs=a.parallel_jobs, chunk_size=max(1, a.parallel_n // 3))
    wall = time.perf_counter() - t
    st = pd.read_parquet(summ.status_path)
    s_par = float(st["seconds"].mean())
    par = {"n_jobs": a.parallel_jobs, "n": len(par_expr), "wall_s": wall, "wall_s_per_sample": wall / len(par_expr),
           "solve_s_per_sample_in_workers": s_par}
    print("[bench] parallel", par, flush=True)

    eflux = next(r for r in results if r["method"] == "eflux_pfba")
    null = next(r for r in results if r["method"].startswith("eflux_pfba_null"))
    s1 = eflux["s_per_sample_mean"]
    s_null = null["s_per_sample_mean"]
    eff = min(1.0, s1 / s_par)
    total = sum(COHORTS.values())
    proj = {}
    for label, cores in [("1 core", 1), ("M1 laptop, 6 workers", 6), ("Colab CPU (2 vCPU)", 2),
                         ("Colab high-RAM CPU (8 vCPU)", 8)]:
        e = eff if cores > 1 else 1.0
        h_one = total * s1 / (cores * e) / 3600
        h_null = total * s_null / (cores * e) / 3600
        proj[label] = {"cores": cores, "parallel_efficiency": round(e, 2),
                       "hours_one_flux_run": round(h_one, 1),
                       "hours_flux_plus_5_nulls": round(h_one + (RUNS_PER_SAMPLE - 1) * h_null, 1)}
    report = {
        "date": time.strftime("%Y-%m-%d"), "machine": f"{platform.machine()} {platform.system()} "
        f"{platform.mac_ver()[0] or platform.release()}, {os.cpu_count()} cpus",
        "python": platform.python_version(), "profiles": source, "per_method": results,
        "parallel": par, "cohorts": COHORTS, "runs_per_sample": RUNS_PER_SAMPLE, "projection": proj,
    }
    (out / "flux_timing.json").write_text(json.dumps(report, indent=2))
    lines = ["# geynius_flux timing benchmark", "", f"- Date: {report['date']}", f"- Machine: {report['machine']}",
             f"- Profiles: {source}", "", "| Method | n | s/sample (mean) | s/sample (max) | peak RAM (GB) | status |",
             "|---|---|---|---|---|---|"]
    for r in results:
        lines.append(f"| {r['method']} | {r['n']} | {r['s_per_sample_mean']:.3f} | {r['s_per_sample_max']:.3f} | "
                     f"{r['peak_rss_gb']:.2f} | {r['statuses']} |")
    lines += ["", f"Parallel runner: {par['n_jobs']} workers on {par['n']} samples: {par['wall_s']:.0f} s wall incl. "
              f"start-up ({par['wall_s_per_sample']:.2f} s/sample); solve time inside loaded workers "
              f"{par['solve_s_per_sample_in_workers']:.2f} s/sample (parallel efficiency {eff:.2f}).", "",
              "Projection uses the E-Flux time for the real run and the null time for the 5 null runs; "
              "fixed start-up per run is ignored.", "",
              f"Projection for {total:,} samples ({', '.join(f'{k} {v:,}' for k, v in COHORTS.items())}):", "",
              "| Setting | parallel eff. | h, one E-Flux run | h, E-Flux + 5 nulls |", "|---|---|---|---|"]
    for k, v in proj.items():
        lines.append(f"| {k} | {v['parallel_efficiency']} | {v['hours_one_flux_run']} | {v['hours_flux_plus_5_nulls']} |")
    (out / "flux_timing.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
