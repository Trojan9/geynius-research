"""Command-line interface: ``geynius-flux``.

Examples::

    geynius-flux fetch-model
    geynius-flux run --expr data/processed/tcga_tpm.parquet --method eflux --out data/features/tcga_eflux.parquet
    geynius-flux run --expr X.parquet --method eflux --null-seed 1 --out X_null1.parquet
    geynius-flux run --expr X.parquet --method metabolic_expression --out X_metexpr.parquet
    geynius-flux features --flux X_eflux.parquet --out X_subsystems.parquet --level subsystem
"""

from __future__ import annotations

import argparse
import json
import sys

ALIASES = {"eflux": "eflux_pfba", "eflux_pfba": "eflux_pfba", "gimme": "gimme", "imat": "imat",
           "pfba_noexpr": "pfba_noexpr",
           "metabolic_expression": "metabolic_expression", "metexpr": "metabolic_expression"}


def _parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(prog="geynius-flux", description=__doc__.split("\n")[0])
    sub = p.add_subparsers(dest="cmd", required=True)

    f = sub.add_parser("fetch-model", help="download and verify the pinned Human-GEM release")
    f.add_argument("--dest", default=None, help="model directory (default: data/raw/models/human-gem-v2.1.1)")

    r = sub.add_parser("run", help="compute per-sample fluxes or the expression control")
    r.add_argument("--expr", required=True, help="samples x genes parquet/csv/tsv")
    r.add_argument("--out", required=True, help="output parquet (samples x reactions)")
    r.add_argument("--method", default="eflux", choices=sorted(ALIASES))
    r.add_argument("--model", default=None, help="model file (default: pinned Human-GEM SBML)")
    r.add_argument("--medium", default="hams", help="named medium, or 'none' to keep model bounds")
    r.add_argument("--null-seed", type=int, default=None, help="shuffled-GPR null network seed")
    r.add_argument("--or-rule", default="max", choices=["max", "sum"])
    r.add_argument("--input-scale", default="tpm", choices=["tpm", "log2_tpm1", "log2"])
    r.add_argument("--gene-id", default="auto", choices=["auto", "id", "symbol"])
    r.add_argument("--n-jobs", type=int, default=None, help="worker processes (default: cpu count, RAM-capped)")
    r.add_argument("--chunk-size", type=int, default=100)
    r.add_argument("--max-samples", type=int, default=None)
    r.add_argument("--time-limit", type=float, default=None, help="seconds per solve (iMAT)")
    r.add_argument("--param", action="append", default=[], metavar="KEY=VALUE",
                   help="extra FluxConfig field, e.g. --param eflux_quantile=1.0 (repeatable)")
    r.add_argument("--log", default=None, help="log file")
    r.add_argument("--overwrite", action="store_true", help="discard checkpoints instead of resuming")

    ft = sub.add_parser("features", help="post-process a flux matrix (blocked/zero-variance, subsystems)")
    ft.add_argument("--flux", required=True)
    ft.add_argument("--out", required=True)
    ft.add_argument("--level", default="both", choices=["reaction", "subsystem", "both"])
    ft.add_argument("--model", default=None)
    ft.add_argument("--how", default="sum_abs", choices=["sum_abs", "mean_abs", "sum"])
    return p


def _coerce(v: str):
    for cast in (int, float):
        try:
            return cast(v)
        except ValueError:
            pass
    return {"true": True, "false": False, "none": None}.get(v.lower(), v)


def main(argv: list[str] | None = None) -> int:
    args = _parser().parse_args(argv)
    if args.cmd == "fetch-model":
        from .model import DEFAULT_MODEL_DIR, fetch_human_gem, verify_human_gem

        d = fetch_human_gem(args.dest or DEFAULT_MODEL_DIR)
        print(json.dumps(verify_human_gem(d), indent=2))
        return 0

    if args.cmd == "run":
        method = ALIASES[args.method]
        if method == "metabolic_expression":
            from .runner import run_metabolic_expression

            out = run_metabolic_expression(args.expr, args.out, args.model, args.input_scale, args.gene_id)
            print(out)
            return 0
        from .methods import FluxConfig
        from .runner import run_batch

        extra = dict(kv.split("=", 1) for kv in args.param)
        cfg = FluxConfig(
            method=method,
            medium=None if args.medium.lower() == "none" else args.medium,
            or_rule=args.or_rule,
            null_seed=args.null_seed,
            time_limit=args.time_limit,
            **{k: _coerce(v) for k, v in extra.items()},
        )
        s = run_batch(args.expr, args.out, cfg, model_path=args.model, n_jobs=args.n_jobs,
                      chunk_size=args.chunk_size, input_scale=args.input_scale, gene_id=args.gene_id,
                      overwrite=args.overwrite, log_path=args.log, max_samples=args.max_samples)
        print(json.dumps({"out": str(s.out), "status": str(s.status_path), "n_samples": s.n_samples,
                          "n_optimal": s.n_optimal, "n_failed": s.n_failed}, indent=2))
        return 0 if s.n_failed < s.n_samples else 1

    if args.cmd == "features":
        import pandas as pd

        from .features import FluxFeaturizer, subsystem_map
        from .model import load_model
        from .runner import _write_parquet_atomic

        X = pd.read_parquet(args.flux)
        subs = subsystem_map(load_model(args.model)) if args.level != "reaction" else None
        F = FluxFeaturizer(level=args.level, subsystems=subs, how=args.how).fit_transform(X)
        print("note: columns were filtered on ALL rows; for ML, fit FluxFeaturizer on the training fold only",
              file=sys.stderr)
        _write_parquet_atomic(F, __import__("pathlib").Path(args.out))
        print(args.out)
        return 0
    return 2


if __name__ == "__main__":
    sys.exit(main())
