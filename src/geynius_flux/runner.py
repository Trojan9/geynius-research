"""Parallel, resumable cohort runner.

``run_batch`` turns a samples x genes expression matrix into a samples x reactions
float32 flux matrix plus a per-sample status table:

* the model is loaded once, the medium applied once, and the prepared model is
  pickled to a local temp file that every worker process loads (~1-3 s);
* samples are processed in fixed chunks (by position in the input); each finished
  chunk is written atomically (``.part`` then rename) to ``<out>.chunks/``, so a
  crash, a Colab disconnect or a Ctrl-C loses at most the chunk in progress, and
  re-running the same command resumes;
* a ``run.json`` in the chunk directory pins the configuration, the model checksum
  and the sample list. Resuming with a different configuration is refused (use
  ``overwrite=True`` to start again);
* a failed or infeasible sample is logged and stored with ``NaN`` fluxes and its
  solver status; it never stops the run.

Works the same on a laptop and on Google Colab with paths under
``/content/drive/MyDrive/...``.
"""

from __future__ import annotations

import hashlib
import json
import logging
import multiprocessing as mp
import os
import pickle
import tempfile
import time
import traceback
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq

from .features import metabolic_expression
from .gpr import GPRMapper, gene_label_permutation, harmonise_expression, normalise_gene_ids
from .medium import apply_medium
from .methods import FluxConfig, FluxEngine
from .model import DEFAULT_MODEL_DIR, load_model, sha256sum

log = logging.getLogger("geynius_flux")

STATUS_COLS = ["status", "objective", "seconds"]
#: Approximate resident memory of one Human-GEM worker (measured ~0.45 GB on M1).
WORKER_GB = 0.6


# ------------------------------------------------------------------ utilities
def default_n_jobs(worker_gb: float = WORKER_GB, reserve_gb: float = 1.5) -> int:
    """``os.cpu_count()``, capped so that the workers fit in physical memory."""
    cpus = os.cpu_count() or 1
    try:
        total_gb = os.sysconf("SC_PAGE_SIZE") * os.sysconf("SC_PHYS_PAGES") / 1e9
        by_mem = max(1, int((total_gb - reserve_gb) / worker_gb))
    except (ValueError, OSError, AttributeError):
        by_mem = cpus
    return max(1, min(cpus, by_mem))


def setup_logging(log_path: str | os.PathLike | None = None, level: int = logging.INFO) -> None:
    """Log to stderr and, optionally, to a file (e.g. on Google Drive)."""
    fmt = logging.Formatter("%(asctime)s %(levelname)s %(message)s", "%Y-%m-%d %H:%M:%S")
    log.setLevel(level)
    if not any(isinstance(h, logging.StreamHandler) and not isinstance(h, logging.FileHandler) for h in log.handlers):
        sh = logging.StreamHandler()
        sh.setFormatter(fmt)
        log.addHandler(sh)
    if log_path is not None:
        Path(log_path).parent.mkdir(parents=True, exist_ok=True)
        target = str(Path(log_path).resolve())
        if not any(isinstance(h, logging.FileHandler) and h.baseFilename == target for h in log.handlers):
            fh = logging.FileHandler(target)
            fh.setFormatter(fmt)
            log.addHandler(fh)


def read_expression(
    path: str | os.PathLike | pd.DataFrame,
    genes: list[str] | None = None,
    input_scale: str = "tpm",
    symbols: dict[str, str] | None = None,
) -> pd.DataFrame:
    """Read a samples x genes matrix and return linear-scale values for ``genes``.

    Parquet inputs are read column-selectively: only columns that match ``genes``
    (after stripping Ensembl versions, or via ``symbols`` = {symbol: gene_id}) are
    loaded, which keeps a 10k x 60k TCGA matrix to a few hundred MB.

    ``input_scale``: ``"tpm"`` (linear, used as is), ``"log2_tpm1"`` (``log2(TPM+1)``,
    back-transformed) or ``"log2"`` (e.g. microarray log2 intensity; ``2**x``).
    Duplicate gene columns are summed on the linear scale.
    """
    if isinstance(path, pd.DataFrame):
        df = path
    else:
        p = Path(path)
        if p.suffix == ".parquet":
            cols = pq.read_schema(p).names
            index_cols = _parquet_index_columns(p)
            if genes is not None:
                want = set(genes)
                syms = symbols or {}
                norm = normalise_gene_ids(cols)
                keep = [c for c, n in zip(cols, norm) if n in want or syms.get(c) in want]
                df = pd.read_parquet(p, columns=keep + [c for c in index_cols if c not in keep])
            else:
                df = pd.read_parquet(p)
        elif p.suffix in (".csv", ".tsv", ".txt", ".gz"):
            sep = "\t" if ".tsv" in p.name or ".txt" in p.name else ","
            df = pd.read_csv(p, sep=sep, index_col=0)
        else:
            raise ValueError(f"unsupported expression file: {p}")
    df = df.copy()
    df.index = df.index.astype(str)
    df.columns = [str(c) for c in df.columns]
    vals = df.astype(np.float64)
    if input_scale == "log2_tpm1":
        vals = np.exp2(vals) - 1.0
    elif input_scale == "log2":
        vals = np.exp2(vals)
    elif input_scale != "tpm":
        raise ValueError("input_scale must be 'tpm', 'log2_tpm1' or 'log2'")
    return vals.clip(lower=0)


def _parquet_index_columns(path: Path) -> list[str]:
    meta = pq.read_schema(path).metadata or {}
    try:
        pandas_meta = json.loads(meta[b"pandas"])
        return [c for c in pandas_meta.get("index_columns", []) if isinstance(c, str)]
    except (KeyError, ValueError):
        return []


def _write_parquet_atomic(df: pd.DataFrame, path: Path) -> None:
    tmp = path.with_name(path.name + ".part")
    table = pa.Table.from_pandas(df, preserve_index=True)
    pq.write_table(table, tmp, compression="zstd")
    os.replace(tmp, path)


def _chunk_ok(path: Path) -> bool:
    try:
        pq.read_metadata(path)
        return True
    except Exception:  # noqa: BLE001 (any unreadable/partial file means redo)
        return False


def _hash_list(items) -> str:
    h = hashlib.sha256()
    for s in items:
        h.update(str(s).encode())
        h.update(b"\0")
    return h.hexdigest()


# ------------------------------------------------------------------ worker side
_ENGINE: FluxEngine | None = None


def _init_worker(model_pickle: str, config: dict, threads: int) -> None:
    global _ENGINE
    with open(model_pickle, "rb") as fh:
        model = pickle.load(fh)
    _ENGINE = FluxEngine(model, FluxConfig(**config), threads=threads, prepared=True)


def _solve_one(task: tuple[str, np.ndarray]) -> tuple[str, str, float, float, np.ndarray | None]:
    sid, vec = task
    t0 = time.perf_counter()
    try:
        res = _ENGINE.solve_reaction_expression(vec)
        flux = None if res.fluxes is None else res.fluxes.astype(np.float32)
        return sid, res.status, float(res.objective), time.perf_counter() - t0, flux
    except Exception as exc:  # noqa: BLE001 (never crash the batch on one sample)
        msg = f"error: {type(exc).__name__}: {exc}"
        logging.getLogger("geynius_flux").debug(traceback.format_exc())
        return sid, msg[:200], float("nan"), time.perf_counter() - t0, None


# ------------------------------------------------------------------ public API
@dataclass
class RunSummary:
    out: Path
    status_path: Path
    n_samples: int
    n_optimal: int
    n_failed: int
    seconds: float


def _status_path(out: Path) -> Path:
    return out.with_name(out.stem + ".status.parquet")


def run_batch(
    expr: str | os.PathLike | pd.DataFrame,
    out: str | os.PathLike,
    config: FluxConfig | None = None,
    model_path: str | os.PathLike | None = None,
    n_jobs: int | None = None,
    chunk_size: int = 100,
    input_scale: str = "tpm",
    gene_id: str = "auto",
    overwrite: bool = False,
    log_path: str | os.PathLike | None = None,
    max_samples: int | None = None,
    keep_chunks: bool = True,
    model=None,
) -> RunSummary:
    """Compute context-specific fluxes for every sample and write parquet outputs.

    Parameters
    ----------
    expr:
        Expression parquet/CSV/TSV (samples x genes) or a DataFrame.
    out:
        Output parquet: samples x reactions float32 fluxes (index = sample ID). A
        sibling ``<stem>.status.parquet`` holds ``status``, ``objective`` (biomass
        optimum for pFBA, inconsistency score for GIMME, satisfied reactions for
        iMAT) and ``seconds`` per sample.
    config:
        :class:`FluxConfig` (method, medium, null seed, method parameters).
    model_path:
        Model file; default the pinned Human-GEM SBML (see :func:`load_model`).
    n_jobs:
        Worker processes; default :func:`default_n_jobs` (``os.cpu_count()`` capped by RAM).
    chunk_size:
        Samples per checkpoint chunk.
    input_scale, gene_id:
        See :func:`read_expression` and :func:`harmonise_expression`.
    overwrite:
        Discard existing chunks instead of resuming.
    log_path:
        Optional log file.
    max_samples:
        Only process the first ``max_samples`` samples (smoke tests).
    model:
        Optional already-loaded COBRApy model (takes precedence over ``model_path``).
    """
    config = config or FluxConfig()
    setup_logging(log_path)
    out = Path(out)
    out.parent.mkdir(parents=True, exist_ok=True)
    chunk_dir = out.with_name(out.stem + ".chunks")
    t_start = time.time()

    model_id = None
    if model is None:
        model = load_model(model_path)
        mp_path = Path(model_path) if model_path else DEFAULT_MODEL_DIR / "Human-GEM.xml"
        if mp_path.suffix in (".xml", ".yml", ".json") and mp_path.exists():
            model_id = sha256sum(mp_path)
    if model_id is None:
        model_id = f"{model.id}:{len(model.reactions)}r:{len(model.genes)}g"
    prepared = model.copy()
    if config.medium is not None:
        apply_medium(prepared, config.medium)
    genes = sorted(g.id for g in prepared.genes)
    symbols = {g.name: g.id for g in prepared.genes if g.name}

    X = read_expression(expr, genes=genes, input_scale=input_scale, symbols=symbols)
    if max_samples is not None:
        X = X.iloc[:max_samples]
    X = harmonise_expression(X, prepared, gene_id=gene_id).reindex(columns=genes)
    n_found = int(X.notna().any(axis=0).sum())
    log.info("expression: %d samples, %d/%d model genes found", len(X), n_found, len(genes))
    if X.index.duplicated().any():
        raise ValueError("duplicate sample IDs in expression matrix")

    perm = gene_label_permutation(len(genes), config.null_seed) if config.null_seed is not None else None
    mapper = GPRMapper(prepared, or_rule=config.or_rule, gene_permutation=perm)

    run_meta = {
        "geynius_flux_version": _version(),
        "config": config.to_dict(),
        "model": model_id,
        "n_reactions": len(prepared.reactions),
        "samples_sha256": _hash_list(X.index),
        "n_samples": len(X),
        "chunk_size": chunk_size,
        "input_scale": input_scale,
    }
    meta_path = chunk_dir / "run.json"
    if chunk_dir.exists() and overwrite:
        for f in chunk_dir.glob("*"):
            f.unlink()
    chunk_dir.mkdir(parents=True, exist_ok=True)
    if meta_path.exists():
        old = json.loads(meta_path.read_text())
        keys = ("config", "model", "samples_sha256", "chunk_size", "input_scale", "n_reactions")
        if any(old.get(k) != run_meta[k] for k in keys):
            raise RuntimeError(
                f"{chunk_dir} holds a run with a different configuration or sample list; "
                "use overwrite=True (CLI: --overwrite) or a new --out path"
            )
    else:
        meta_path.write_text(json.dumps(run_meta, indent=2))

    n = len(X)
    n_chunks = (n + chunk_size - 1) // chunk_size
    chunk_paths = [chunk_dir / f"chunk_{k:05d}.parquet" for k in range(n_chunks)]
    todo = [k for k in range(n_chunks) if not (chunk_paths[k].exists() and _chunk_ok(chunk_paths[k]))]
    log.info("%s: %d chunks of %d (%d to do)%s", config.method, n_chunks, chunk_size, len(todo),
             f", null_seed={config.null_seed}" if config.null_seed is not None else "")

    if todo:
        n_jobs = n_jobs or default_n_jobs()
        n_left = sum(min(chunk_size, n - j * chunk_size) for j in todo)
        n_jobs = max(1, min(n_jobs, n_left))
        fd, model_pickle = tempfile.mkstemp(prefix="geynius_flux_model_", suffix=".pkl")
        with os.fdopen(fd, "wb") as fh:
            pickle.dump(prepared, fh, protocol=pickle.HIGHEST_PROTOCOL)
        cfg = config.to_dict()
        if config.method == "pfba_noexpr":
            n_jobs = 1  # one generic solve, broadcast to every sample
        ctx = mp.get_context("spawn")
        done_samples = 0
        t_loop = time.time()
        pool = None
        try:
            if n_jobs > 1:
                pool = ctx.Pool(n_jobs, initializer=_init_worker, initargs=(model_pickle, cfg, 1),
                                maxtasksperchild=1000)
            else:
                _init_worker(model_pickle, cfg, 1)
            for k in todo:
                sub = X.iloc[k * chunk_size:(k + 1) * chunk_size]
                R = mapper.map(sub).to_numpy(dtype=np.float32)
                tasks = list(zip(sub.index, R))
                if pool is not None:
                    results = list(pool.imap_unordered(_solve_one, tasks, chunksize=1))
                else:
                    results = [_solve_one(t) for t in tasks]
                _write_chunk(results, sub.index, mapper.reactions, chunk_paths[k])
                done_samples += len(sub)
                bad = [(r[0], r[1]) for r in results if r[4] is None]
                for sid, st in bad:
                    log.warning("sample %s: %s", sid, st)
                rate = (time.time() - t_loop) / done_samples
                remaining = sum(min(chunk_size, n - j * chunk_size) for j in todo[todo.index(k) + 1:])
                log.info("chunk %d/%d done (%d failed); %.2f s/sample wall; ETA %.1f min",
                         k + 1, n_chunks, len(bad), rate, remaining * rate / 60)
        finally:
            if pool is not None:
                pool.terminate()
                pool.join()
            os.unlink(model_pickle)

    summary = assemble(chunk_dir, out, n_chunks)
    if not keep_chunks:
        for f in chunk_dir.glob("*"):
            f.unlink()
        chunk_dir.rmdir()
    summary.seconds = time.time() - t_start
    log.info("wrote %s (%d samples, %d optimal, %d failed) in %.1f min", out, summary.n_samples,
             summary.n_optimal, summary.n_failed, summary.seconds / 60)
    return summary


def _write_chunk(results, order, reactions, path: Path) -> None:
    by_id = {r[0]: r for r in results}
    F = np.full((len(order), len(reactions)), np.nan, dtype=np.float32)
    status, obj, secs = [], [], []
    for i, sid in enumerate(order):
        _, st, ob, sc, fl = by_id[sid]
        if fl is not None:
            F[i] = fl
        status.append(st)
        obj.append(ob)
        secs.append(sc)
    df = pd.DataFrame(F, index=pd.Index(list(order), name="sample_id"), columns=reactions)
    df["__status"] = status
    df["__objective"] = np.asarray(obj, dtype=np.float64)
    df["__seconds"] = np.asarray(secs, dtype=np.float64)
    _write_parquet_atomic(df, path)


def assemble(chunk_dir: str | os.PathLike, out: str | os.PathLike, n_chunks: int | None = None) -> RunSummary:
    """Concatenate chunk files into the final flux and status parquet files."""
    chunk_dir, out = Path(chunk_dir), Path(out)
    paths = sorted(chunk_dir.glob("chunk_*.parquet"))
    if n_chunks is not None and len(paths) != n_chunks:
        raise RuntimeError(f"expected {n_chunks} chunks, found {len(paths)} in {chunk_dir}")
    frames = [pd.read_parquet(p) for p in paths]
    df = pd.concat(frames, axis=0)
    st = df[["__status", "__objective", "__seconds"]].copy()
    st.columns = STATUS_COLS
    flux = df.drop(columns=["__status", "__objective", "__seconds"]).astype(np.float32)
    flux.index = flux.index.astype(str)
    flux.index.name = st.index.name = "sample_id"
    _write_parquet_atomic(flux, out)
    sp = _status_path(out)
    _write_parquet_atomic(st, sp)
    n_opt = int((st["status"] == "optimal").sum())
    n_failed = int(flux.isna().all(axis=1).sum())
    return RunSummary(out, sp, len(flux), n_opt, n_failed, 0.0)


def run_metabolic_expression(
    expr: str | os.PathLike | pd.DataFrame,
    out: str | os.PathLike,
    model_path: str | os.PathLike | None = None,
    input_scale: str = "tpm",
    gene_id: str = "auto",
    log1p: bool = True,
    model=None,
) -> Path:
    """Write the metabolic-gene expression control (samples x Human-GEM genes, float32)."""
    model = model if model is not None else load_model(model_path)
    genes = sorted(g.id for g in model.genes)
    symbols = {g.name: g.id for g in model.genes if g.name}
    X = read_expression(expr, genes=genes, input_scale=input_scale, symbols=symbols)
    F = metabolic_expression(X, model, log1p=log1p, gene_id=gene_id)
    F.index = F.index.astype(str)
    F.index.name = "sample_id"
    out = Path(out)
    out.parent.mkdir(parents=True, exist_ok=True)
    _write_parquet_atomic(F, out)
    return out


def _version() -> str:
    from . import __version__

    return __version__
