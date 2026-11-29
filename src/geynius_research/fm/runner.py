"""Chunked, resumable FM embedding extraction with a run manifest.

Layout under <outputs> (normally $GEYNIUS_DRIVE/geynius-research/outputs):
  embeddings_<model>_<dataset>.parquet      index = sample ID; columns <readout>_<0000..>
  embeddings_<model>_<dataset>.manifest.json  provenance of that file
  run_manifest.json                          all manifests, keyed "<model>/<dataset>"
  bulkformer_atlas_panel.json                the shared Atlas input panel
  _chunks/<model>_<dataset>/chunk_00000.npz  per-chunk checkpoints (resume after disconnects)
  _chunks/<model>_<dataset>/state.json       fingerprint of the run the chunks belong to

A chunk is written atomically (temp file, then rename) only after it is complete, so a
disconnect can lose at most one chunk of work. On restart, finished chunks are skipped. If the
fingerprint (model weights, input sha256, precision, panel, preprocessing) differs from the one
stored with existing chunks, the run stops instead of silently mixing results.
"""
from __future__ import annotations

import hashlib
import json
import logging
import os
import platform
import shutil
import tempfile
import time
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import pandas as pd

from . import inputs as I
from .registry import ModelSpec, get

log = logging.getLogger(__name__)


# ------------------------------------------------------------------------------------------
# Utilities
# ------------------------------------------------------------------------------------------
def seed_everything(seed: int = 0) -> None:
    import random
    os.environ.setdefault("CUBLAS_WORKSPACE_CONFIG", ":4096:8")
    os.environ["PYTHONHASHSEED"] = str(seed)
    random.seed(seed)
    np.random.seed(seed)
    try:
        import torch
        torch.manual_seed(seed)
        if torch.cuda.is_available():
            torch.cuda.manual_seed_all(seed)
        torch.backends.cudnn.benchmark = False
        torch.backends.cudnn.deterministic = True
        torch.backends.cuda.matmul.allow_tf32 = False
        torch.backends.cudnn.allow_tf32 = False
        torch.use_deterministic_algorithms(True, warn_only=True)
    except ImportError:
        pass


def pick_device(prefer: str = "auto"):
    import torch
    if prefer != "auto":
        return torch.device(prefer)
    if torch.cuda.is_available():
        return torch.device("cuda")
    if getattr(torch.backends, "mps", None) and torch.backends.mps.is_available():
        return torch.device("mps")
    return torch.device("cpu")


def environment_info() -> dict:
    info = {"python": platform.python_version(), "platform": platform.platform()}
    pkgs = {}
    for name in ["torch", "numpy", "pandas", "pyarrow", "scikit-learn", "bulkformer", "joblib",
                 "gdown", "decoupler", "transformers"]:
        try:
            from importlib.metadata import version
            pkgs[name] = version(name)
        except Exception:
            pass
    info["packages"] = pkgs
    try:
        import torch
        info["cuda_available"] = torch.cuda.is_available()
        if torch.cuda.is_available():
            p = torch.cuda.get_device_properties(0)
            info["gpu"] = {"name": p.name, "memory_gb": round(p.total_memory / 1e9, 1),
                           "capability": f"{p.major}.{p.minor}", "cuda": torch.version.cuda}
        elif torch.backends.mps.is_available():
            info["gpu"] = {"name": "Apple MPS"}
    except ImportError:
        pass
    return info


def _hash_obj(obj) -> str:
    return hashlib.sha256(json.dumps(obj, sort_keys=True, default=str).encode()).hexdigest()[:16]


def _atomic_copy(src: Path, dst: Path) -> None:
    dst.parent.mkdir(parents=True, exist_ok=True)
    tmp = dst.with_name(dst.name + ".partial")
    shutil.copyfile(src, tmp)
    os.replace(tmp, dst)


def _download(url: str, dest: Path, sha: str | None) -> Path:
    import urllib.request
    if dest.exists() and (sha is None or I.sha256(dest) == sha):
        return dest
    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp = dest.with_name(dest.name + ".partial")
    req = urllib.request.Request(url, headers={"User-Agent": "geynius-research/0.1"})
    with urllib.request.urlopen(req, timeout=300) as r, open(tmp, "wb") as fh:
        shutil.copyfileobj(r, fh, 1 << 20)
    got = I.sha256(tmp)
    if sha is not None and got != sha:
        tmp.unlink()
        raise RuntimeError(f"sha256 mismatch for {url}: {got} != {sha}")
    os.replace(tmp, dest)
    return dest


# ------------------------------------------------------------------------------------------
# Model adapters: setup() -> prepare(df) -> embed(x)
# ------------------------------------------------------------------------------------------
@dataclass
class Adapter:
    spec: ModelSpec
    device: object
    models_dir: Path                  # fast local disk
    cache_dir: Path | None = None     # Drive copy of downloaded weights
    info: dict = field(default_factory=dict)

    def default_batch(self, precision: str) -> int:
        raise NotImplementedError


class BulkRNABertAdapter(Adapter):
    def setup(self):
        from . import bulkrnabert as B
        d = self.models_dir / self.spec.name
        for fname, meta in self.spec.files.items():
            dest = d / fname
            cached = self.cache_dir / self.spec.name / fname if self.cache_dir else None
            if not dest.exists() and cached is not None and cached.exists():
                _atomic_copy(cached, dest)
            _download(meta["url"], dest, meta.get("sha256"))
            if cached is not None and not cached.exists():
                _atomic_copy(dest, cached)
        self.model, self.cfg, self.genes = B.load_model(d, device=self.device)
        if abs(self.cfg["normalization_factor"] - self.spec.extra["normalization_factor"]) > 1e-12:
            raise ValueError("normalisation factor in config differs from the registry")
        self.info = {"weights": {f: {"sha256": I.sha256(d / f), "bytes": (d / f).stat().st_size}
                                 for f in self.spec.files},
                     "config": self.cfg, "n_model_genes": len(self.genes)}

    def prepare(self, df):
        from . import bulkrnabert as B
        tpm, cov = B.align_to_vocab(df, self.genes)
        return B.tokenize(tpm, self.cfg["normalization_factor"], self.cfg["n_expressions_bins"]), cov

    def embed(self, x, precision):
        from . import bulkrnabert as B
        return B.embed(self.model, x, self.device, precision, self.spec.extra["embedding_layer"])

    def default_batch(self, precision):
        return 4 if self.device.type == "cuda" else 1

    def fingerprint(self):
        return {"weights": self.info["weights"]}


class AtlasAdapter(Adapter):
    panel: np.ndarray | None = None

    def setup(self):
        from . import atlas as A
        d = A.ensure_weights(self.models_dir / self.spec.name,
                             self.cache_dir / self.spec.name if self.cache_dir else None)
        self.model, self.vocab, self.norm_vocab, manifest = A.load(d, str(self.device))
        ck = manifest["checkpoint"]
        cid = ck.get("checkpoint_id") if isinstance(ck, dict) else ck
        if cid != self.spec.extra["checkpoint_id"]:
            raise ValueError(f"unexpected Atlas checkpoint {cid}")
        self.info = {"weights": {"model.pt": {"sha256": manifest["files"]["model.pt"]["sha256"],
                                              "bytes": manifest["files"]["model.pt"]["bytes"]}},
                     "bundle_manifest": manifest, "n_model_genes": int(len(self.vocab))}

    def prepare(self, df):
        from . import atlas as A
        x, cov = A.prepare(df, self.vocab, self.norm_vocab)
        c = {"model_genes": int(x.shape[1]),
             "matched_genes": int(cov["observed_genes"].max()),
             "coverage_pct": round(100 * float(cov["observed_genes"].max()) / x.shape[1], 3),
             "missing_fraction_median": float(cov["missing_fraction"].median())}
        return x, c

    def embed(self, x, precision):
        from . import atlas as A
        if self.panel is None:
            raise RuntimeError("panel not set")
        return A.embed(self.model, x, self.panel, self.device, precision)

    def default_batch(self, precision):
        if self.device.type != "cuda":
            return 1
        return 16 if precision in ("fp16", "bf16") else 8

    def fingerprint(self):
        return {"weights": self.info["weights"], "panel_sha": _hash_obj(self.panel.tolist())}


def make_adapter(name, device, models_dir, cache_dir=None) -> Adapter:
    spec = get(name)
    cls = AtlasAdapter if spec.family == "bulkformer_atlas" else BulkRNABertAdapter
    return cls(spec=spec, device=device, models_dir=Path(models_dir),
               cache_dir=Path(cache_dir) if cache_dir else None)


# ------------------------------------------------------------------------------------------
# Atlas panel (shared across datasets)
# ------------------------------------------------------------------------------------------
def build_or_load_atlas_panel(adapter: AtlasAdapter, frames: dict, outputs: Path,
                              variance_source: str = "tcga", chunk: int = 512) -> dict:
    from . import atlas as A
    path = outputs / "bulkformer_atlas_panel.json"
    if path.exists():
        rec = json.loads(path.read_text())
        adapter.panel = np.asarray(rec["indices"], dtype=np.int64)
        log.info("Loaded Atlas panel (%d genes) from %s", len(adapter.panel), path)
        return rec
    if variance_source not in frames:
        raise ValueError(f"the panel variance source '{variance_source}' must be embedded too")
    size = adapter.spec.extra["panel_size"]
    acc = A.PanelAccumulator(len(adapter.vocab))
    for name, (df, _notes) in frames.items():
        for s in range(0, len(df), chunk):
            x, _ = adapter.prepare(df.iloc[s:s + chunk])
            (acc.add_variance if name == variance_source else acc.observe)(x)
    idx = acc.select(size)
    rec = {"indices": idx.tolist(),
           "ensembl_ids": adapter.vocab["ensembl_gene"].iloc[idx].tolist(),
           "rule": "bulkformer.select_variable_genes (top variance of log2(TPM+1), stable ties, "
                   "vocabulary order), streamed",
           "variance_source": variance_source, "observed_in_all_of": sorted(frames),
           "n_variance_samples": int(acc.n), "panel_size": size,
           "n_genes_observed_everywhere": int(acc.observed.sum())}
    I.save_json(rec, path)
    adapter.panel = idx
    log.info("Built Atlas panel: %d genes (observed everywhere: %d)", len(idx),
             rec["n_genes_observed_everywhere"])
    return rec


# ------------------------------------------------------------------------------------------
# Precision choice
# ------------------------------------------------------------------------------------------
def choose_precision(adapter: Adapter, x_probe: np.ndarray, requested: str = "auto",
                     min_cos: float = 0.999, max_rel: float = 0.01) -> tuple[str, dict]:
    """fp32 unless a half-precision mode reproduces fp32 on a probe batch (cosine >= 0.999 and
    relative L2 <= 1%), in which case use it for speed. bf16 only on GPUs with native support."""
    import torch
    if requested != "auto":
        return requested, {"requested": requested}
    dev = adapter.device
    if dev.type != "cuda":
        return "fp32", {"reason": "not CUDA"}
    cand = "bf16" if torch.cuda.get_device_capability()[0] >= 8 else "fp16"
    ref = adapter.embed(x_probe, "fp32")
    try:
        test = adapter.embed(x_probe, cand)
    except Exception as e:  # noqa: BLE001
        return "fp32", {"candidate": cand, "error": repr(e)}
    report = {"candidate": cand}
    ok = True
    for k in ref:
        a, b = ref[k], test[k]
        if not np.isfinite(b).all():
            ok = False
            report[k] = "non-finite"
            continue
        cos = (a * b).sum(1) / (np.linalg.norm(a, axis=1) * np.linalg.norm(b, axis=1))
        rel = float(np.linalg.norm(a - b) / np.linalg.norm(a))
        report[k] = {"min_cosine": float(cos.min()), "rel_l2": rel}
        ok &= bool(cos.min() >= min_cos and rel <= max_rel)
    return (cand if ok else "fp32"), report


# ------------------------------------------------------------------------------------------
# Main loop
# ------------------------------------------------------------------------------------------
def run_one(adapter: Adapter, dataset: str, df: pd.DataFrame, notes: dict, input_fp: dict,
            outputs: Path, *, chunk_size: int = 256, batch_size: int | None = None,
            precision: str = "auto", seed: int = 0, extra_manifest: dict | None = None,
            heartbeat=None, restart: bool = False) -> Path:
    name = adapter.spec.name
    out_path = outputs / f"embeddings_{name}_{dataset}.parquet"
    chunk_dir = outputs / "_chunks" / f"{name}_{dataset}"
    state_path = chunk_dir / "state.json"
    n = len(df)
    n_chunks = (n + chunk_size - 1) // chunk_size
    samples = df.index.astype(str).tolist()

    state = json.loads(state_path.read_text()) if state_path.exists() else None
    if restart and chunk_dir.exists():
        shutil.rmtree(chunk_dir)
        state = None
    if state is None:
        # one precision per model, shared by all datasets (decided on the first dataset)
        pfile = outputs / "_chunks" / f"{name}_precision.json"
        if precision == "auto" and pfile.exists():
            rec = json.loads(pfile.read_text())
            prec, prec_report = rec["precision"], rec["report"]
        else:
            x_probe, _ = adapter.prepare(df.iloc[: min(8, n)])
            prec, prec_report = choose_precision(adapter, x_probe, precision)
            if precision == "auto":
                I.save_json({"precision": prec, "report": prec_report,
                             "gpu": environment_info().get("gpu")}, pfile)
        state = {"precision": prec, "precision_check": prec_report,
                 "chunk_size": chunk_size, "batch_size": batch_size or adapter.default_batch(prec),
                 "n_samples": n, "samples_sha": _hash_obj(samples),
                 "fingerprint": {"model": name, "input_sha256": input_fp["sha256"],
                                 "notes": notes, **adapter.fingerprint()},
                 "chunk_seconds": {}, "coverage": None, "created": time.strftime("%F %T")}
        I.save_json(state, state_path)
    else:
        want = {"model": name, "input_sha256": input_fp["sha256"], "notes": notes,
                **adapter.fingerprint()}
        if _hash_obj(want) != _hash_obj(state["fingerprint"]) or state["n_samples"] != n \
                or state["samples_sha"] != _hash_obj(samples) or state["chunk_size"] != chunk_size:
            raise RuntimeError(
                f"Existing checkpoints in {chunk_dir} belong to a different run (input file, "
                "weights, panel or settings changed). Re-run with RESTART=True to start over.")
        log.info("Resuming %s/%s: %d/%d chunks already done", name, dataset,
                 len(list(chunk_dir.glob("chunk_*.npz"))), n_chunks)
    prec, bs = state["precision"], state["batch_size"]
    log.info("%s on %s: %d samples, %d chunks of %d, batch %d, precision %s",
             name, dataset, n, n_chunks, chunk_size, bs, prec)

    for c in range(n_chunks):
        f = chunk_dir / f"chunk_{c:05d}.npz"
        if f.exists():
            continue
        t0 = time.time()
        sub = df.iloc[c * chunk_size:(c + 1) * chunk_size]
        x, cov = adapter.prepare(sub)
        if state["coverage"] is None:
            state["coverage"] = cov
        parts: dict[str, list] = {}
        for s in range(0, len(x), bs):
            for k, v in adapter.embed(x[s:s + bs], prec).items():
                if not np.isfinite(v).all():
                    raise FloatingPointError(f"non-finite embedding in chunk {c}")
                parts.setdefault(k, []).append(v.astype(np.float32))
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td) / f.name
            np.savez(tmp, sample_ids=np.asarray(sub.index.astype(str).tolist(), dtype=str),
                     **{k: np.concatenate(v) for k, v in parts.items()})
            _atomic_copy(tmp, f)
        dt = time.time() - t0
        state["chunk_seconds"][str(c)] = round(dt, 2)
        I.save_json(state, state_path)
        done = len(state["chunk_seconds"])
        rate = sum(state["chunk_seconds"].values()) / max(1, done)
        eta = rate * (n_chunks - done) / 60
        log.info("  chunk %d/%d done in %.1fs (%.2f s/sample); ETA %.1f min",
                 c + 1, n_chunks, dt, dt / len(sub), eta)
        if heartbeat:
            heartbeat({"model": name, "dataset": dataset, "chunks_done": done,
                       "chunks_total": n_chunks, "eta_min": round(eta, 1)})

    # assemble
    ids, blocks = [], {}
    for c in range(n_chunks):
        z = np.load(chunk_dir / f"chunk_{c:05d}.npz", allow_pickle=False)
        ids += z["sample_ids"].tolist()
        for k in z.files:
            if k != "sample_ids":
                blocks.setdefault(k, []).append(z[k])
    if ids != samples:
        raise RuntimeError("sample order in checkpoints does not match the input")
    cols = {}
    for k in adapter.spec.outputs:
        arr = np.concatenate(blocks[k])
        for j in range(arr.shape[1]):
            cols[f"{k}_{j:04d}"] = arr[:, j]
    emb = pd.DataFrame(cols, index=pd.Index(ids, name="sample_id"))
    with tempfile.TemporaryDirectory() as td:
        tmp = Path(td) / out_path.name
        emb.to_parquet(tmp, compression="zstd")
        out_sha = I.sha256(tmp)
        _atomic_copy(tmp, out_path)

    spec = adapter.spec
    manifest = {
        "model": spec.name, "family": spec.family, "role": spec.role, "licence": spec.licence,
        "pretraining_data": spec.pretraining_data, "tcga_in_pretraining": spec.tcga_in_pretraining,
        "source": {k: v for k, v in spec.extra.items()},
        "weights": adapter.info.get("weights"),
        "dataset": dataset, "input": input_fp, "input_notes": notes,
        "gene_coverage": state["coverage"],
        "readouts": list(spec.outputs), "embed_dim": spec.embed_dim,
        "output": {"path": str(out_path), "sha256": out_sha, "shape": list(emb.shape)},
        "precision": prec, "precision_check": state["precision_check"],
        "batch_size": bs, "chunk_size": chunk_size, "seed": seed,
        "runtime_seconds_total": round(sum(state["chunk_seconds"].values()), 1),
        "seconds_per_sample": round(sum(state["chunk_seconds"].values()) / n, 4),
        "environment": environment_info(), "finished": time.strftime("%F %T"),
        **(extra_manifest or {}),
    }
    if spec.family == "bulkformer_atlas":
        manifest["panel_sha"] = adapter.fingerprint()["panel_sha"]
    I.save_json(manifest, out_path.with_suffix(".manifest.json"))
    run_path = outputs / "run_manifest.json"
    allm = json.loads(run_path.read_text()) if run_path.exists() else {}
    allm[f"{spec.name}/{dataset}"] = manifest
    I.save_json(allm, run_path)
    log.info("Wrote %s %s (sha256 %s)", out_path, emb.shape, out_sha[:12])
    return out_path


# ------------------------------------------------------------------------------------------
# Publish to the evaluation data contract
# ------------------------------------------------------------------------------------------
#: slot -> (model, readout). emb = primary FM, emb2 = secondary FM (protocol §4, arm E).
PUBLISH_DEFAULT = {"emb": ("bulkformer_atlas", "cls"), "emb2": ("bulkrnabert_gtex_encode", "mean")}


def data_root() -> Path:
    d = os.environ.get("GEYNIUS_DATA")
    if d:
        return Path(d).expanduser()
    return I.project_root() / "data"


def publish_features(outputs: Path, datasets, publish: dict | None = None,
                     data: Path | None = None) -> dict:
    """Write $GEYNIUS_DATA/features/<dataset>/<slot>.parquet (index sample_id as str, float32
    columns <readout>_<0000..>) plus <slot>.json provenance, from the outputs/ embedding files."""
    publish = publish or PUBLISH_DEFAULT
    data = data or data_root()
    written = {}
    for slot, (model, readout) in publish.items():
        for d in datasets:
            src = outputs / f"embeddings_{model}_{d}.parquet"
            if not src.exists():
                log.warning("publish: %s missing, %s/%s not written", src.name, d, slot)
                continue
            emb = pd.read_parquet(src)
            cols = [c for c in emb.columns if c.startswith(f"{readout}_")]
            if not cols:
                raise ValueError(f"{src.name} has no '{readout}' columns")
            out = emb[cols].astype(np.float32)
            out.index = out.index.astype(str)
            out.index.name = "sample_id"
            dest = data / "features" / d / f"{slot}.parquet"
            with tempfile.TemporaryDirectory() as td:
                tmp = Path(td) / dest.name
                out.to_parquet(tmp, compression="zstd")
                sha = I.sha256(tmp)
                _atomic_copy(tmp, dest)
            man = json.loads(src.with_suffix(".manifest.json").read_text())
            I.save_json({"slot": slot, "model": model, "readout": readout, "dataset": d,
                         "shape": list(out.shape), "sha256": sha,
                         "source_file": src.name, "source_sha256": man["output"]["sha256"],
                         "input_sha256": man["input"]["sha256"], "precision": man["precision"],
                         "weights": man["weights"], "git_commit": man.get("git_commit")},
                        dest.with_suffix(".json"))
            written[f"{d}/{slot}"] = str(dest)
            log.info("published %s -> %s %s", src.name, dest, out.shape)
    return written
