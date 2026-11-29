"""Local CPU/MPS smoke test of the FM embedding pipeline (same code path as the Colab notebook).

    python scripts/fm/embed_local.py --workdir /tmp/fm-smoke                       # BulkRNABert x2
    python scripts/fm/embed_local.py --workdir /tmp/fm-smoke --models bulkformer_atlas
    python scripts/fm/embed_local.py --workdir /tmp/fm-smoke --check-jax <multiomics-open-research>

What it does
1. Writes 8 synthetic samples (seeded log-normal TPM with 20% zeros, Ensembl IDs = the
   BulkRNABert gene list) as <workdir>/geynius-research/inputs/tcga_tpm.parquet.
2. Runs runner.run_one for each model with chunk_size 4 (2 chunks), then deletes one chunk and
   re-runs to check that resuming reproduces a byte-identical output parquet.
3. Publishes to <workdir>/geynius-research/data/features/tcga/{emb,emb2}.parquet.
4. --check-jax: compares our PyTorch BulkRNABert with the official JAX/Haiku implementation on a
   512-gene truncation of the real checkpoints (needs jax, dm-haiku, jmp, pydantic<2 and a
   checkout of instadeepai/multiomics-open-research).

Weights: BulkRNABert checkpoints are 24 MB each. BulkFormer-Atlas is ~970 MB (downloaded only if
requested with --models bulkformer_atlas; needs `pip install --no-deps git+https://github.com/
KangBoming/BulkFormer@<commit>` and gdown).
"""
from __future__ import annotations

import argparse
import json
import logging
import os
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

from geynius_research.fm import inputs as I  # noqa: E402
from geynius_research.fm import registry, runner  # noqa: E402

log = logging.getLogger("embed_local")


def synthetic(genes: list[str], n: int, seed: int = 0) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    x = rng.lognormal(mean=0.5, sigma=2.0, size=(n, len(genes))).astype(np.float32)
    x[rng.random(x.shape) < 0.2] = 0.0
    return pd.DataFrame(x, index=pd.Index([f"SYN-{i:03d}" for i in range(n)], name="sample"),
                        columns=genes)


def check_jax(official_repo: Path, models_dir: Path, n_genes: int = 512) -> dict:
    import jax
    import jax.numpy as jnp
    import haiku as hk
    import torch
    sys.path.insert(0, str(official_repo))
    from multiomics_open_research.bulk_rna_bert.config import BulkRNABertConfig
    from multiomics_open_research.bulk_rna_bert.model import build_bulk_rna_bert_forward_fn
    from multiomics_open_research.common.tokenizer import BinnedOmicTokenizer
    from geynius_research.fm import bulkrnabert as B

    res = {}
    for name in ["bulkrnabert_gtex_encode", "bulkrnabert_tcga"]:
        d = models_dir / name
        cfg = json.loads((d / "config.json").read_text())
        p = B.load_jax_params(d / "params.joblib")
        p = {k: {kk: np.array(vv) for kk, vv in v.items()} for k, v in p.items()}
        p["bulk_bert/~/gene_embedding"]["embeddings"] = p["bulk_bert/~/gene_embedding"]["embeddings"][:n_genes]
        c = dict(cfg, n_genes=n_genes, embeddings_layers_to_save=(4,), use_gradient_checkpointing=False)
        fwd = hk.transform(build_bulk_rna_bert_forward_fn(BulkRNABertConfig(**c), model_name="bulk_bert"))
        rng = np.random.default_rng(1)
        tpm = rng.lognormal(1.0, 2.0, size=(4, n_genes))
        tpm[rng.random(tpm.shape) < 0.2] = 0
        tok = BinnedOmicTokenizer(n_expressions_bins=64, use_max_normalization=True,
                                  normalization_factor=cfg["normalization_factor"],
                                  prepend_cls_token=False)
        ref_ids = np.asarray(tok.batch_tokenize(np.log10(tpm + 1)))
        ids = B.tokenize(tpm, cfg["normalization_factor"])
        j = np.asarray(fwd.apply(p, jax.random.PRNGKey(0), jnp.asarray(ids, jnp.int32))["embeddings_4"])
        m = B.BulkRNABert.from_config(dict(cfg, n_genes=n_genes))
        m.load_state_dict(B.jax_params_to_state_dict(p), strict=True)
        with torch.inference_mode():
            t = m.eval()(torch.as_tensor(ids))["embeddings_4"].numpy()
        res[name] = {"tokenizer_identical": bool(np.array_equal(ref_ids, ids)),
                     "max_abs_diff": float(np.abs(t - j).max()),
                     "rel_l2": float(np.linalg.norm(t - j) / np.linalg.norm(j))}
        log.info("JAX check %s: %s", name, res[name])
    return res


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
    ap.add_argument("--workdir", required=True, type=Path)
    ap.add_argument("--models", nargs="+", default=["bulkrnabert_gtex_encode", "bulkrnabert_tcga"])
    ap.add_argument("--n-samples", type=int, default=8)
    ap.add_argument("--device", default="auto")
    ap.add_argument("--check-jax", type=Path, default=None)
    a = ap.parse_args()

    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(name)s: %(message)s")
    os.environ["GEYNIUS_DRIVE"] = str(a.workdir)
    root = I.project_root()
    os.environ["GEYNIUS_DATA"] = str(root / "data")
    outputs, models_dir = root / "outputs", a.workdir / "models"
    runner.seed_everything(0)
    device = runner.pick_device(a.device)
    log.info("device %s", device)

    # gene list for the synthetic input = BulkRNABert vocabulary (protein-coding Ensembl IDs)
    spec = registry.get("bulkrnabert_gtex_encode")
    gl = runner._download(spec.files["common_gene_id.txt"]["url"],
                          models_dir / spec.name / "common_gene_id.txt",
                          spec.files["common_gene_id.txt"]["sha256"])
    genes = gl.read_text().split()
    df = synthetic(genes, a.n_samples)
    inp = root / "inputs" / "tcga_tpm.parquet"
    inp.parent.mkdir(parents=True, exist_ok=True)
    df.to_parquet(inp)
    paths = {"tcga": inp}
    fp = I.fingerprint(inp)
    frame, notes = I.load_for_embedding("tcga", paths)

    report = {"device": str(device), "models": {}}
    for name in a.models:
        t0 = time.time()
        ad = runner.make_adapter(name, device, models_dir)
        ad.setup()
        if ad.spec.family == "bulkformer_atlas":
            runner.build_or_load_atlas_panel(ad, {"tcga": (frame, notes)}, outputs)
        out = runner.run_one(ad, "tcga", frame, notes, fp, outputs, chunk_size=4, restart=True)
        sha1 = I.sha256(out)
        # simulate a disconnect: drop the last chunk and resume
        chunks = sorted((outputs / "_chunks" / f"{name}_tcga").glob("chunk_*.npz"))
        chunks[-1].unlink()
        out2 = runner.run_one(ad, "tcga", frame, notes, fp, outputs, chunk_size=4)
        emb = pd.read_parquet(out2)
        report["models"][name] = {
            "shape": list(emb.shape), "finite": bool(np.isfinite(emb.to_numpy()).all()),
            "resume_identical": sha1 == I.sha256(out2),
            "seconds_total": round(time.time() - t0, 1),
            "seconds_per_sample": json.loads(out2.with_suffix(".manifest.json").read_text())[
                "seconds_per_sample"]}
        log.info("%s: %s", name, report["models"][name])
        del ad
    pub = {k: v for k, v in runner.PUBLISH_DEFAULT.items() if v[0] in a.models}
    if pub:
        report["published"] = runner.publish_features(outputs, ["tcga"], pub)
    if a.check_jax:
        report["jax_check"] = check_jax(a.check_jax, models_dir)
    I.save_json(report, a.workdir / "smoke_report.json")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
