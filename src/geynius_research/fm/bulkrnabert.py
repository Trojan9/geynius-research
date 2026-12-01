"""BulkRNABert in PyTorch, loading the official JAX/Haiku checkpoints.

Architecture (Gelard et al., PMLR 259, 2025; instadeepai/multiomics-open-research, Apache-2.0):
token = expression bin (64 bins) embedding + projected gene-identity embedding (19,062 genes, 200
-> 256), then 4 pre-LayerNorm transformer blocks (8 heads x 32, FFN 512, exact GELU, LayerNorm
eps 1e-5, no positional encoding), then a linear LM head. The sample embedding used by the
authors (and by Song et al. 2026) is the mean over all gene tokens of the layer-4 output.

Why a port rather than `transformers` + `trust_remote_code`:
* The official PyTorch port materialises the full 19,062 x 19,062 attention matrix
  (8 heads x 363 M floats = 11.6 GB per sample per layer in fp32), which does not fit a free
  Colab T4. Here attention uses `torch.nn.functional.scaled_dot_product_attention`, which is
  mathematically identical but memory-efficient.
* It lets us load the GTEx+ENCODE checkpoint (not trained on TCGA), which exists only as JAX
  parameters. Loading uses plain numpy; `jax` is not required (a tiny unpickling shim handles
  checkpoints that were saved as jax arrays).

Numerical equivalence with the JAX reference is checked by scripts/fm/embed_local.py
(`--check-jax`) on a reduced-length model built from the real parameters.
"""
from __future__ import annotations

import json
import sys
import types
from pathlib import Path

import numpy as np

try:  # torch is optional for the rest of the package
    import torch
    import torch.nn as nn
    import torch.nn.functional as F
except ImportError:  # pragma: no cover
    torch = None
    nn = None


# ------------------------------------------------------------------------------------------
# Preprocessing (exactly as BinnedOmicTokenizer + preprocess_omic in the official code)
# ------------------------------------------------------------------------------------------
def tokenize(tpm: np.ndarray, normalization_factor: float, n_bins: int = 64) -> np.ndarray:
    """Linear TPM (samples x 19,062 genes, official gene order) -> int64 bin ids.

    x = log10(1 + TPM) / normalization_factor; ids = digitize(x, linspace(0, 1, n_bins));
    ids clipped to [0, n_bins-1]; ids[x == 0] = 0.
    """
    x = np.log10(1.0 + np.asarray(tpm, dtype=np.float64))
    x = x / normalization_factor
    edges = np.linspace(0.0, 1.0, n_bins)
    ids = np.digitize(x, edges).astype(np.int64)
    ids = np.clip(ids, 0, n_bins - 1)
    ids[x == 0.0] = 0
    return ids


def align_to_vocab(df, gene_ids: list[str]):
    """Reorder columns of a samples x Ensembl-ID frame to the model gene list.

    Genes absent from the input are filled with TPM 0, as in the official preprocessing
    (preprocess_tcga_rna_seq_dataset). Returns (array float32, coverage dict).
    """
    cols = df.columns.astype(str).str.replace(r"\.\d+$", "", regex=True)
    if not cols.is_unique:
        raise ValueError("Duplicate Ensembl IDs after removing version suffixes")
    pos = cols.get_indexer(gene_ids)
    present = pos >= 0
    out = np.zeros((len(df), len(gene_ids)), dtype=np.float32)
    vals = df.to_numpy(dtype=np.float32, copy=False)
    out[:, present] = vals[:, pos[present]]
    nan = np.isnan(out)
    n_nan = int(nan.sum())
    if n_nan:
        out[nan] = 0.0
    if (out < 0).any():
        raise ValueError("BulkRNABert expects non-negative linear TPM")
    cov = {"model_genes": len(gene_ids), "matched_genes": int(present.sum()),
           "coverage_pct": round(100.0 * present.mean(), 3), "nan_values_set_to_zero": n_nan}
    return out, cov


# ------------------------------------------------------------------------------------------
# Checkpoint loading (no jax needed)
# ------------------------------------------------------------------------------------------
def _install_jax_unpickle_shim() -> None:
    """Allow joblib to unpickle jax arrays as numpy arrays when jax is not installed."""
    try:
        import jax  # noqa: F401
        return
    except ImportError:
        pass

    def _reconstruct_array(fun, args, arr_state, aval_state=None):
        arr = fun(*args)
        arr.__setstate__(arr_state)
        return arr

    for name in ("jax", "jax._src", "jax._src.array"):
        sys.modules.setdefault(name, types.ModuleType(name))
    sys.modules["jax._src.array"]._reconstruct_array = _reconstruct_array


def jax_params_to_state_dict(params: dict, prefix: str = "bulk_bert") -> dict:
    """Map Haiku parameter names to the PyTorch module below (Linear weights transposed)."""
    def a(x):
        return torch.as_tensor(np.array(x, dtype=np.float32))

    p = prefix
    sd = {
        "expression_embedding.weight": a(params[f"{p}/~/expression_embedding"]["embeddings"]),
        "gene_embedding.weight": a(params[f"{p}/~/gene_embedding"]["embeddings"]),
        "fc_gene_embedding.weight": a(params[f"{p}/~/linear"]["w"]).T,
        "fc_gene_embedding.bias": a(params[f"{p}/~/linear"]["b"]),
        "lm_head.weight": a(params[f"{p}/~/simple_lm_head/~/lm_final_fc"]["w"]).T,
        "lm_head.bias": a(params[f"{p}/~/simple_lm_head/~/lm_final_fc"]["b"]),
    }
    i = 0
    while f"{p}/self_attention_block_{i}/~/fc1" in params:
        b, t = f"{p}/self_attention_block_{i}/~/", f"layers.{i}."
        for jn, tn in [("fc1", "fc1"), ("fc2", "fc2"), ("self_attention/query", "w_q"),
                       ("self_attention/key", "w_k"), ("self_attention/value", "w_v"),
                       ("self_attention/mha_output", "w_o")]:
            sd[t + tn + ".weight"] = a(params[b + jn]["w"]).T
            sd[t + tn + ".bias"] = a(params[b + jn]["b"])
        for jn, tn in [("self_attention_layer_norm", "ln_attn"), ("final_layer_norm", "ln_mlp")]:
            sd[t + tn + ".weight"] = a(params[b + jn]["scale"])
            sd[t + tn + ".bias"] = a(params[b + jn]["offset"])
        i += 1
    return {k: v.contiguous() for k, v in sd.items()}


def _numpy_reconstruct_array(fun, args, arr_state, aval_state=None):
    """Rebuild a pickled jax Array as a plain numpy array (ignores the jax abstract-value state)."""
    arr = fun(*args)
    arr.__setstate__(arr_state)
    return arr


def load_jax_params(path: str | Path) -> dict:
    """Load the Haiku params pickle as numpy arrays.

    The checkpoint was pickled with an older jax whose ShapedArray took `named_shape`; current jax
    (e.g. on Colab) rejects it on unpickle. We never need jax arrays here, so jax's reconstructor is
    swapped for a numpy one during the load (and restored after), whether or not jax is installed."""
    import joblib
    _install_jax_unpickle_shim()
    mod = sys.modules.get("jax._src.array")
    if mod is None:
        try:
            import jax._src.array as mod  # noqa: F401
        except ImportError:
            mod = None
    original = getattr(mod, "_reconstruct_array", None) if mod is not None else None
    if mod is not None:
        mod._reconstruct_array = _numpy_reconstruct_array
    try:
        return joblib.load(path)
    finally:
        if mod is not None and original is not None:
            mod._reconstruct_array = original


# ------------------------------------------------------------------------------------------
# Model
# ------------------------------------------------------------------------------------------
if nn is not None:

    class _Block(nn.Module):
        def __init__(self, dim: int, heads: int, key_size: int, ffn: int, eps: float = 1e-5):
            super().__init__()
            self.heads, self.key_size = heads, key_size
            self.ln_attn = nn.LayerNorm(dim, eps=eps)
            self.ln_mlp = nn.LayerNorm(dim, eps=eps)
            self.w_q = nn.Linear(dim, heads * key_size)
            self.w_k = nn.Linear(dim, heads * key_size)
            self.w_v = nn.Linear(dim, heads * key_size)
            self.w_o = nn.Linear(heads * key_size, dim)
            self.fc1 = nn.Linear(dim, ffn)
            self.fc2 = nn.Linear(ffn, dim)

        def forward(self, x):
            b, n, _ = x.shape
            h = self.ln_attn(x)
            q = self.w_q(h).view(b, n, self.heads, self.key_size).transpose(1, 2)
            k = self.w_k(h).view(b, n, self.heads, self.key_size).transpose(1, 2)
            v = self.w_v(h).view(b, n, self.heads, self.key_size).transpose(1, 2)
            # Scale 1/sqrt(key_size) is SDPA's default, as in the reference implementation.
            att = F.scaled_dot_product_attention(q, k, v)
            att = att.transpose(1, 2).reshape(b, n, self.heads * self.key_size)
            x = x + self.w_o(att)
            x = x + self.fc2(F.gelu(self.fc1(self.ln_mlp(x)), approximate="none"))
            return x

    class BulkRNABert(nn.Module):
        def __init__(self, n_genes=19062, n_bins=64, dim=256, gene_dim=200, heads=8,
                     key_size=32, ffn=512, layers=4):
            super().__init__()
            self.n_genes = n_genes
            self.expression_embedding = nn.Embedding(n_bins, dim)
            self.gene_embedding = nn.Embedding(n_genes, gene_dim)
            self.fc_gene_embedding = nn.Linear(gene_dim, dim)
            self.layers = nn.ModuleList([_Block(dim, heads, key_size, ffn) for _ in range(layers)])
            self.lm_head = nn.Linear(dim, n_bins)

        @classmethod
        def from_config(cls, cfg: dict) -> "BulkRNABert":
            if not cfg.get("use_gene_embedding", True) or not cfg.get("project_gene_embedding", True):
                raise ValueError("Only the released configuration (projected gene embedding) is supported")
            return cls(n_genes=cfg["n_genes"], n_bins=cfg["n_expressions_bins"],
                       dim=cfg["embed_dim"], gene_dim=cfg["init_gene_embed_dim"],
                       heads=cfg["num_attention_heads"],
                       key_size=cfg.get("key_size") or cfg["embed_dim"] // cfg["num_attention_heads"],
                       ffn=cfg["ffn_embed_dim"], layers=cfg["num_layers"])

        def forward(self, ids, return_layers=(4,)):
            if ids.shape[1] != self.n_genes:
                raise ValueError(f"expected {self.n_genes} gene tokens, got {ids.shape[1]}")
            genes = self.fc_gene_embedding(self.gene_embedding.weight)
            x = self.expression_embedding(ids) + genes.unsqueeze(0)
            out = {}
            for i, layer in enumerate(self.layers, start=1):
                x = layer(x)
                if i in return_layers:
                    out[f"embeddings_{i}"] = x
            out["last"] = x
            return out


def load_model(model_dir: str | Path, device: str = "cpu"):
    """Build BulkRNABert from <model_dir>/{config.json, params.joblib}. Returns (model, cfg, genes)."""
    model_dir = Path(model_dir)
    cfg = json.loads((model_dir / "config.json").read_text())
    genes = [g.strip() for g in (model_dir / "common_gene_id.txt").read_text().split() if g.strip()]
    if len(genes) != cfg["n_genes"]:
        raise ValueError("gene list length does not match config")
    model = BulkRNABert.from_config(cfg)
    sd = jax_params_to_state_dict(load_jax_params(model_dir / "params.joblib"))
    model.load_state_dict(sd, strict=True)
    return model.eval().to(device), cfg, genes


def embed(model, ids: np.ndarray, device, precision: str = "fp32", layer: int = 4) -> dict:
    """Mean over gene tokens of the chosen layer (authors' readout). Returns {"mean": array}."""
    x = torch.as_tensor(ids, dtype=torch.long, device=device)
    ctx = (torch.autocast(device_type=device.type, dtype=torch.float16)
           if precision == "fp16" else torch.autocast(device_type=device.type, enabled=False))
    with torch.inference_mode(), ctx:
        h = model(x, return_layers=(layer,))[f"embeddings_{layer}"]
    return {"mean": h.float().mean(dim=1).cpu().numpy()}
