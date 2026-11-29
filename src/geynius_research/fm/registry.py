"""Pinned specifications of the foundation models used in arm E.

Every file the pipeline downloads is pinned to an immutable revision and a sha256, so a run
can be reproduced byte for byte. See docs/methods/foundation-models.md for the rationale.
"""
from __future__ import annotations

from dataclasses import dataclass, field

# --------------------------------------------------------------------------------------------
# BulkRNABert (Gelard et al., PMLR 259, 2025). Apache-2.0. Official JAX/Haiku checkpoints live
# in the InstaDeep GitHub repository; we load them into our PyTorch port (bulkrnabert.py).
# NOTE: the Hugging Face `model.safetensors` (InstaDeepAI/BulkRNABert) is a *different* set of
# weights from the JAX `bulk_rna_bert_tcga` checkpoint (66 vs 64 expression bins, all tensors
# differ; checked 2026-11-29), so we deliberately use the GitHub JAX checkpoints, which are the
# ones described in the paper and which include the TCGA-free GTEx+ENCODE model.
# --------------------------------------------------------------------------------------------
MOR_REPO = "instadeepai/multiomics-open-research"
MOR_COMMIT = "bfdc2ab8d7692aa6fba0f7879b4886a73ec6c700"
_MOR_RAW = f"https://github.com/{MOR_REPO}/raw/{MOR_COMMIT}"

# --------------------------------------------------------------------------------------------
# BulkFormer (Kang et al., Cell Systems 2026). MIT. Official package + Google Drive weights.
# --------------------------------------------------------------------------------------------
BULKFORMER_REPO = "KangBoming/BulkFormer"
BULKFORMER_COMMIT = "cec8b90587691341f44e9ac6b46ce18c82c60bcd"  # 2026-11-06, package v2.0.1


@dataclass(frozen=True)
class ModelSpec:
    name: str                      # used in output file names
    family: str                    # "bulkrnabert" | "bulkformer_atlas"
    role: str                      # "primary" | "secondary" | "reference"
    licence: str
    pretraining_data: str
    tcga_in_pretraining: bool
    embed_dim: int
    outputs: tuple[str, ...]       # embedding types written ("cls", "mean")
    files: dict = field(default_factory=dict)   # filename -> {url, sha256, bytes}
    extra: dict = field(default_factory=dict)


GENE_LIST_SHA = "ce44c2b58a3577878f43aa00fa4d940a090d678bd007f1dbd27ecb58c63d7ec5"


def _bulkrnabert(name, ckpt, sha, nbytes, cfg_sha, norm_factor, role, data, tcga):
    return ModelSpec(
        name=name, family="bulkrnabert", role=role, licence="Apache-2.0",
        pretraining_data=data, tcga_in_pretraining=tcga, embed_dim=256, outputs=("mean",),
        files={
            "params.joblib": {"url": f"{_MOR_RAW}/checkpoints/{ckpt}/params.joblib",
                              "sha256": sha, "bytes": nbytes},
            "config.json": {"url": f"{_MOR_RAW}/checkpoints/{ckpt}/config.json",
                            "sha256": cfg_sha, "bytes": 549},
            "common_gene_id.txt": {"url": f"{_MOR_RAW}/data/bulkrnabert/common_gene_id.txt",
                                   "sha256": GENE_LIST_SHA, "bytes": 304992},
        },
        extra={"checkpoint": ckpt, "source_repo": MOR_REPO, "source_commit": MOR_COMMIT,
               "n_genes": 19062, "n_bins": 64, "normalization_factor": norm_factor,
               "embedding_layer": 4, "preprocessing": "log10(1+TPM) / normalization_factor, "
               "64 equal-width bins on [0,1] (np.digitize), TPM==0 -> bin 0; missing genes -> TPM 0"},
    )


MODELS: dict[str, ModelSpec] = {
    "bulkformer_atlas": ModelSpec(
        name="bulkformer_atlas", family="bulkformer_atlas", role="primary", licence="MIT",
        pretraining_data="1,028,046 ARCHS4 human bulk RNA-seq profiles (GEO/SRA); no TCGA",
        tcga_in_pretraining=False, embed_dim=1024, outputs=("cls", "mean"),
        files={  # sha256 values come from the package manifest (src/bulkformer/manifests/atlas.json)
            "model.pt": {"sha256": "7ea977cbbe2c62bef16b0e073a881ed5b7e834b037cd4f27b50742aa2313daeb",
                         "bytes": 969530454},
        },
        extra={"checkpoint_id": "atlas-infonce-epoch10-update320000",
               "source_repo": BULKFORMER_REPO, "source_commit": BULKFORMER_COMMIT,
               "panel_size": 4096, "input_scale": "tpm (model receives log2(TPM+1))",
               "readout": "native CLS before projection head (official); mean of gene tokens (ours)"},
    ),
    "bulkrnabert_gtex_encode": _bulkrnabert(
        "bulkrnabert_gtex_encode", "bulk_rna_bert_gtex_encode",
        "dc5ef813371982881ff970bc284af37c512cdf79889bc2bc3c968f6977a362ef", 24026771,
        "aa7264c437980ab832b697f1b04ca453da17719480bcc2cc1102e275a7adb2b1", 5.873553674586928, "secondary", "GTEx + ENCODE bulk RNA-seq; no TCGA", False),
    "bulkrnabert_tcga": _bulkrnabert(
        "bulkrnabert_tcga", "bulk_rna_bert_tcga",
        "f78ccef073dbd69bbd2bde64eb63ea47c304f05aa7fd9f11fd26e6d5b2b4b2a2", 24026535,
        "a351d713c57caa5b8e3657af749209bac97c717a93c2f2b69b16febf91933bf8", 5.547176906585117, "reference", "TCGA bulk RNA-seq (label-free MLM; overlaps our "
        "development cohort)", True),
}


def get(name: str) -> ModelSpec:
    if name not in MODELS:
        raise KeyError(f"Unknown model {name!r}; choose from {sorted(MODELS)}")
    return MODELS[name]
