"""geynius_flux: expression -> Human-GEM context fluxes -> ML-ready features.

Open Python library (COBRApy + HiGHS) used as the code artifact of the Geynius
Research study comparing foundation-model embeddings with patient-specific
metabolic fluxes for cancer prognosis. See ``docs/methods/flux-engine.md``.
"""

from .features import FluxFeaturizer, metabolic_expression, subsystem_map
from .gpr import GPRMapper, gene_label_permutation, harmonise_expression
from .medium import HAMS_MEDIUM, apply_medium
from .methods import METHODS, FluxConfig, FluxEngine, eflux_scale, gimme_penalty, imat_sets
from .model import HUMAN_GEM_BIOMASS, fetch_human_gem, load_model, verify_human_gem

__version__ = "0.1.0"

__all__ = [
    "FluxConfig", "FluxEngine", "FluxFeaturizer", "GPRMapper", "HAMS_MEDIUM", "HUMAN_GEM_BIOMASS",
    "METHODS", "apply_medium", "eflux_scale", "fetch_human_gem", "gene_label_permutation",
    "gimme_penalty", "harmonise_expression", "imat_sets", "load_model", "metabolic_expression",
    "subsystem_map", "verify_human_gem",
]
