"""Context methods: one expression profile in, one flux vector out.

Every method here is **sample-wise**: the bounds, thresholds and penalties for a
sample are computed from that sample's own expression values (and the fixed model),
never from statistics across samples. Running a method on a training set and a test
set separately therefore gives exactly the same per-sample output as running it on
both together, so the fluxes cannot leak information between CV folds.

Methods
-------
``eflux_pfba``
    E-Flux bound scaling (Colijn et al. 2009) followed by parsimonious FBA
    maximising the Human-GEM generic biomass (Lewis et al. 2010).
``pfba_noexpr``
    Same medium, biomass objective and pFBA as ``eflux_pfba`` but with **no
    expression constraints**: one generic flux vector, identical for every sample
    (the "no expression data" reference of Machado & Herrgard 2014). Needs a single
    solve per model; the runner broadcasts it to all samples.
``gimme``
    GIMME (Becker & Palsson 2008): minimise flux through reactions expressed below
    a sample-wise percentile threshold while keeping biomass at >= a fraction of its
    medium-only optimum; ties broken parsimoniously.
``imat``
    iMAT (Shlomi et al. 2008) MILP with sample-wise high/low percentile thresholds.
    Experimental: see ``docs/methods/flux-engine.md`` for runtimes.

The metabolic-expression control (no network) lives in :mod:`geynius_flux.features`,
and the shuffled-GPR null network is obtained by passing ``null_seed`` (which
permutes gene labels inside the GPR rules) to :class:`FluxEngine`.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass, field

import cobra
import numpy as np

from .gpr import GPRMapper, gene_label_permutation
from .lp import HighsFluxLP, LPResult
from .medium import apply_medium
from .model import biomass_reaction

METHODS = ("eflux_pfba", "pfba_noexpr", "gimme", "imat")


@dataclass
class FluxConfig:
    """All parameters of a flux run (stored with every checkpoint for provenance).

    Attributes
    ----------
    method: one of :data:`METHODS`.
    medium: named medium (``"hams"``) or ``None`` to keep the model's own bounds.
    or_rule: GPR OR operator, ``"max"`` or ``"sum"`` (AND is always ``min``).
    null_seed: if set, gene labels in the GPR rules are randomly permuted with this
        seed (degree-preserving shuffled-GPR null network).
    eflux_transform: ``"linear"`` (E-Flux original) or ``"log1p"`` (``log2(1+TPM)``).
    eflux_quantile: within-sample quantile of reaction expression used as the
        normaliser (values above it are capped at 1). ``1.0`` = sample maximum.
    eflux_floor: minimum scaling factor (``0`` lets unexpressed reactions close).
    pfba_fraction: biomass fraction kept in the pFBA second stage.
    gimme_percentile: sample-wise percentile of reaction expression used as the
        GIMME threshold.
    gimme_fraction: required biomass as a fraction of the medium-only optimum.
    imat_low / imat_high: sample-wise percentiles defining lowly / highly
        expressed reactions.
    imat_epsilon: minimum |flux| for an "active" reaction.
    time_limit: seconds per HiGHS solve (``None`` = no limit).
    """

    method: str = "eflux_pfba"
    medium: str | None = "hams"
    or_rule: str = "max"
    null_seed: int | None = None
    eflux_transform: str = "log1p"   # amendment A6
    eflux_quantile: float = 0.99
    eflux_floor: float = 0.01   # amendment A6: smallest floor giving growth in >=95% of a label-free calibration set
    pfba_fraction: float = 1.0
    gimme_percentile: float = 25.0
    gimme_fraction: float = 0.9
    imat_low: float = 25.0
    imat_high: float = 75.0
    imat_epsilon: float = 1.0
    time_limit: float | None = None
    biomass: str | None = None
    extra: dict = field(default_factory=dict)

    def __post_init__(self):
        if self.method not in METHODS:
            raise ValueError(f"unknown method {self.method!r}; choose from {METHODS}")

    def to_dict(self) -> dict:
        return asdict(self)


# ------------------------------------------------------------------ sample-wise maps
def eflux_scale(
    rxn_expr: np.ndarray, quantile: float = 0.99, transform: str = "linear", floor: float = 0.0
) -> np.ndarray:
    """E-Flux scaling factors in ``[floor, 1]`` from ONE sample's reaction expression.

    ``e_j = min(1, f(x_j) / Q_q(f(x)))`` where ``f`` is the identity or
    ``log2(1+x)`` and ``Q_q`` the within-sample ``q``-quantile over reactions with
    a GPR. NaN (no GPR / unknown genes) stays NaN and means "leave unconstrained".
    """
    x = np.asarray(rxn_expr, dtype=float)
    if transform == "log1p":
        x = np.log2(1.0 + np.clip(x, 0, None))
    elif transform != "linear":
        raise ValueError("transform must be 'linear' or 'log1p'")
    finite = x[np.isfinite(x)]
    if finite.size == 0:
        return np.full_like(x, np.nan)
    ref = np.quantile(finite, quantile)
    if not ref > 0:
        ref = finite.max() if finite.max() > 0 else 1.0
    e = np.clip(x / ref, 0.0, 1.0)
    return np.where(np.isnan(e), np.nan, np.maximum(e, floor))


def eflux_bounds(lb0: np.ndarray, ub0: np.ndarray, scale: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Scale base bounds by E-Flux factors; reactions with NaN keep their base bounds."""
    s = np.where(np.isnan(scale), 1.0, scale)
    return lb0 * s, ub0 * s


def gimme_penalty(rxn_expr: np.ndarray, percentile: float = 25.0) -> tuple[np.ndarray, float]:
    """GIMME penalties ``c_j = max(0, theta - x_j)`` with a sample-wise threshold ``theta``."""
    x = np.asarray(rxn_expr, dtype=float)
    finite = x[np.isfinite(x)]
    theta = float(np.percentile(finite, percentile)) if finite.size else 0.0
    c = np.where(np.isfinite(x), np.maximum(0.0, theta - x), 0.0)
    return c, theta


def imat_sets(rxn_expr: np.ndarray, low: float = 25.0, high: float = 75.0) -> tuple[np.ndarray, np.ndarray]:
    """Boolean masks of lowly / highly expressed reactions by sample-wise percentiles."""
    x = np.asarray(rxn_expr, dtype=float)
    finite = x[np.isfinite(x)]
    if finite.size == 0:
        z = np.zeros(x.shape, bool)
        return z, z
    lo_t, hi_t = np.percentile(finite, [low, high])
    fin = np.isfinite(x)
    return fin & (x >= hi_t), fin & (x <= lo_t)


# ------------------------------------------------------------------ engine
class FluxEngine:
    """Holds one prepared model + HiGHS LP and solves samples one at a time.

    Typical use (one engine per worker process)::

        engine = FluxEngine(model, FluxConfig(method="eflux_pfba"))
        rxn = engine.mapper.map(expr_df)            # samples x reactions
        res = engine.solve_reaction_expression(rxn.iloc[0].to_numpy())
    """

    def __init__(self, model: cobra.Model, config: FluxConfig, threads: int = 1, prepared: bool = False):
        self.config = config
        if not prepared:
            model = model.copy()
            if config.medium is not None:
                apply_medium(model, config.medium)
        self.biomass = config.biomass or biomass_reaction(model)
        perm = None
        if config.null_seed is not None:
            perm = gene_label_permutation(len(model.genes), config.null_seed)
        self.mapper = GPRMapper(model, or_rule=config.or_rule, gene_permutation=perm)
        self.reaction_ids = self.mapper.reactions
        self.lp = HighsFluxLP(model, self.biomass, threads=threads, time_limit=config.time_limit)
        self._base_biomass: float | None = None
        self._noexpr: LPResult | None = None

    @property
    def base_biomass(self) -> float:
        """Biomass optimum on the medium alone (fixed per model, not per cohort)."""
        if self._base_biomass is None:
            self.lp.set_bounds()
            self._base_biomass = self.lp.max_biomass().objective
        return self._base_biomass

    def solve_reaction_expression(self, rxn_expr: np.ndarray) -> LPResult:
        """Run the configured method on one sample's reaction expression vector."""
        c = self.config
        if c.method == "eflux_pfba":
            scale = eflux_scale(rxn_expr, c.eflux_quantile, c.eflux_transform, c.eflux_floor)
            lb, ub = eflux_bounds(self.lp.lb0, self.lp.ub0, scale)
            self.lp.set_bounds(lb, ub)
            return self.lp.pfba(c.pfba_fraction)
        if c.method == "pfba_noexpr":
            if self._noexpr is None:
                self.lp.set_bounds()
                self._noexpr = self.lp.pfba(c.pfba_fraction)
            return self._noexpr
        if c.method == "gimme":
            floor = c.gimme_fraction * self.base_biomass
            self.lp.set_bounds()
            pen, _ = gimme_penalty(rxn_expr, c.gimme_percentile)
            return self.lp.gimme(pen, floor)
        if c.method == "imat":
            self.lp.set_bounds()
            high, low = imat_sets(rxn_expr, c.imat_low, c.imat_high)
            return self.lp.imat(high, low, c.imat_epsilon)
        raise ValueError(c.method)
