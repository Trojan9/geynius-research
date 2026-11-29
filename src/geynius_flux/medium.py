"""Growth media for context-specific flux analysis.

Default medium: **Ham's F-12-based medium as defined by Human-GEM** in the
essential metabolic task "Growth on Ham's media (biomass production)"
(``data/metabolicTasks/metabolicTasks_Essential.txt``, Human-GEM v2.1.1; Robinson et
al. 2020, Sci Signal, https://doi.org/10.1126/scisignal.aaz1482). This is the medium
Human-GEM itself uses to test that the generic model and context-specific models
(tINIT/ftINIT; Gustafsson et al. 2023 PNAS) can produce biomass. It contains the 20
amino acids, the Ham's F-12 vitamins and cofactors (thiamin, folate, biotin,
pantothenate, choline, inositol, nicotinamide, pyridoxine, riboflavin, cobalamin,
lipoic acid), hypoxanthine, thymidine, glucose, linoleate, linolenate, sulfate,
phosphate, Fe2+, O2, H2O, retinoate and tocopherols (44 metabolites). Every other
extracellular metabolite may be secreted but not taken up ("ALLMETSIN[e]").

Uptake of medium components is unbounded (``-1000``), exactly as in the Human-GEM
task. In the E-Flux setting this is intended: E-Flux (Colijn et al. 2009) makes the
expression-scaled enzyme bounds the binding constraints, not the uptake rates.
"""

from __future__ import annotations

from collections.abc import Iterable, Mapping

import cobra

#: (metabolite name, Human-GEM v2.1.1 exchange reaction, extracellular metabolite).
HAMS_MEDIUM: tuple[tuple[str, str, str], ...] = (
    ("arginine", "MAR09066", "MAM01365e"),
    ("histidine", "MAR09038", "MAM02125e"),
    ("lysine", "MAR09041", "MAM02426e"),
    ("methionine", "MAR09042", "MAM02471e"),
    ("phenylalanine", "MAR09043", "MAM02724e"),
    ("tryptophan", "MAR09045", "MAM03089e"),
    ("tyrosine", "MAR09064", "MAM03101e"),
    ("alanine", "MAR09061", "MAM01307e"),
    ("glycine", "MAR09067", "MAM01986e"),
    ("serine", "MAR09069", "MAM02896e"),
    ("threonine", "MAR09044", "MAM02993e"),
    ("aspartate", "MAR09070", "MAM01370e"),
    ("glutamate", "MAR09071", "MAM01974e"),
    ("asparagine", "MAR09062", "MAM01369e"),
    ("glutamine", "MAR09063", "MAM01975e"),
    ("isoleucine", "MAR09039", "MAM02184e"),
    ("leucine", "MAR09040", "MAM02360e"),
    ("proline", "MAR09068", "MAM02770e"),
    ("valine", "MAR09046", "MAM03135e"),
    ("cysteine", "MAR09065", "MAM01628e"),
    ("thiamin", "MAR09159", "MAM02982e"),
    ("hypoxanthine", "MAR09358", "MAM02159e"),
    ("folate", "MAR09146", "MAM01830e"),
    ("biotin", "MAR09109", "MAM01401e"),
    ("pantothenate", "MAR09145", "MAM02680e"),
    ("choline", "MAR09083", "MAM01513e"),
    ("inositol", "MAR09361", "MAM02171e"),
    ("nicotinamide", "MAR09378", "MAM02583e"),
    ("pyridoxine", "MAR09144", "MAM02817e"),
    ("riboflavin", "MAR09143", "MAM02842e"),
    ("thymidine", "MAR09423", "MAM02996e"),
    ("aquacob(III)alamin", "MAR09269", "MAM01361e"),
    ("lipoic acid", "MAR09167", "MAM02394e"),
    ("glucose", "MAR09034", "MAM01965e"),
    ("sulfate", "MAR09074", "MAM02946e"),
    ("linoleate", "MAR09035", "MAM02387e"),
    ("linolenate", "MAR09036", "MAM02389e"),
    ("O2", "MAR09048", "MAM02630e"),
    ("H2O", "MAR09047", "MAM02040e"),
    ("retinoate", "MAR09404", "MAM02833e"),
    ("Fe2+", "MAR09076", "MAM01821e"),
    ("Pi", "MAR09072", "MAM02751e"),
    ("alpha-tocopherol", "MAR09151", "MAM01327e"),
    ("gamma-tocopherol", "MAR09153", "MAM01935e"),
)

MEDIA = {"hams": HAMS_MEDIUM}


def _uptake_sign(rxn: cobra.Reaction) -> int:
    """-1 if uptake is a negative flux (``met <=>``), +1 if positive (``<=> met``)."""
    return -1 if rxn.reactants else 1


def resolve_medium(model: cobra.Model, medium: str | Mapping[str, float] | Iterable[str]) -> dict[str, float]:
    """Resolve a medium to ``{exchange_reaction_id: max_uptake}``.

    ``medium`` may be a named medium (``"hams"``), a mapping of exchange reaction IDs
    (or extracellular metabolite IDs/names) to maximum uptake rates, or an iterable of
    such identifiers (each given the default uptake of 1000). Named media are
    matched by exchange ID first and fall back to metabolite name in compartment
    ``e`` so that other Human-GEM versions still resolve.
    """
    by_id = {r.id: r for r in model.exchanges}
    by_met = {}
    for r in model.exchanges:
        for met in r.metabolites:
            by_met[met.id] = r
            by_met.setdefault(f"{met.name}[{met.compartment}]", r)
    out: dict[str, float] = {}
    if isinstance(medium, str):
        if medium not in MEDIA:
            raise KeyError(f"unknown medium {medium!r}; choose from {sorted(MEDIA)}")
        missing = []
        for name, rxn_id, met_id in MEDIA[medium]:
            rxn = by_id.get(rxn_id) or by_met.get(met_id) or by_met.get(f"{name}[e]")
            if rxn is None:
                missing.append(name)
            else:
                out[rxn.id] = 1000.0
        if missing:
            raise ValueError(f"medium components not found in model: {missing}")
        return out
    items = medium.items() if isinstance(medium, Mapping) else ((k, 1000.0) for k in medium)
    for key, uptake in items:
        rxn = by_id.get(key) or by_met.get(key) or by_met.get(f"{key}[e]")
        if rxn is None:
            raise ValueError(f"medium component {key!r} not found among exchange reactions")
        out[rxn.id] = float(uptake)
    return out


def apply_medium(
    model: cobra.Model,
    medium: str | Mapping[str, float] | Iterable[str] = "hams",
    secretion_bound: float = 1000.0,
) -> dict[str, float]:
    """Close all uptakes, then open uptake of medium components (in place).

    Every exchange keeps secretion up to ``secretion_bound``. Returns the resolved
    ``{exchange_id: max_uptake}`` mapping. Works for exchanges written in either
    direction.
    """
    resolved = resolve_medium(model, medium)
    for rxn in model.exchanges:
        sign = _uptake_sign(rxn)
        uptake = resolved.get(rxn.id, 0.0)
        if sign < 0:  # met <=> ; uptake is negative flux
            rxn.bounds = (-uptake, secretion_bound)
        else:  # <=> met ; uptake is positive flux
            rxn.bounds = (-secretion_bound, uptake)
    return resolved
