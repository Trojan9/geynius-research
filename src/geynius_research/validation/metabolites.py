"""Map CCLE metabolomics names (Li et al. 2019) to Human-GEM metabolites (protocol Q5).

Rules (applied in order, all recorded in the output table so a reviewer can audit every match):
1. Lipid species (PC/PE/LPC/LPE/TAG/DAG/CE/SM and acyl-carnitines with chain notation) are excluded:
   Human-GEM lumps lipids into pooled species, so a 1:1 comparison is not meaningful.
2. Composite peaks ("succinate/methylmalonate") map to the union of their parts; the measured value is
   their sum, so the predicted turnover is summed too.
3. Each part is matched exactly (case/punctuation-insensitive) to a Human-GEM metabolite name or BiGG ID,
   then via the curated synonym table below, then with an "L-" prefix (amino acids).
"""
from __future__ import annotations

import re

import pandas as pd

LIPID = re.compile(r"\b(C\d+:\d+|LPC|LPE|PC|PE|TAG|DAG|CE|SM)\b")

# Curated: measured name -> Human-GEM metabolite name (checked by hand against model names).
SYNONYMS = {
    "3-phosphoglycerate": "3-phospho-D-glycerate",
    "alpha-glycerophosphate": "sn-glycerol-3-phosphate",
    "aconitate": "cis-aconitate",
    "alpha-ketoglutarate": "AKG",
    "glutathione oxidized": "GSSG",
    "glutathione reduced": "GSH",
    "ribose-5-P": "ribose-5-phosphate",
    "ribulose5-P": "ribulose-5-phosphate",
    "phosphocreatine": "creatine-phosphate",
    "6-phosphogluconate": "6-phospho-D-gluconate",
    "alpha-hydroxybutyrate": "2-hydroxybutyrate",
    "2-hydroxyglutarate": "(S)-2-hydroxyglutarate",
    "5-HIAA": "5-hydroxyindoleacetate",
    "GABA": "4-aminobutyrate",
    "anthranilic acid": "anthranilate",
    "5-adenosylhomocysteine": "S-adenosylhomocysteine",
    "niacinamide": "nicotinamide",
    "2-deoxyadenosine": "deoxyadenosine",
    "2-deoxycytidine": "deoxycytidine",
    "pipecolic acid": "L-pipecolate",
    "pyroglutamic acid": "5-oxoproline",
    "butyrobetaine": "gamma-butyrobetaine",
    "acetylcarnitine": "O-acetylcarnitine",
    "DHAP": "DHAP",
    "glyceraldehyde 3P": "D-glyceraldehyde 3-phosphate",
    "F6P": "fructose-6-phosphate",
    "G6P": "glucose-6-phosphate",
    "G1P": "glucose-1-phosphate",
    "F1P": "fructose-1-phosphate",
    "PEP": "phosphoenolpyruvate",
    "lactate": "L-lactate",
    "malate": "malate",
}


def _norm(s) -> str:
    return re.sub(r"[^a-z0-9]", "", str(s).lower())


def build_lookup(model, metabolites_tsv: str | None = None) -> dict[str, set[str]]:
    """normalised name/BiGG id -> set of compartment-free Human-GEM metabolite ids."""
    bigg = {}
    if metabolites_tsv:
        mt = pd.read_csv(metabolites_tsv, sep="\t", usecols=["mets", "metBiGGID"])
        bigg = dict(zip(mt["mets"], mt["metBiGGID"]))
    lut: dict[str, set[str]] = {}
    for m in model.metabolites:
        base = m.id[:-1]  # Human-GEM ids end with a one-letter compartment
        for key in {_norm(m.name), _norm(bigg.get(m.id, ""))}:
            if key:
                lut.setdefault(key, set()).add(base)
    return lut


def map_metabolites(names, lookup: dict[str, set[str]]) -> pd.DataFrame:
    rows = []
    for n in names:
        if LIPID.search(n) or re.search(r"carnitine", n) and n != "acetylcarnitine":
            rows.append({"measured": n, "status": "excluded_lipid", "parts": "", "model_ids": ""})
            continue
        clean = re.sub(r"\(.*?\)", "", n).strip()
        parts = [p.strip() for p in clean.split("/") if p.strip()]
        ids, used = set(), []
        for p in parts:
            for cand, how in [(p, "exact"), (SYNONYMS.get(p, ""), "synonym"), ("L-" + p, "L-prefix")]:
                if cand and _norm(cand) in lookup:
                    ids |= lookup[_norm(cand)]
                    used.append(f"{p}->{cand} ({how})")
                    break
        rows.append({"measured": n, "status": "matched" if ids else "unmatched", "parts": "; ".join(used),
                     "model_ids": ";".join(sorted(ids))})
    return pd.DataFrame(rows)
