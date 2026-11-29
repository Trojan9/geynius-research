"""Gene-protein-reaction (GPR) rules: gene expression to reaction expression.

Each reaction's GPR (Boolean rule over genes) is compiled once into a small
expression tree and evaluated on expression vectors:

* ``AND`` (enzyme complex: every subunit is needed) -> ``min`` of the operands;
* ``OR`` (isozymes: any one suffices) -> ``max`` (default) or ``sum`` of the operands.

This is the standard rule used by E-Flux, GIMME, iMAT implementations and
METAFlux (min/max), with ``sum`` for OR available as in Colijn et al. 2009.

Missing genes (not in the expression matrix) are treated as unknown (``NaN``) and
ignored by ``min``/``max``/``sum``; a reaction whose genes are all unknown, or which
has no GPR, gets ``NaN`` and is left unconstrained by the context methods.

The mapping is computed per sample from that sample's values only, so it never
uses information from other samples.
"""

from __future__ import annotations

import ast
import re
from collections.abc import Sequence

import cobra
import numpy as np
import pandas as pd

_ENSG_VERSION = re.compile(r"^(ENS[A-Z]*G\d+)\.\d+(_PAR_Y)?$")


def normalise_gene_ids(ids: Sequence[str]) -> list[str]:
    """Strip Ensembl version suffixes (``ENSG00000141510.17`` -> ``ENSG00000141510``)."""
    out = []
    for g in ids:
        g = str(g)
        m = _ENSG_VERSION.match(g)
        out.append(m.group(1) if m else g)
    return out


def harmonise_expression(expr: pd.DataFrame, model: cobra.Model, gene_id: str = "auto") -> pd.DataFrame:
    """Return ``expr`` (samples x genes) with columns renamed to model gene IDs.

    ``gene_id`` is ``"id"`` (columns already match ``model.genes`` IDs, possibly with
    Ensembl versions), ``"symbol"`` (columns are gene symbols, matched against
    ``gene.name``) or ``"auto"`` (whichever matches more model genes). Duplicate
    columns after renaming are summed (TPM is additive over transcripts/PAR copies);
    ``_PAR_Y`` copies are dropped first. Columns that match no model gene are kept,
    so the same frame can feed the expression control.
    """
    cols = [str(c) for c in expr.columns]
    keep = [not c.endswith("_PAR_Y") for c in cols]
    expr = expr.loc[:, keep]
    cols = [c for c, k in zip(cols, keep) if k]
    model_ids = {g.id for g in model.genes}
    by_id = normalise_gene_ids(cols)
    sym2id: dict[str, str] = {}
    for g in model.genes:
        if g.name:
            sym2id.setdefault(g.name, g.id)
    by_sym = [sym2id.get(c, c) for c in cols]
    if gene_id == "auto":
        n_id = sum(c in model_ids for c in by_id)
        n_sym = sum(c in model_ids for c in by_sym)
        gene_id = "id" if n_id >= n_sym else "symbol"
    new = by_id if gene_id == "id" else by_sym
    out = expr.copy()
    out.columns = new
    if out.columns.duplicated().any():
        out = out.T.groupby(level=0, sort=False).sum(min_count=1).T
    return out


# --------------------------------------------------------------------------- compile
# A compiled rule is a nested tuple: ("g", gene_index) | ("and", [..]) | ("or", [..]).


def _compile(node: ast.AST, gene_index: dict[str, int]):
    if isinstance(node, ast.Expression):
        return _compile(node.body, gene_index)
    if isinstance(node, ast.Name):
        return ("g", gene_index[node.id])
    if isinstance(node, ast.BoolOp):
        op = "and" if isinstance(node.op, ast.And) else "or"
        children = [_compile(v, gene_index) for v in node.values]
        # flatten nested same-op nodes
        flat = []
        for c in children:
            if c[0] == op:
                flat.extend(c[1])
            else:
                flat.append(c)
        return (op, flat)
    raise ValueError(f"unsupported GPR node {ast.dump(node)}")


def _eval(rule, x: np.ndarray, or_mode: str) -> np.ndarray:
    """Evaluate a compiled rule on ``x`` (genes x samples). NaN = unknown gene."""
    kind = rule[0]
    if kind == "g":
        return x[rule[1]]
    vals = np.stack([_eval(c, x, or_mode) for c in rule[1]])
    allnan = np.isnan(vals).all(axis=0)
    with np.errstate(all="ignore"):
        if kind == "and":
            out = np.nanmin(np.where(allnan, 0.0, vals), axis=0) if vals.shape[0] > 1 else vals[0]
        elif or_mode == "sum":
            out = np.nansum(vals, axis=0)
        else:
            out = np.nanmax(np.where(allnan, 0.0, vals), axis=0) if vals.shape[0] > 1 else vals[0]
    out = np.asarray(out, dtype=float)
    out[allnan] = np.nan
    return out


class GPRMapper:
    """Compiled GPR rules for a model.

    Parameters
    ----------
    model:
        COBRApy model.
    and_rule:
        ``"min"`` (only option; kept explicit for documentation).
    or_rule:
        ``"max"`` (default) or ``"sum"``.
    gene_permutation:
        Optional permutation for the shuffled-GPR null network: an integer array
        ``p`` such that gene ``i`` in every rule is replaced by gene ``p[i]``
        (see :func:`gene_label_permutation`). This keeps every rule's shape and every
        gene's degree but scrambles which gene drives which reaction.
    """

    def __init__(self, model: cobra.Model, and_rule: str = "min", or_rule: str = "max", gene_permutation=None):
        if and_rule != "min":
            raise ValueError("only and_rule='min' is supported")
        if or_rule not in ("max", "sum"):
            raise ValueError("or_rule must be 'max' or 'sum'")
        self.or_rule = or_rule
        self.genes: list[str] = sorted(g.id for g in model.genes)
        self.reactions: list[str] = [r.id for r in model.reactions]
        gidx = {g: i for i, g in enumerate(self.genes)}
        if gene_permutation is not None:
            perm = np.asarray(gene_permutation)
            if sorted(perm.tolist()) != list(range(len(self.genes))):
                raise ValueError("gene_permutation must be a permutation of range(n_genes)")
            gidx = {g: int(perm[i]) for g, i in gidx.items()}
        gidx = {_python_name(g): i for g, i in gidx.items()}
        self.rules: list[tuple[int, tuple]] = []
        for j, rxn in enumerate(model.reactions):
            rule = rxn.gene_reaction_rule.strip()
            if not rule:
                continue
            tree = ast.parse(_to_python(rule), mode="eval")
            self.rules.append((j, _compile(tree, gidx)))

    @property
    def gpr_reactions(self) -> list[str]:
        return [self.reactions[j] for j, _ in self.rules]

    def gene_matrix(self, expr: pd.DataFrame) -> np.ndarray:
        """genes x samples float array aligned to :attr:`genes` (NaN for missing genes)."""
        aligned = expr.reindex(columns=self.genes)
        return aligned.to_numpy(dtype=float).T

    def map(self, expr: pd.DataFrame) -> pd.DataFrame:
        """Reaction expression, samples x reactions (NaN where there is no usable GPR)."""
        x = self.gene_matrix(expr)
        out = np.full((len(self.reactions), x.shape[1]), np.nan)
        for j, rule in self.rules:
            out[j] = _eval(rule, x, self.or_rule)
        return pd.DataFrame(out.T, index=expr.index, columns=self.reactions)


def _to_python(rule: str) -> str:
    """Turn a COBRA GPR string into a parseable Python boolean expression."""
    rule = re.sub(r"\bAND\b", "and", rule)
    rule = re.sub(r"\bOR\b", "or", rule)

    def repl(m: re.Match) -> str:
        tok = m.group(0)
        return tok if tok in ("and", "or") else _python_name(tok)

    py = re.sub(r"[^\s()]+", repl, rule)
    return py


def _python_name(gene_id: str) -> str:
    """Mangle a gene ID into a valid Python identifier (must match :func:`_to_python`)."""
    return "__g_" + re.sub(r"\W", lambda c: f"_{ord(c.group(0))}_", gene_id)


def gene_label_permutation(n_genes: int, seed: int) -> np.ndarray:
    """Seeded random permutation of gene labels for the shuffled-GPR null network."""
    return np.random.default_rng(seed).permutation(n_genes)
