"""Q5: do predicted fluxes agree with measured metabolism? (protocol §2, §8; amendments A3, A4)

Part A - CCLE metabolomics (Li et al. 2019). For every mapped polar metabolite m and cell line i, the
predicted turnover is t_im = 0.5 * sum_r |S_mr| * |v_ir| (summed over compartments and over the parts of
composite peaks). Spearman rho across lines between t_m and the measured abundance, per metabolite.
Comparators: shuffled-GPR fluxes (F0, averaged over shuffles), metabolic-gene expression (mean log2(TPM+1)
of the genes catalysing reactions that involve m: the M control), and expression-free pFBA (A3).
The pFBA reference gives the same vector for every line, so its rho is 0 by construction; it is reported
as such rather than as NaN.

Part B - DepMap CRISPR essentiality (amendment A4: 60 lines, seed 0, stratified by lineage). For each
line, E-Flux bounds come from that line's expression, then single-gene knockouts (GPR-evaluated) are run with FBA.
Score = 1 - biomass_KO / biomass_WT. Only genes whose knocked-out reactions carry flux in the wild-type
solution are solved; for all others the wild-type optimum stays feasible, so the ratio is exactly 1.
Label: Chronos gene effect < -0.5. Metric: AUROC per line. Comparators: the same procedure on the
shuffled-GPR network (seed 0), and the expression-free generic model (one knockout screen used for every line).
"""
from __future__ import annotations

import json
import logging
import os
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse
from scipy.stats import spearmanr, wilcoxon
from sklearn.metrics import roc_auc_score

from geynius_research.evaluation import stats

log = logging.getLogger("geynius.q5")


def _paths():
    data = Path(os.environ.get("GEYNIUS_DATA", "data"))
    res = Path(os.environ.get("GEYNIUS_RESULTS", "results"))
    return data, res


# ----------------------------------------------------------------------------------- Part A
def turnover_matrix(model, mapping: pd.DataFrame, reaction_ids: list[str]) -> tuple[sparse.csr_matrix, list[str]]:
    """(n_metabolites x n_reactions) |S| summed over compartments and composite parts."""
    rpos = {r: i for i, r in enumerate(reaction_ids)}
    rows, cols, vals, names = [], [], [], []
    mm = mapping[mapping["status"] == "matched"].reset_index(drop=True)
    for k, rec in mm.iterrows():
        bases = set(rec["model_ids"].split(";"))
        acc: dict[int, float] = {}
        for met in model.metabolites:
            if met.id[:-1] in bases:
                for rxn in met.reactions:
                    j = rpos.get(rxn.id)
                    if j is not None:
                        acc[j] = acc.get(j, 0.0) + abs(rxn.metabolites[met])
        for j, v in acc.items():
            rows.append(k)
            cols.append(j)
            vals.append(v)
        names.append(rec["measured"])
    T = sparse.csr_matrix((vals, (rows, cols)), shape=(len(mm), len(reaction_ids)))
    return T, names


def gene_score_matrix(model, mapping: pd.DataFrame, gene_ids: list[str]) -> tuple[sparse.csr_matrix, list[str]]:
    """(n_metabolites x n_genes) averaging weights over the genes of reactions that involve m."""
    gpos = {g: i for i, g in enumerate(gene_ids)}
    rows, cols, names = [], [], []
    mm = mapping[mapping["status"] == "matched"].reset_index(drop=True)
    for k, rec in mm.iterrows():
        bases = set(rec["model_ids"].split(";"))
        genes = {g.id for met in model.metabolites if met.id[:-1] in bases for r in met.reactions for g in r.genes}
        idx = [gpos[g] for g in genes if g in gpos]
        rows += [k] * len(idx)
        cols += idx
        names.append(rec["measured"])
    W = sparse.csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(len(mm), len(gene_ids)))
    W = sparse.diags(1 / np.maximum(1, np.asarray(W.sum(1)).ravel())) @ W
    return W.tocsr(), names


def _rho_table(pred: pd.DataFrame, meas: pd.DataFrame) -> pd.Series:
    out = {}
    for m in pred.columns:
        x, y = pred[m], meas[m]
        ok = x.notna() & y.notna()
        if ok.sum() < 20:
            out[m] = np.nan  # too few lines with both values: missing, never silently zero
            continue
        if x[ok].nunique() < 3:
            out[m] = 0.0  # no variation across lines (e.g. expression-free pFBA): no agreement by construction
            continue
        out[m] = spearmanr(x[ok], y[ok]).statistic
    return pd.Series(out)


def run_part_a(model, mapping: pd.DataFrame, n_null: int = 5) -> dict:
    data, res = _paths()
    out = res / "validation"
    out.mkdir(parents=True, exist_ok=True)
    meas = pd.read_parquet(data / "processed" / "ccle_metabolomics.parquet")
    meas = meas.dropna(subset=["ModelID"]).drop_duplicates("ModelID").set_index("ModelID")
    meas = np.log2(meas.apply(pd.to_numeric, errors="coerce").clip(lower=1e-9)) if meas.max().max() > 100 else meas
    fdir = data / "features" / "ccle"

    def flux_pred(fname):
        V = pd.read_parquet(fdir / fname)
        V.index = V.index.astype(str)
        T, names = turnover_matrix(model, mapping, list(V.columns))
        P = 0.5 * (np.abs(V.to_numpy(np.float64)) @ T.T.toarray())
        return pd.DataFrame(P, index=V.index, columns=names)

    preds = {"F": flux_pred("flux.parquet"), "noexpr": flux_pred("flux_noexpr.parquet")}
    null = [flux_pred(f"flux0_s{k}.parquet") for k in range(n_null) if (fdir / f"flux0_s{k}.parquet").exists()]
    met = pd.read_parquet(fdir / "met.parquet")
    met.index = met.index.astype(str)
    met = met.loc[:, met.notna().any()]  # genes never measured would turn every score that uses them into NaN
    W, names = gene_score_matrix(model, mapping, list(met.columns))
    preds["M"] = pd.DataFrame(met.fillna(met.mean()).to_numpy(np.float64) @ W.T.toarray(), index=met.index,
                              columns=names)

    lines = meas.index
    for k in preds:
        lines = lines.intersection(preds[k].index)
    meas_l = meas.loc[lines, [c for c in names if c in meas.columns]]
    rho = pd.DataFrame({k: _rho_table(v.loc[lines, meas_l.columns], meas_l) for k, v in preds.items()})
    if null:
        rho["F0"] = pd.concat([_rho_table(n.loc[lines, meas_l.columns], meas_l) for n in null], axis=1).mean(1)
    rho.index.name = "metabolite"
    rho.to_csv(out / "q5a_rho_per_metabolite.csv")

    summary = {"n_lines": int(len(lines)), "n_metabolites": int(len(rho)),
               "n_scored": rho.notna().sum().astype(int).to_dict(),
               "median_rho": rho.median().round(4).to_dict()}
    tests = []
    for comp in [c for c in ["F0", "M", "noexpr"] if c in rho]:
        d = (rho["F"] - rho[comp]).dropna()
        p = wilcoxon(d).pvalue if (d != 0).any() else 1.0
        tests.append({"contrast": f"F vs {comp}", "median_diff": float(d.median()), "p": float(p)})
    tests = pd.DataFrame(tests)
    tests["p_bh"] = stats.bh(tests["p"].to_numpy())
    tests.to_csv(out / "q5a_tests.csv", index=False)
    summary["tests"] = tests.to_dict("records")
    (out / "q5a_summary.json").write_text(json.dumps(summary, indent=2))
    return summary


# ----------------------------------------------------------------------------------- Part B
def knockout_map(model, gene_permutation: np.ndarray | None = None) -> dict[str, list[str]]:
    """gene id -> reactions disabled when that gene is knocked out (GPR-evaluated).

    Shuffled-GPR null: GPRMapper replaces gene i (sorted order) by gene perm[i] in every rule, so
    rule position 'g' now reads the expression of label[g] = genes_sorted[perm[index(g)]]. Knocking out
    a real gene X therefore disables the reactions whose original rule fails with the gene g where
    label[g] == X switched off. This keeps the expression mapping and the knockouts consistent.
    """
    genes_sorted = sorted(g.id for g in model.genes)
    if gene_permutation is not None:
        perm = np.asarray(gene_permutation)
        label = {g: genes_sorted[int(perm[i])] for i, g in enumerate(genes_sorted)}
    else:
        label = {g: g for g in genes_sorted}
    ko: dict[str, list[str]] = {}
    for r in model.reactions:
        if not r.gene_reaction_rule:
            continue
        for g in r.genes:
            if not r.gpr.eval({g.id}):
                ko.setdefault(label[g.id], []).append(r.id)
    return ko


def select_lines(n: int = 60, seed: int = 0) -> list[str]:
    data, _ = _paths()
    models_ = pd.read_csv(data / "processed" / "ccle_models.csv").set_index("ModelID")
    crispr_ids = pd.read_parquet(data / "processed" / "crispr_gene_effect.parquet", columns=[]).index.astype(str)
    tpm_ids = pd.read_parquet(data / "processed" / "ccle_tpm.parquet", columns=[]).index.astype(str)
    pool = models_.loc[models_.index.intersection(crispr_ids).intersection(tpm_ids)]
    rng = np.random.default_rng(seed)
    lin = pool["OncotreeLineage"].fillna("Unknown")
    # Proportional allocation by lineage (largest remainder), then simple random sampling within lineage.
    share = lin.value_counts(normalize=True) * n
    alloc = np.floor(share).astype(int)
    for L in (share - alloc).sort_values(ascending=False).index[: n - alloc.sum()]:
        alloc[L] += 1
    chosen = []
    for L, k in alloc.items():
        if k == 0:
            continue
        ids = pool.index[(lin == L).to_numpy()]
        chosen += list(rng.choice(ids, size=min(k, len(ids)), replace=False))
    return sorted(chosen)


def screen_line(engine, rxn_expr: np.ndarray | None, ko: dict[str, list[str]], frac_tol: float = 1e-6) -> pd.Series:
    """Biomass ratio after each gene knockout for one line (rxn_expr=None -> expression-free model)."""
    from geynius_flux.methods import eflux_bounds, eflux_scale
    lp = engine.lp
    c = engine.config
    if rxn_expr is None:
        lb, ub = lp.lb0.copy(), lp.ub0.copy()
    else:
        lb, ub = eflux_bounds(lp.lb0, lp.ub0, eflux_scale(rxn_expr, c.eflux_quantile, c.eflux_transform, c.eflux_floor))
    lp.set_bounds(lb, ub)
    wt = lp.max_biomass()
    if wt.fluxes is None or not wt.objective > 0:
        return pd.Series(dtype=float)
    rpos = {r: i for i, r in enumerate(lp.reaction_ids)}
    active = np.abs(wt.fluxes) > frac_tol
    out = {}
    for g, rxns in ko.items():
        idx = [rpos[r] for r in rxns if r in rpos]
        if not idx or not active[idx].any():
            out[g] = 1.0
            continue
        lb2, ub2 = lb.copy(), ub.copy()
        lb2[idx] = 0.0
        ub2[idx] = 0.0
        lp.set_bounds(lb2, ub2)
        r = lp.max_biomass()
        out[g] = (r.objective / wt.objective) if r.fluxes is not None else 0.0
    lp.set_bounds(lb, ub)
    return pd.Series(out, dtype=float)


def _screen_and_save(model, cfg, shuffled: bool, expr_row, out_file, line):
    """Worker: knock out every gene in one cell line and save the biomass ratios."""
    from geynius_flux import FluxEngine
    from geynius_flux.gpr import gene_label_permutation
    engine = FluxEngine(model, cfg)
    perm = gene_label_permutation(len(model.genes), 0) if shuffled else None
    screen_line(engine, expr_row, knockout_map(model, perm)).rename("ratio").to_frame().to_parquet(out_file)
    return line


def run_part_b(model, n_lines: int = 60, seed: int = 0, part: slice = slice(None), progress=None) -> None:
    """Checkpointed per (variant, line) to results/validation/depmap/."""
    from geynius_flux import FluxConfig, FluxEngine
    from geynius_flux.gpr import gene_label_permutation
    data, res = _paths()
    out = res / "validation" / "depmap"
    out.mkdir(parents=True, exist_ok=True)
    lines = select_lines(n_lines, seed)
    if not (out / "lines.json").exists():  # parallel PART tabs must not race to create the same file
        (out / "lines.json").write_text(json.dumps(lines))
    tpm = pd.read_parquet(data / "processed" / "ccle_tpm.parquet")
    tpm.index = tpm.index.astype(str)
    variants = {"F": FluxConfig(method="eflux_pfba"), "F0": FluxConfig(method="eflux_pfba", null_seed=0)}
    from joblib import Parallel, delayed, parallel_config
    import os
    n_jobs = int(os.environ.get("GEYNIUS_N_JOBS", os.cpu_count() or 1))
    for name, cfg in variants.items():
        engine = FluxEngine(model, cfg)
        rxn = engine.mapper.map(tpm.loc[[l for l in lines if l in tpm.index]])
        todo = [l for l in lines[part] if l in rxn.index and not (out / f"{name}__{l}.parquet").exists()]
        # One cell line per worker process; each worker builds its own LP, results are checkpointed per line.
        with parallel_config(backend="loky", inner_max_num_threads=1):
            for k, line in enumerate(Parallel(n_jobs=n_jobs, return_as="generator_unordered")(
                    delayed(_screen_and_save)(model, cfg, name == "F0", rxn.loc[l].to_numpy(),
                                              out / f"{name}__{l}.parquet", l) for l in todo)):
                if progress:
                    progress(variant=name, line=line, done=k + 1, of=len(todo))
    f = out / "noexpr__generic.parquet"
    if not f.exists():
        engine = FluxEngine(model, FluxConfig(method="eflux_pfba"))
        screen_line(engine, None, knockout_map(model)).rename("ratio").to_frame().to_parquet(f)


def summarise_part_b() -> dict:
    data, res = _paths()
    out = res / "validation" / "depmap"
    lines = json.loads((out / "lines.json").read_text())
    chronos = pd.read_parquet(data / "processed" / "crispr_gene_effect.parquet")
    chronos.index = chronos.index.astype(str)
    generic = pd.read_parquet(out / "noexpr__generic.parquet")["ratio"]
    rows = []
    for line in lines:
        if line not in chronos.index:
            continue
        lab = chronos.loc[line]
        rec = {"line": line}
        for name in ["F", "F0"]:
            f = out / f"{name}__{line}.parquet"
            if not f.exists():
                continue
            r = pd.read_parquet(f)["ratio"]
            r.index = [g.split(".")[0] for g in r.index]
            common = r.index.intersection(lab.dropna().index)
            y = (lab[common] < -0.5).astype(int)
            if y.nunique() == 2:
                rec[f"auroc_{name}"] = roc_auc_score(y, 1 - r[common])
        g = generic.copy()
        g.index = [x.split(".")[0] for x in g.index]
        common = g.index.intersection(lab.dropna().index)
        y = (lab[common] < -0.5).astype(int)
        if y.nunique() == 2:
            rec["auroc_noexpr"] = roc_auc_score(y, 1 - g[common])
        rows.append(rec)
    df = pd.DataFrame(rows)
    df.to_csv(res / "validation" / "q5b_auroc_per_line.csv", index=False)
    tests = []
    for comp in ["F0", "noexpr"]:
        d = (df["auroc_F"] - df[f"auroc_{comp}"]).dropna()
        tests.append({"contrast": f"F vs {comp}", "median_diff": float(d.median()),
                      "p": float(wilcoxon(d).pvalue) if (d != 0).any() else 1.0, "n_lines": int(len(d))})
    tests = pd.DataFrame(tests)
    tests["p_bh"] = stats.bh(tests["p"].to_numpy())
    tests.to_csv(res / "validation" / "q5b_tests.csv", index=False)
    summary = {"median_auroc": df.drop(columns="line").median().round(4).to_dict(), "tests": tests.to_dict("records")}
    (res / "validation" / "q5b_summary.json").write_text(json.dumps(summary, indent=2))
    return summary
