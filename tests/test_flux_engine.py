"""Unit tests for geynius_flux on COBRApy's E. coli core 'textbook' model (fast, no downloads).

The Human-GEM smoke test at the bottom runs only when the pinned model files are present.
"""

from __future__ import annotations

import json

import cobra
import numpy as np
import pandas as pd
import pytest

from geynius_flux import FluxConfig, FluxEngine, GPRMapper, gene_label_permutation
from geynius_flux.features import FluxFeaturizer, aggregate_subsystems, metabolic_expression, subsystem_map
from geynius_flux.gpr import harmonise_expression, normalise_gene_ids
from geynius_flux.lp import HighsFluxLP
from geynius_flux.medium import apply_medium, resolve_medium
from geynius_flux.methods import eflux_bounds, eflux_scale, gimme_penalty, imat_sets
from geynius_flux.model import DEFAULT_MODEL_DIR, manifest, verify_human_gem

BIOMASS = "Biomass_Ecoli_core"


@pytest.fixture(scope="module")
def textbook():
    m = cobra.io.load_model("textbook")
    m.solver = "hybrid"  # HiGHS through optlang
    return m


@pytest.fixture(scope="module")
def expr(textbook):
    genes = sorted(g.id for g in textbook.genes)
    rng = np.random.default_rng(0)
    return pd.DataFrame(rng.lognormal(2.0, 1.5, (6, len(genes))), columns=genes,
                        index=[f"S{i}" for i in range(6)])


def _cfg(**kw):
    kw.setdefault("medium", None)
    kw.setdefault("biomass", BIOMASS)
    return FluxConfig(**kw)


# ----------------------------------------------------------------------------- GPR
def _toy_model():
    m = cobra.Model("toy")
    a, b = cobra.Metabolite("a"), cobra.Metabolite("b")
    r1 = cobra.Reaction("R_and"); r1.add_metabolites({a: -1, b: 1}); r1.gene_reaction_rule = "g1 and g2"
    r2 = cobra.Reaction("R_or"); r2.add_metabolites({a: -1, b: 1}); r2.gene_reaction_rule = "g1 or g3"
    r3 = cobra.Reaction("R_nested"); r3.add_metabolites({a: -1, b: 1})
    r3.gene_reaction_rule = "(g1 and g2) or g3"
    r4 = cobra.Reaction("R_none"); r4.add_metabolites({a: -1, b: 1})
    m.add_reactions([r1, r2, r3, r4])
    return m


def test_gpr_min_max():
    m = _toy_model()
    x = pd.DataFrame({"g1": [1.0, 5.0], "g2": [3.0, 2.0], "g3": [2.0, 1.0]})
    R = GPRMapper(m, or_rule="max").map(x)
    assert R["R_and"].tolist() == [1.0, 2.0]
    assert R["R_or"].tolist() == [2.0, 5.0]
    assert R["R_nested"].tolist() == [2.0, 2.0]
    assert R["R_none"].isna().all()


def test_gpr_or_sum_and_missing_genes():
    m = _toy_model()
    x = pd.DataFrame({"g1": [1.0], "g3": [2.0]})  # g2 missing
    R = GPRMapper(m, or_rule="sum").map(x)
    assert R.loc[0, "R_or"] == 3.0
    assert R.loc[0, "R_and"] == 1.0  # unknown g2 ignored
    assert R.loc[0, "R_nested"] == 3.0


def test_gpr_permutation_is_seeded_and_degree_preserving(textbook, expr):
    n = len(textbook.genes)
    p1, p2 = gene_label_permutation(n, 1), gene_label_permutation(n, 1)
    assert np.array_equal(p1, p2) and sorted(p1) == list(range(n))
    real = GPRMapper(textbook).map(expr)
    null = GPRMapper(textbook, gene_permutation=p1).map(expr)
    ident = GPRMapper(textbook, gene_permutation=np.arange(n)).map(expr)
    pd.testing.assert_frame_equal(real, ident)
    assert not np.allclose(real.fillna(-1), null.fillna(-1))
    # same reactions have a GPR in both networks
    assert (real.notna() == null.notna()).all().all()


def test_gene_id_harmonisation(textbook):
    assert normalise_gene_ids(["ENSG00000141510.17", "TP53", "ENSG00000000003"]) == [
        "ENSG00000141510", "TP53", "ENSG00000000003"]
    g = textbook.genes[0]
    df = pd.DataFrame({g.name: [1.0], "not_a_gene": [2.0]})
    out = harmonise_expression(df, textbook, gene_id="symbol")
    assert g.id in out.columns


# ----------------------------------------------------------------------------- sample-wise maps
def test_eflux_scale_is_samplewise_and_bounded():
    x = np.array([0.0, 1.0, 10.0, 100.0, np.nan])
    e = eflux_scale(x, quantile=1.0)
    assert np.isnan(e[-1]) and np.nanmax(e) == 1.0 and np.nanmin(e) == 0.0
    assert np.allclose(eflux_scale(x * 7.0, quantile=1.0), e, equal_nan=True)  # scale invariant
    lb, ub = eflux_bounds(np.array([-10.0] * 5), np.array([10.0] * 5), e)
    assert ub[-1] == 10.0 and lb[-1] == -10.0 and ub[0] == 0.0


def test_gimme_and_imat_sets():
    x = np.array([1.0, 2.0, 3.0, 4.0, np.nan])
    c, theta = gimme_penalty(x, 50.0)
    assert theta == 2.5 and c.tolist() == [1.5, 0.5, 0.0, 0.0, 0.0]
    hi, lo = imat_sets(x, 25, 75)
    assert lo.tolist() == [True, False, False, False, False]
    assert hi.tolist() == [False, False, False, True, False]


# ----------------------------------------------------------------------------- LP
def test_highs_pfba_matches_cobra(textbook):
    ref = cobra.flux_analysis.pfba(textbook)
    lp = HighsFluxLP(textbook, BIOMASS)
    res = lp.pfba()
    assert res.status == "optimal"
    assert res.objective == pytest.approx(textbook.slim_optimize(), rel=1e-6)
    assert np.abs(res.fluxes).sum() == pytest.approx(np.abs(ref.fluxes).sum(), rel=1e-5)


def test_bounds_are_restored(textbook):
    lp = HighsFluxLP(textbook, BIOMASS)
    z0 = lp.max_biomass().objective
    lp.set_bounds(lp.lb0 * 0.1, lp.ub0 * 0.1)
    assert lp.max_biomass().objective < z0
    lp.set_bounds()
    assert lp.max_biomass().objective == pytest.approx(z0)


def test_infeasible_sample_reports_status(textbook):
    lp = HighsFluxLP(textbook, BIOMASS)
    lb, ub = lp.lb0.copy(), lp.ub0.copy()
    j = lp.reaction_ids.index("ATPM")  # ATP maintenance has lb = 8.39
    ub[j] = 1.0  # lb > ub -> infeasible
    lp.set_bounds(lb, ub)
    res = lp.pfba()
    assert res.fluxes is None and res.status != "optimal"


# ----------------------------------------------------------------------------- engine
def test_eflux_uniform_expression_equals_noexpr(textbook):
    genes = sorted(g.id for g in textbook.genes)
    flat = pd.DataFrame(np.full((1, len(genes)), 5.0), columns=genes)
    e = FluxEngine(textbook, _cfg(method="eflux_pfba", eflux_quantile=1.0))
    r_flat = e.solve_reaction_expression(e.mapper.map(flat).iloc[0].to_numpy())
    n = FluxEngine(textbook, _cfg(method="pfba_noexpr"))
    r_none = n.solve_reaction_expression(np.zeros(len(textbook.reactions)))
    assert r_flat.objective == pytest.approx(r_none.objective, rel=1e-6)


def test_eflux_changes_with_expression(textbook, expr):
    e = FluxEngine(textbook, _cfg(method="eflux_pfba"))
    R = e.mapper.map(expr).to_numpy()
    res = [e.solve_reaction_expression(R[i]) for i in range(len(R))]
    objs = np.array([r.objective for r in res])
    ok = np.isfinite(objs)
    # the textbook model forces ATP maintenance (lb = 8.39), so a strongly scaled-down
    # sample can be infeasible; it must then be reported, not crash
    assert ok.sum() >= 4 and np.std(objs[ok]) > 0
    assert all(r.fluxes is None and r.status != "optimal" for r, k in zip(res, ok) if not k)


def test_samplewise_no_leakage(textbook, expr):
    """A sample's fluxes do not depend on which other samples are in the batch."""
    e = FluxEngine(textbook, _cfg(method="eflux_pfba"))
    full = e.mapper.map(expr)
    alone = e.mapper.map(expr.iloc[[3]])
    a = e.solve_reaction_expression(full.iloc[3].to_numpy()).fluxes
    b = e.solve_reaction_expression(alone.iloc[0].to_numpy()).fluxes
    assert np.allclose(a, b, atol=1e-7)


def test_gimme_keeps_biomass(textbook, expr):
    e = FluxEngine(textbook, _cfg(method="gimme", gimme_fraction=0.9))
    r = e.solve_reaction_expression(e.mapper.map(expr).iloc[0].to_numpy())
    assert r.status == "optimal"
    b = e.reaction_ids.index(BIOMASS)
    assert r.fluxes[b] >= 0.9 * e.base_biomass - 1e-6


def test_imat_runs(textbook, expr):
    e = FluxEngine(textbook, _cfg(method="imat", time_limit=30))
    r = e.solve_reaction_expression(e.mapper.map(expr).iloc[0].to_numpy())
    assert r.fluxes is not None and r.objective > 0


# ----------------------------------------------------------------------------- medium
def test_apply_medium_dict(textbook):
    m = textbook.copy()
    resolved = apply_medium(m, {"EX_glc__D_e": 10.0, "EX_o2_e": 1000.0, "EX_nh4_e": 1000.0,
                                "EX_pi_e": 1000.0, "EX_h2o_e": 1000.0, "EX_h_e": 1000.0})
    assert m.reactions.EX_glc__D_e.lower_bound == -10.0
    assert m.reactions.EX_fru_e.lower_bound == 0.0
    assert m.reactions.EX_co2_e.upper_bound == 1000.0
    assert set(resolved) == {"EX_glc__D_e", "EX_o2_e", "EX_nh4_e", "EX_pi_e", "EX_h2o_e", "EX_h_e"}
    assert m.slim_optimize() > 0


def test_unknown_medium_component(textbook):
    with pytest.raises(ValueError):
        resolve_medium(textbook, {"EX_not_real": 1.0})


# ----------------------------------------------------------------------------- runner
def test_run_batch_resume_and_contract(textbook, expr, tmp_path):
    from geynius_flux.runner import run_batch

    out = tmp_path / "flux.parquet"
    s = run_batch(expr, out, _cfg(method="eflux_pfba"), model=textbook, n_jobs=1, chunk_size=4)
    F = pd.read_parquet(out)
    st = pd.read_parquet(s.status_path)
    assert F.shape == (len(expr), len(textbook.reactions))
    assert F.index.name == "sample_id" and F.index.dtype == object
    assert set(F.dtypes) == {np.dtype("float32")}
    assert list(st.columns) == ["status", "objective", "seconds"] and (st["status"] == "optimal").all()
    # resume: drop one chunk, rerun, same result
    chunks = sorted((tmp_path / "flux.chunks").glob("chunk_*.parquet"))
    assert len(chunks) == 2
    chunks[1].unlink()
    run_batch(expr, out, _cfg(method="eflux_pfba"), model=textbook, n_jobs=1, chunk_size=4)
    pd.testing.assert_frame_equal(F, pd.read_parquet(out))
    # a changed configuration must not silently mix with old chunks
    with pytest.raises(RuntimeError):
        run_batch(expr, out, _cfg(method="eflux_pfba", or_rule="sum"), model=textbook, n_jobs=1, chunk_size=4)
    meta = json.loads((tmp_path / "flux.chunks" / "run.json").read_text())
    assert meta["config"]["method"] == "eflux_pfba"


def test_run_batch_noexpr_is_constant(textbook, expr, tmp_path):
    from geynius_flux.runner import run_batch

    out = tmp_path / "noexpr.parquet"
    run_batch(expr, out, _cfg(method="pfba_noexpr"), model=textbook, n_jobs=1, chunk_size=10)
    F = pd.read_parquet(out)
    assert np.allclose(F.to_numpy(), F.iloc[[0]].to_numpy())


# ----------------------------------------------------------------------------- features
def test_metabolic_expression_control(textbook, expr):
    X = expr.copy()
    X["UNRELATED"] = 1.0
    M = metabolic_expression(X, textbook)
    assert list(M.columns) == sorted(g.id for g in textbook.genes)
    assert M.dtypes.unique().tolist() == [np.dtype("float32")]
    assert np.allclose(M.iloc[0, 0], np.log2(1 + expr.loc["S0", M.columns[0]]), rtol=1e-6)


def test_featurizer_fit_on_train(textbook):
    subs = subsystem_map(textbook)
    rx = list(subs.index[:6])
    train = pd.DataFrame([[1, 0, 2, 5, 0, 1], [2, 0, 2, 6, 0, -1], [3, 0, 2, 7, 0, 2]], columns=rx, dtype=float)
    f = FluxFeaturizer(level="both", subsystems=subs).fit(train)
    assert rx[1] in f.blocked_ and rx[4] in f.blocked_
    assert rx[2] not in f.reactions_  # constant -> zero variance
    test = train.iloc[:1] * 10
    T = f.transform(test)
    assert all(c.startswith(("rxn:", "sub:")) for c in T.columns)
    assert T.shape[0] == 1
    agg = aggregate_subsystems(train, subs, how="sum_abs")
    assert np.allclose(agg.sum(axis=1), train.abs().sum(axis=1))


def test_manifest():
    man = manifest()
    assert man["version"] and man["facts"]["biomass_reaction"] == "MAR13082"
    assert all(len(v["sha256"]) == 64 for v in man["files"].values())


# ----------------------------------------------------------------------------- Human-GEM (optional)
HG = DEFAULT_MODEL_DIR / "Human-GEM.xml"


@pytest.mark.skipif(not HG.exists(), reason="Human-GEM not downloaded (run `geynius-flux fetch-model`)")
def test_human_gem_hams_growth():
    from geynius_flux import load_model

    assert all(verify_human_gem().values())
    m = load_model()
    eng = FluxEngine(m, FluxConfig(method="pfba_noexpr"))
    assert eng.base_biomass > 0
