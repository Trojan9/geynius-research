"""Direct HiGHS linear programs for per-sample flux analysis.

COBRApy/optlang's HiGHS interface (``"hybrid"``) rebuilds the whole HiGHS model
from Python dictionaries on every solve and cannot warm-start, which costs ~0.6 s
per LP on Human-GEM. For cohort-scale runs we therefore build the LP once from the
COBRApy model and keep it inside a single :class:`highspy.Highs` instance; each
sample only changes column bounds and costs, which avoids rebuilding the model.
Benchmarks on Human-GEM showed that hot-starting from the previous sample's basis is
*slower* (2-9 s) than a cold solve with presolve (1-2 s), because E-Flux changes
almost every bound; by default the solver state is therefore cleared before each
solve (``warm_start=False``).

The LP uses the same irreversible split as COBRApy's pFBA: every reaction flux
``v_j = p_j - q_j`` with ``p_j, q_j >= 0``,

    S (p - q) = 0
    max(0, lb_j) <= p_j <= max(0, ub_j),   max(0, -ub_j) <= q_j <= max(0, -lb_j)

so ``sum_j (p_j + q_j)`` equals ``sum_j |v_j|`` at any optimum of a minimisation.
Results are cross-checked against ``cobra.flux_analysis.pfba`` in the tests.
"""

from __future__ import annotations

from dataclasses import dataclass

import cobra
import highspy
import numpy as np
from cobra.util.array import create_stoichiometric_matrix

INF = highspy.kHighsInf


@dataclass
class LPResult:
    """Outcome of one solve: HiGHS model status string, objective value and fluxes."""

    status: str
    objective: float
    fluxes: np.ndarray | None  # length n_reactions, or None if not optimal


def _status_name(h: highspy.Highs) -> str:
    s = h.modelStatusToString(h.getModelStatus()).lower()
    return {"optimal": "optimal", "infeasible": "infeasible", "time limit reached": "time_limit"}.get(s, s)


class HighsFluxLP:
    """Reusable HiGHS LP over a COBRApy model (irreversible split, warm-started).

    Parameters
    ----------
    model:
        COBRApy model with the medium already applied. Its reaction bounds become
        the *base* bounds; per-sample bounds are set with :meth:`set_bounds`.
    biomass:
        Reaction ID of the biomass objective.
    threads:
        HiGHS threads (use 1 when running one process per core).
    time_limit:
        Seconds per solve (``None`` = unlimited); relevant for the iMAT MILP.
    mip_rel_gap:
        Relative MIP gap for iMAT.
    warm_start:
        Keep the previous basis between solves (default off; see module docstring).
    """

    def __init__(
        self,
        model: cobra.Model,
        biomass: str,
        threads: int = 1,
        time_limit: float | None = None,
        mip_rel_gap: float = 1e-3,
        warm_start: bool = False,
    ):
        self.warm_start = warm_start
        self.reaction_ids = [r.id for r in model.reactions]
        self.n = n = len(self.reaction_ids)
        self.b = self.reaction_ids.index(biomass)
        self.lb0 = np.array([r.lower_bound for r in model.reactions], dtype=float)
        self.ub0 = np.array([r.upper_bound for r in model.reactions], dtype=float)
        S = create_stoichiometric_matrix(model, array_type="lil")
        import scipy.sparse as sp

        S = sp.csc_matrix(S, dtype=float)
        m = S.shape[0]
        A = sp.hstack([S, -S]).tocsr()
        bio_row = sp.csr_matrix(([1.0, -1.0], ([0, 0], [self.b, n + self.b])), shape=(1, 2 * n))
        A = sp.vstack([A, bio_row]).tocsc()
        self.m = m
        self.bio_row = m  # row index of the biomass-floor constraint

        h = highspy.Highs()
        h.setOptionValue("output_flag", False)
        h.setOptionValue("threads", int(threads))
        h.setOptionValue("mip_rel_gap", float(mip_rel_gap))
        if time_limit:
            h.setOptionValue("time_limit", float(time_limit))
        lp = highspy.HighsLp()
        lp.num_col_ = 2 * n
        lp.num_row_ = m + 1
        lp.col_cost_ = np.zeros(2 * n)
        plo, phi, qlo, qhi = self._split(self.lb0, self.ub0)
        lp.col_lower_ = np.concatenate([plo, qlo])
        lp.col_upper_ = np.concatenate([phi, qhi])
        lp.row_lower_ = np.concatenate([np.zeros(m), [-INF]])
        lp.row_upper_ = np.concatenate([np.zeros(m), [INF]])
        lp.a_matrix_.format_ = highspy.MatrixFormat.kColwise
        lp.a_matrix_.start_ = A.indptr.astype(np.int32)
        lp.a_matrix_.index_ = A.indices.astype(np.int32)
        lp.a_matrix_.value_ = A.data
        lp.sense_ = highspy.ObjSense.kMinimize
        h.passModel(lp)
        self.h = h
        self._all_cols = np.arange(2 * n, dtype=np.int32)
        self.cur_lb = self.lb0.copy()
        self.cur_ub = self.ub0.copy()

    # ------------------------------------------------------------------ helpers
    @staticmethod
    def _split(lb: np.ndarray, ub: np.ndarray):
        return np.maximum(0, lb), np.maximum(0, ub), np.maximum(0, -ub), np.maximum(0, -lb)

    def set_bounds(self, lb: np.ndarray | None = None, ub: np.ndarray | None = None) -> None:
        """Set reaction flux bounds (``None`` restores the base bounds)."""
        lb = self.lb0 if lb is None else np.asarray(lb, dtype=float)
        ub = self.ub0 if ub is None else np.asarray(ub, dtype=float)
        plo, phi, qlo, qhi = self._split(lb, ub)
        self.h.changeColsBounds(
            2 * self.n, self._all_cols, np.concatenate([plo, qlo]), np.concatenate([phi, qhi])
        )
        self.cur_lb, self.cur_ub = lb, ub

    def _set_cost(self, cost: np.ndarray) -> None:
        self.h.changeColsCost(2 * self.n, self._all_cols, np.asarray(cost, dtype=float))

    def _set_biomass_floor(self, value: float) -> None:
        self.h.changeRowBounds(self.bio_row, float(value), INF)

    def _run(self) -> tuple[str, float, np.ndarray | None]:
        if not self.warm_start:
            self.h.clearSolver()
        self.h.run()
        status = _status_name(self.h)
        if status != "optimal":
            # A MILP that hit the time limit with an incumbent still has a solution.
            info = self.h.getInfo()
            if not (status == "time_limit" and info.primal_solution_status == 2):
                return status, float("nan"), None
        x = np.asarray(self.h.getSolution().col_value)
        return status, float(self.h.getInfo().objective_function_value), x

    def _fluxes(self, x: np.ndarray) -> np.ndarray:
        return x[: self.n] - x[self.n : 2 * self.n]

    # ------------------------------------------------------------------ problems
    def max_biomass(self) -> LPResult:
        """FBA: maximise biomass under the current bounds."""
        self._set_biomass_floor(-INF)
        cost = np.zeros(2 * self.n)
        cost[self.b] = -1.0
        cost[self.n + self.b] = 1.0
        self._set_cost(cost)
        status, obj, x = self._run()
        if x is None:
            return LPResult(status, obj, None)
        return LPResult(status, -obj, self._fluxes(x))

    def pfba(self, fraction_of_optimum: float = 1.0) -> LPResult:
        """Parsimonious FBA (Lewis et al. 2010).

        Stage 1 maximises biomass (``z*``); stage 2 minimises ``sum |v|`` subject to
        ``v_biomass >= fraction_of_optimum * z*``. The returned objective is ``z*``.
        """
        fba = self.max_biomass()
        if fba.fluxes is None:
            return fba
        z = fba.objective
        floor = fraction_of_optimum * z - 1e-9 * max(1.0, abs(z))
        self._set_biomass_floor(floor)
        self._set_cost(np.ones(2 * self.n))
        status, _, x = self._run()
        self._set_biomass_floor(-INF)
        if x is None:
            return LPResult(f"pfba_{status}", z, None)
        return LPResult(status, z, self._fluxes(x))

    def gimme(self, penalty: np.ndarray, biomass_floor: float, tol: float = 1e-6) -> LPResult:
        """GIMME (Becker & Palsson 2008) with a parsimonious tie-break.

        Stage 1: ``min sum_j c_j |v_j|`` s.t. ``v_biomass >= biomass_floor``.
        Stage 2: among those optima (``sum c|v| <= score (1+tol)``), ``min sum |v|``.
        ``penalty`` (length n, >= 0) holds ``c_j``. The returned objective is the
        inconsistency score of stage 1.
        """
        c = np.nan_to_num(np.asarray(penalty, dtype=float), nan=0.0)
        self._set_biomass_floor(biomass_floor)
        self._set_cost(np.concatenate([c, c]))
        status, score, x = self._run()
        if x is None:
            self._set_biomass_floor(-INF)
            return LPResult(status, score, None)
        nz = np.flatnonzero(c > 0)
        idx = np.concatenate([nz, nz + self.n]).astype(np.int32)
        val = np.concatenate([c[nz], c[nz]])
        row_added = False
        if len(idx):
            self.h.addRow(-INF, score * (1 + tol) + tol, len(idx), idx, val)
            row_added = True
        self._set_cost(np.ones(2 * self.n))
        status2, _, x2 = self._run()
        if row_added:
            self.h.deleteRows(1, np.array([self.h.getNumRow() - 1], dtype=np.int32))
        self._set_biomass_floor(-INF)
        if x2 is None:  # fall back to the stage-1 solution
            return LPResult(status, score, self._fluxes(x))
        return LPResult(status, score, self._fluxes(x2))

    def imat(self, high: np.ndarray, low: np.ndarray, epsilon: float = 1.0) -> LPResult:
        """iMAT (Shlomi et al. 2008) as a MILP over the current bounds.

        ``high``/``low`` are boolean masks over reactions. For each highly expressed
        reaction, binaries ``y+`` / ``y-`` reward carrying flux ``>= epsilon`` forward
        or ``<= -epsilon`` backward; for each lowly expressed reaction a binary ``y``
        rewards ``v = 0``. Objective: maximise ``sum y``. Returns the number of
        satisfied reactions as objective and the MILP flux solution.
        """
        n = self.n
        lb, ub = self.cur_lb, self.cur_ub
        hi = np.flatnonzero(high)
        lo = np.flatnonzero(low)
        hi_f = hi[ub[hi] >= epsilon]  # forward activation possible
        hi_r = hi[lb[hi] <= -epsilon]  # reverse activation possible
        new_cols = len(hi_f) + len(hi_r) + len(lo)
        if new_cols == 0:
            return self.max_biomass()
        base_cols = self.h.getNumCol()
        base_rows = self.h.getNumRow()
        self.h.addCols(new_cols, -np.ones(new_cols), np.zeros(new_cols), np.ones(new_cols), 0,
                       np.array([], dtype=np.int32), np.array([], dtype=np.int32), np.array([]))
        self.h.changeColsIntegrality(
            new_cols,
            np.arange(base_cols, base_cols + new_cols, dtype=np.int32),
            np.array([highspy.HighsVarType.kInteger] * new_cols),
        )
        # zero out the flux-cost part (pure iMAT objective; binaries have cost -1)
        self.h.changeColsCost(2 * n, self._all_cols, np.zeros(2 * n))
        self._set_biomass_floor(-INF)
        rows_lo, rows_hi, starts, idx, val = [], [], [], [], []

        def add(lo_, hi_, cols, coefs):
            starts.append(len(idx))
            rows_lo.append(lo_)
            rows_hi.append(hi_)
            idx.extend(cols)
            val.extend(coefs)

        k = base_cols
        for j in hi_f:  # p - q - (eps - lb) y >= lb
            add(lb[j], INF, [j, n + j, k], [1.0, -1.0, -(epsilon - lb[j])])
            k += 1
        for j in hi_r:  # p - q + (ub + eps) y <= ub
            add(-INF, ub[j], [j, n + j, k], [1.0, -1.0, ub[j] + epsilon])
            k += 1
        for j in lo:  # lb(1-y) <= v <= ub(1-y)
            add(lb[j], INF, [j, n + j, k], [1.0, -1.0, lb[j]])
            add(-INF, ub[j], [j, n + j, k], [1.0, -1.0, ub[j]])
            k += 1
        self.h.addRows(
            len(rows_lo), np.array(rows_lo), np.array(rows_hi), len(idx),
            np.array(starts, dtype=np.int32), np.array(idx, dtype=np.int32), np.array(val),
        )
        try:
            status, obj, x = self._run()
            info = self.h.getInfo()
            #: MIP diagnostics of the last iMAT solve (objective is -sum y in HiGHS).
            self.last_mip = {"gap": float(info.mip_gap), "dual_bound": -float(info.mip_dual_bound),
                             "nodes": int(info.mip_node_count), "n_binaries": int(new_cols),
                             "max_possible": int(len(hi) + len(lo))}
        finally:
            n_new_rows = self.h.getNumRow() - base_rows
            self.h.deleteRows(n_new_rows, np.arange(base_rows, base_rows + n_new_rows, dtype=np.int32))
            self.h.deleteCols(new_cols, np.arange(base_cols, base_cols + new_cols, dtype=np.int32))
        if x is None:
            return LPResult(status, obj, None)
        return LPResult(status, -obj, self._fluxes(x))
