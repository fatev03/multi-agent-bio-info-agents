#!/usr/bin/env python3
"""Zero support and separation screens for negative-binomial GLM contrasts.

A log-link count model has no finite interior maximum when a direction ``d`` in coefficient space
leaves every positive-count fitted mean unchanged (``X_pos @ d == 0``) and lowers at least one
zero-count mean (``X_zero @ d <= 0``, not all zero): the likelihood keeps improving along ``d``.
If such a direction also changes a contrast (``c @ d != 0``), the reported finite estimate is an
optimizer stopping point and its Wald standard error and p-value are not valid. The classic case is
a population whose libraries are all zero; with a batch term it also happens when a population is
zero in some batches and the batch coefficient can absorb the rest (e.g. zeros in every LP and ML
library of batches 1-2, positive counts only in batch 3).

``separation_screen`` solves two small linear programs per gene and contrast (maximise and minimise
``c @ d`` over the separating cone, bounded to a box) and reports ``contrast`` when the contrast moves,
``nuisance`` when separating directions exist but leave the contrast unchanged, else ``none``.
``population_zero_mask`` is the simpler per-population all-zero rule; call both on every reduced
design (e.g. leave-one-library-out refits), never reuse a full-data mask.
"""

import sys

import numpy as np
import pandas as pd
from scipy.optimize import linprog

TOL = 1e-7


def _null_space(matrix, tol=1e-10):
    if matrix.shape[0] == 0:
        return np.eye(matrix.shape[1])
    _, s, vt = np.linalg.svd(matrix)
    rank = int((s > tol * max(1.0, s.max())).sum())
    return vt[rank:].T


def separation_directions(design, zero, contrasts):
    """Classify one gene. design: n x p array; zero: boolean n-vector; contrasts: dict name -> p-vector."""
    design = np.asarray(design, dtype=float)
    zero = np.asarray(zero, dtype=bool)
    if not zero.any():
        return {name: "none" for name in contrasts}
    basis = _null_space(design[~zero])
    if basis.shape[1] == 0:
        return {name: "none" for name in contrasts}
    a_ub = design[zero] @ basis
    bounds = [(-1, 1)] * basis.shape[1]
    # Any separating direction at all: minimise sum(X_zero d) (strictly negative if one exists).
    any_sep = linprog(a_ub.sum(axis=0), A_ub=a_ub, b_ub=np.zeros(len(a_ub)), bounds=bounds, method="highs")
    separable = any_sep.status == 0 and any_sep.fun < -TOL
    out = {}
    for name, vector in contrasts.items():
        objective = np.asarray(vector, dtype=float) @ basis
        moved = False
        if separable and np.abs(objective).max() > TOL:
            for sign in (1, -1):
                res = linprog(sign * objective, A_ub=a_ub, b_ub=np.zeros(len(a_ub)), bounds=bounds, method="highs")
                if res.status == 0 and res.fun < -TOL:
                    moved = True
                    break
        out[name] = "contrast" if moved else ("nuisance" if separable else "none")
    return out


def separation_screen(counts, design, contrasts):
    """counts: features x samples DataFrame; design: samples x coefficients DataFrame (same sample order).

    Returns a DataFrame indexed by feature with one column per contrast (none / nuisance / contrast).
    """
    if list(counts.columns) != list(design.index):
        raise ValueError("Count columns and design rows must list the same samples in the same order")
    for name, vector in contrasts.items():
        if len(vector) != design.shape[1]:
            raise ValueError(f"Contrast {name} has {len(vector)} entries for {design.shape[1]} coefficients")
    if np.linalg.matrix_rank(design.to_numpy(dtype=float)) < design.shape[1]:
        raise ValueError("The design matrix is not full rank")
    matrix = design.to_numpy(dtype=float)
    zeros = counts.to_numpy() == 0
    rows = {}
    for feature, zero in zip(counts.index, zeros):
        rows[feature] = separation_directions(matrix, zero, contrasts)
    return pd.DataFrame.from_dict(rows, orient="index", columns=list(contrasts)).rename_axis(counts.index.name)


def population_zero_mask(counts, conditions, populations):
    """True for features whose counts are zero in every library of any of ``populations``."""
    conditions = pd.Series(list(conditions), index=counts.columns)
    mask = pd.Series(False, index=counts.index)
    for population in populations:
        columns = conditions.index[conditions.eq(population)]
        if len(columns) == 0:
            raise ValueError(f"No libraries left for population {population}")
        mask |= counts[columns].eq(0).all(axis=1)
    return mask


def run_self_test():
    samples = ["LP_b1", "ML_b1", "Basal_b1", "Basal_b2a", "ML_b2", "LP_b2", "Basal_b2b", "ML_b3", "LP_b3"]
    condition = ["LP", "ML", "basal", "basal", "ML", "LP", "basal", "ML", "LP"]
    batch = ["1", "1", "1", "2", "2", "2", "2", "3", "3"]
    design = pd.DataFrame({"Intercept": 1.0,
                           "batch[T.2]": [b == "2" for b in batch], "batch[T.3]": [b == "3" for b in batch],
                           "condition[T.LP]": [c == "LP" for c in condition],
                           "condition[T.ML]": [c == "ML" for c in condition]}, index=samples).astype(float)
    contrasts = {"LP_vs_basal": [0, 0, 0, 1, 0], "ML_vs_basal": [0, 0, 0, 0, 1],
                 "luminal_avg_vs_basal": [0, 0, 0, 0.5, 0.5]}

    def gene(**zeros):
        return [0 if s in zeros.get("z", ()) else 50 for s in samples]

    counts = pd.DataFrame({
        # Entrez 320116 pattern: zero in every LP and ML library of batches 1-2, positive in batch 3 only.
        "320116": gene(z=("LP_b1", "ML_b1", "ML_b2", "LP_b2")),
        "lp_all_zero": gene(z=("LP_b1", "LP_b2", "LP_b3")),
        "single_zero": gene(z=("Basal_b2a",)),
        "all_positive": gene(),
        "batch3_zero": gene(z=("ML_b3", "LP_b3")),
    }, index=samples).T.rename_axis("feature_id")
    screen = separation_screen(counts, design, contrasts)
    assert screen.loc["320116"].tolist() == ["contrast"] * 3, screen.loc["320116"]
    assert screen.loc["lp_all_zero", "LP_vs_basal"] == "contrast"
    assert screen.loc["lp_all_zero", "luminal_avg_vs_basal"] == "contrast"
    assert screen.loc["lp_all_zero", "ML_vs_basal"] == "nuisance"   # separable, but ML vs basal is not moved
    assert screen.loc["single_zero"].tolist() == ["none"] * 3
    assert screen.loc["all_positive"].tolist() == ["none"] * 3
    assert screen.loc["batch3_zero"].tolist() == ["nuisance"] * 3   # batch 3 absorbs it; contrasts unaffected
    # The simple per-population rule misses the 320116 pattern; the screen catches it.
    zero_mask = population_zero_mask(counts, condition, ["LP", "ML", "basal"])
    assert not zero_mask["320116"] and zero_mask["lp_all_zero"]
    # Leave-one-out: dropping LP_b3 makes 320116-like LP support vanish entirely -> recompute on the reduced design.
    keep = [s for s in samples if s != "LP_b3"]
    reduced = population_zero_mask(counts[keep], [c for s, c in zip(samples, condition) if s != "LP_b3"], ["LP"])
    assert reduced["320116"] and not population_zero_mask(counts, condition, ["LP"])["320116"]
    for bad, text in [(lambda: separation_screen(counts[samples[::-1]], design, contrasts), "same order"),
                      (lambda: separation_screen(counts, design, {"x": [1, 0]}), "entries"),
                      (lambda: separation_screen(counts, design.assign(dup=design["Intercept"]),
                                                 {"x": [0] * 6}), "full rank")]:
        try:
            bad()
        except ValueError as exc:
            assert text in str(exc), exc
        else:
            raise AssertionError(text)
    print("NB separation screen regression checks passed.")
    return 0


if __name__ == "__main__":
    if sys.argv[1:] == ["--self-test"]:
        raise SystemExit(run_self_test())
    raise SystemExit("Import this module, or run with --self-test")
