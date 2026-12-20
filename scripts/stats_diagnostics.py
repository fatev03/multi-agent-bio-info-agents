#!/usr/bin/env python3
"""Read-only input audits. See .claude/agents/stats-specialist.md for layouts and thresholds."""
import argparse
import csv
from dataclasses import dataclass
from itertools import combinations
import json
from pathlib import Path
import tempfile
import warnings

import numpy as np
import pandas as pd
from scipy import sparse, stats

ROOT = Path(__file__).resolve().parents[1]


def require(ok, message):
    if not ok:
        raise ValueError(message)


def ids(seq, label):
    values = pd.Index(seq)
    require(len(values) and not values.hasnans, f"Missing {label}")
    values = values.astype(str)
    require(values.is_unique and all(s.strip() == s and s for s in values), f"Invalid or duplicate {label}")
    return values


def table(path, metadata=False):
    if path.suffix == ".parquet":
        data = pd.read_parquet(path)
        if not metadata and isinstance(data.index, pd.RangeIndex):
            data = data.set_index(data.columns[0])
    else:
        require(path.suffix in (".csv", ".tsv"), f"Unsupported file {path}")
        sep = "," if path.suffix == ".csv" else "\t"
        with path.open(encoding="utf-8-sig", newline="") as stream:
            header = next(csv.reader(stream, delimiter=sep))
        ids(header if metadata else header[1:], "columns")
        require(len(set(header)) == len(header), "Duplicate column")
        data = pd.read_csv(path, sep=sep, dtype=str, keep_default_na=False)
        if not metadata:
            data = data.set_index(data.columns[0])
    if metadata:
        return data
    data.index = ids(data.index, "features")
    data.columns = ids(data.columns, "matrix IDs")
    data = data.replace(["", "NA", "NaN", "nan", "N/A", "null"], np.nan).astype(float)
    require(not np.isinf(data.values).any(), "Infinite measurements")
    return data


def align(obs, metadata, cells=False, subset=False):
    choices = ("cell_id", "sample_id") if cells else ("sample_id", "donor", "unit")
    for col in choices:
        if col not in metadata:
            continue
        keys = metadata[col].astype(str)
        if set(obs) <= set(keys) and (subset or len(obs) == len(keys)):
            frame = metadata.set_index(ids(keys, col)).loc[obs].copy()
            return frame
    raise ValueError("Metadata IDs must match the matrix, with one row per observation")


def canonical_meta(meta, unit=None):
    meta = meta.copy()
    if unit:
        require(unit in meta, f"Missing unit column {unit}")
        meta["donor"] = meta[unit]
    elif "donor" not in meta:
        meta["donor"] = meta.get("unit", meta.get("donor_id", meta.index))
    for col in ("donor", "condition", "batch", "cell_type"):
        if col in meta:
            v = meta[col].astype("string")
            require(v.notna().all() and (v.str.strip() == v).all()
                    and not v.str.lower().isin(["", "na", "nan", "null", "none"]).any(), f"Incomplete {col}")
            meta[col] = v.astype(str)
    return meta


@dataclass
class View:
    name: str
    x: pd.DataFrame  # features x samples, or features x donor for single-cell data
    meta: pd.DataFrame
    cells: dict | None = None
    depth: pd.Series | None = None
    modality: str = ''
    allow_missing: bool = False
    donor_level: bool = False  # an exported integration view: cell-level weights never apply


def rho(a, b):
    a, b = np.asarray(a), np.asarray(b)
    ok = np.isfinite(a) & np.isfinite(b)
    if ok.sum() < 3 or np.ptp(a[ok]) == 0 or np.ptp(b[ok]) == 0:
        return None
    return float(stats.spearmanr(a[ok], b[ok]).statistic)


def coupling(signal, missing, depth, dropout):
    signal = np.asarray(signal)
    missing = np.asarray(missing)
    rate = float(missing.mean())
    valid = np.isfinite(signal)
    signal, missing = signal[valid], missing[valid]
    require(len(signal), "No observed feature intensities")
    low = signal <= np.quantile(signal, .25)
    high = signal >= np.quantile(signal, .75)
    return {"signal_rho": rho(signal, missing), "depth_rho": rho(depth, dropout),
            "low_minus_high_dropout": float(missing[low].mean() - missing[high].mean()),
            "missing_or_zero_fraction": rate, "no_signal_features": int((~valid).sum())}


def single_view(name, data, meta):
    require("donor" in meta and "cell_type" in meta, "Single-cell obs needs donor and cell_type")
    features = ids(data.var_names, "features")
    x = sparse.csr_matrix(data.layers.get("counts", data.X), dtype=float, copy=True)
    require(np.isfinite(x.data).all() and (x.data >= 0).all(), "Use nonnegative finite cell counts")
    x.eliminate_zeros()
    donors = pd.Index(sorted(meta.donor.unique()), name="donor")
    indices = donors.get_indexer(meta.donor)
    membership = sparse.csr_matrix((np.ones(len(meta)), (indices, np.arange(len(meta)))),
                                   shape=(len(donors), len(meta)))
    counts = np.bincount(indices)
    pb = pd.DataFrame((membership @ x).toarray().T, index=features, columns=donors)
    group = meta.groupby("donor", sort=True)
    for field in ("condition", "batch"):
        if field in meta:
            require(group[field].nunique().max() == 1, f"{field} varies within donor")
    donor_meta = group.first().reindex(donors)
    donor_meta["donor"] = donors
    sorted_n = np.sort(counts)
    gini = np.dot(2*np.arange(1, len(counts)+1)-len(counts)-1, sorted_n)/(len(counts)*counts.sum())
    coverage = {}
    for kind, idx in meta.groupby("cell_type").indices.items():
        subset = membership[:, idx] @ x[idx]
        n = np.bincount(indices[idx], minlength=len(counts))
        present = n > 0
        groups = {}
        if "condition" in meta:
            groups = donor_meta.condition[present].value_counts().reindex(
                sorted(donor_meta.condition.unique()), fill_value=0).to_dict()
        observed = subset[present]
        expressed = observed.getnnz(axis=0) > 0
        coverage[kind] = {"donors": int(present.sum()), "by_condition": groups,
                          "cells_per_donor": dict(zip(donors, n.tolist())),
                          "min_cells_present": int(n[present].min()),
                          "pseudobulk_zero_fraction": 1-observed.nnz/observed.shape[0]/max(1, expressed.sum()),
                          "silent_features": int((~expressed).sum())}
    detected = x.getnnz(axis=0)
    # Avoid creating an association mechanically by averaging in the absent values.
    signal = np.divide(x.sum(axis=0).A1, detected, out=np.full(x.shape[1], np.nan), where=detected > 0)
    cells = {"per_donor": dict(zip(donors, counts.tolist())), "min_cells": int(min(counts)),
             "max_min_ratio": float(max(counts)/min(counts)), "gini": float(gini), "coverage": coverage,
             "coupling": coupling(signal, 1-detected/x.shape[0],
                                  x.sum(axis=1).A1, 1-x.getnnz(axis=1)/x.shape[1])}
    return View(name, pb, donor_meta, cells, pb.sum())


def read_views(name, path, metadata=None, unit=None, subset=False):
    extra = table(metadata, True) if metadata else None
    if path.suffix not in (".h5ad", ".h5mu"):
        x = table(path)
        frame = align(x.columns, extra, subset=subset) if extra is not None else pd.DataFrame(index=x.columns)
        return [View(name, x, canonical_meta(frame, unit),
                     donor_level=path.with_name(path.stem + ".view.json").is_file())]
    if path.suffix == ".h5ad":
        import anndata as ad
        data = ad.read_h5ad(path)
        mods, shared = {name: data}, data.obs
    else:
        import mudata as md
        with md.set_options(pull_on_update=False), warnings.catch_warnings():
            warnings.filterwarnings("ignore", message="The HDF5 file was not created by muon/mudata.*")
            mu = md.read_h5mu(path)
        mods = {f"{name}.{key}": val for key, val in mu.mod.items()}
        shared = mu.obs
    require(len(mods) > 0 and unit != "cell_id", "Supply cell data and a biological unit distinct from cell_id")
    index = ids(shared.index, "cell IDs")
    frames = [shared]
    for obj in mods.values():
        require(set(ids(obj.obs_names, "cell IDs")) == set(index), "Unpaired modalities")
        frames.append(obj.obs.loc[index])
    if extra is not None:
        key = unit or "donor"
        donor = next((f[key].astype(str) for f in frames if key in f), None)
        if donor is not None and key in extra and "cell_id" not in extra and extra[key].is_unique:
            keys = set(extra[key].astype(str))
            require(set(donor) <= keys and (subset or set(donor) == keys),
                    "Donor metadata differs from cell annotations")
            joined = extra.set_index(ids(extra[key], key)).loc[donor].set_axis(index)
            frames.append(joined)
        else:
            frames.append(align(index, extra, cells=True))
    obs = pd.DataFrame(index=index)
    for f in frames:
        for col in sorted(set(f) & {"donor", "cell_type", "batch", "condition", "cell_id", "unit", unit}):
            values = f[col].astype("string")
            require(col not in obs or obs[col].equals(values), f"Conflicting {col} across annotations")
            obs[col] = values
    if "cell_id" in obs:
        require(index.equals(pd.Index(obs.cell_id.astype(str))), "Cell ID and index differ")
    require((unit or "donor") in obs or (not unit and "unit" in obs), "Missing donor identifiers")
    obs = canonical_meta(obs, unit)
    return [single_view(key, data, obs.loc[data.obs_names]) for key, data in mods.items()]


def association(a, b):
    tab = pd.crosstab(np.asarray(a), np.asarray(b))
    result = {"table": tab.to_dict(), "test": None, "p": None, "cramers_v": None}
    if min(tab.shape) < 2:
        return result
    chi, p, _, expected = stats.chi2_contingency(tab, correction=False)
    v = np.sqrt(chi/(tab.values.sum() * (min(tab.shape)-1)))
    fisher = tab.shape == (2, 2)
    result.update(test="Fisher exact" if fisher else "Pearson chi-square",
                  p=float(stats.fisher_exact(tab).pvalue if fisher else p), cramers_v=float(v),
                  min_expected=float(expected.min()))
    return result


def acquisition_audit(meta, contrast=None):
    """Audit the recorded sequence, never the order of metadata rows."""
    columns = [k for k in ("acquisition_order", "injection_timestamp") if k in meta]
    if not columns:
        return {"status": "UNAVAILABLE", "aliased": False, "columns": [],
                "message": "Acquisition order was not supplied. Order confounding cannot be assessed."}
    ranks = []
    for key in columns:
        if key == "acquisition_order":
            values = pd.to_numeric(meta[key], errors="raise")
            require(np.isfinite(values).all(), "Nonfinite acquisition order")
        else:
            values = pd.to_datetime(meta[key], format="ISO8601", utc=True, errors="raise")
        require(values.notna().all() and values.is_unique, f"Supply complete, unique {key} values")
        ranks.append(values.rank().astype(int))
    require(len(ranks) == 1 or ranks[0].equals(ranks[1]), "Acquisition order disagrees with timestamps")
    order = ranks[0]
    # A median injection rank per donor and condition avoids counting technical repeats as pairs.
    grouped = order.groupby([meta.donor, meta.condition]).median().unstack()
    pairs = ([(contrast["denominator"], contrast["numerator"])] if contrast else
             combinations(sorted(meta.condition.unique()), 2))
    results, alerts = [], []
    for a, b in pairs:
        first, second = order[meta.condition == a], order[meta.condition == b]
        require(len(first) and len(second), "Missing contrast group for acquisition audit")
        separate = bool(first.max() < second.min() or second.max() < first.min())
        # Descriptive rank-biserial effect only. Paired injections are not independent.
        n = len(second)
        u = pd.concat([first, second]).rank().loc[second.index].sum() - n*(n+1)/2
        delta = float(2*u/(len(first)*n)-1)
        diffs = (grouped[b] - grouped[a]).dropna()
        later, earlier = int((diffs > 0).sum()), int((diffs < 0).sum())
        fixed = len(diffs) >= 2 and max(later, earlier) == len(diffs)
        if separate:
            x, y = (a, b) if delta > 0 else (b, a)
            alerts.append(f"All {x} injections preceded all {y} injections.")
        if fixed:
            x, y = (a, b) if later else (b, a)
            alerts.append(f"Fixed paired order across all {len(diffs)} donor pairs, with {x} before {y}.")
        results.append({"reference": a, "comparison": b, "complete_separation": separate,
                        "rank_biserial": delta, "paired_donors": len(diffs), "comparison_later": later,
                        "comparison_earlier": earlier, "fixed_pair_order": fixed})
    message = ("Acquisition-order aliasing. " + " ".join(alerts) +
               " The contrast cannot separate condition from acquisition effects." if alerts else
               "No complete order separation or fixed sequence across two or more donor pairs detected.")
    return {"columns": columns, "status": "ALIAS" if alerts else "CHECKED", "aliased": bool(alerts),
            "comparisons": results, "message": message}


def design_stats(m, paired=False):
    terms = ["condition"] + (["batch"] if "batch" in m else [])
    if paired:
        terms.append("donor")
    design = pd.get_dummies(m[terms], drop_first=True, dtype=float)
    design.insert(0, "intercept", 1.)
    rank = np.linalg.matrix_rank(design)
    return {"rank": int(rank), "columns": design.shape[1], "residual_df": int(len(m) - rank)}


def confounding(meta, flag):
    require("condition" in meta, "raw-qc requires condition metadata")
    # Fixed pairs need a within-donor comparison. Repeated injections of the same
    # donor in the same condition still block independent-sample inference.
    m = meta.drop_duplicates(["donor", "condition"])
    paired = not m.donor.is_unique
    if len(m) != len(meta):
        flag("REPEATED_DONOR", "BLOCK", "Resolve repeated measurements with a declared donor block.")
    counts = m.condition.value_counts()
    result = {"donors": m.donor.nunique(), "donor_block": paired, "donors_per_condition": counts.to_dict(),
              **design_stats(m, paired)}
    df = result["residual_df"]
    if len(counts) < 2 or counts.min() < 2 or df <= 0:
        flag("NO_REPLICATION", "BLOCK", "Need replicated groups and positive donor residual df.")
    elif df <= 3 or counts.min() <= 2:
        flag("SMALL_SAMPLE", "WARN", "Review donor df and dispersion sensitivity.")
    if "batch" in m:
        result["batch"] = association(m.batch, m.condition)
        if result["rank"] < result["columns"]:
            flag("BATCH_CONFOUNDED", "BLOCK", "Condition and batch are aliased.")
        elif (result["batch"]["cramers_v"] or 0) >= .5:
            flag("BATCH_ASSOCIATION", "WARN", "Check batch adjustment and within-batch contrasts.")
    else:
        result["batch"] = None
        if result["rank"] < result["columns"]:
            flag("DONOR_CONFOUNDED", "BLOCK", "The paired donor design is rank deficient.")
    return result


def offsets(z, flag):
    """On the log2 scale compare centering offsets and local quantile corrections."""
    complete = z.dropna().to_numpy()
    median = z.median().to_numpy()
    median -= np.median(median)
    if len(complete) < 3 or not np.isfinite(median).all():
        flag("OFFSET_UNAVAILABLE", "WARN", "Too few complete features for normalization comparison.")
        return {"complete_features": len(complete)}
    ratio = np.median(complete - complete.mean(axis=1, keepdims=True), axis=0)
    ratio -= np.median(ratio)
    target = np.sort(complete, axis=0).mean(axis=1)
    # Average target ranks across ties. Offsets are subtracted, including for quantiles.
    correction = np.empty_like(complete)
    for j, column in enumerate(complete.T):
        _, ix, sizes = np.unique(column, return_inverse=True, return_counts=True)
        reference = np.add.reduceat(target, np.r_[0, sizes.cumsum()[:-1]]) / sizes
        correction[:, j] = column - reference[ix]
    q = np.median(correction, axis=0)
    q -= np.median(q)
    local = np.ptp(correction - ratio, axis=1)
    discrepancy = max(float(np.ptp(median-ratio)), float(np.ptp(q-ratio)))
    tail = float(np.quantile(local, .95))
    if discrepancy >= .25 or tail >= .5:
        flag("COMPOSITION_SHIFT", "WARN", "Compare stable controls and rank-dependent normalization offsets.")
    return {"complete_features": len(complete), "median": median.tolist(), "median_ratio": ratio.tolist(),
            "quantile_median": q.tolist(), "max_offset_range": discrepancy, "local_range_p95": tail,
            "sample_order": z.columns.tolist()}


def raw(view, scale, flag):
    x = view.x
    linear = scale == "linear" or view.cells is not None
    if linear:
        require(not (x < 0).any().any(), "Negative values require --scale log2")
        z = np.log2(x.where(x > 0))
        signal = x.where(x > 0).mean(axis=1)
        depth = x.sum()
    else:
        z = x
        signal, depth = z.mean(axis=1), z.median()
    require(z.count().min() > 0, "Empty library")
    zero = z.isna()
    missing = coupling(signal, zero.mean(axis=1), depth, zero.mean())
    if view.cells:
        missing = view.cells["coupling"]
    if (missing["signal_rho"] or 0) <= -.5 and missing["low_minus_high_dropout"] >= .2:
        flag("LOW_SIGNAL_TRUNCATION", "WARN", "Assess detection loss across intensity strata.")
    if (missing["depth_rho"] or 0) <= -.6:
        flag("DEPTH_DROPOUT", "WARN", "Check library-depth dependence.")
    design = confounding(view.meta, flag)
    order = acquisition_audit(view.meta)
    if order["aliased"]:
        flag("ACQUISITION_ORDER_ALIAS", "WARN", order["message"])
    # Estimate dispersion within condition, avoiding pure group-mean shifts.
    centered = z.subtract(z.median(), axis=1)
    group = centered.T.groupby(view.meta.condition)
    resid = centered.T - group.transform("mean")
    df = resid.count() - group.count().gt(0).sum()
    variance = resid.pow(2).sum()/df.where(df > 0)
    ok = (variance > 1e-12) & (df >= 2)
    means = centered.mean(axis=1)[ok]
    slope = None
    if ok.sum() >= 5 and means.max()-means.min() > 1e-8:
        slope = float(stats.linregress(means, np.log2(variance[ok])).slope)
        if abs(slope) >= .35:
            flag("MEAN_VARIANCE", "WARN", "Inspect residual variance trend and variance moderation.")
    if view.cells:
        c = view.cells
        if c["min_cells"] < 20 or c["max_min_ratio"] >= 5 or c["gini"] >= .4:
            flag("DONOR_IMBALANCE", "WARN", "Review cell retention by donor.")
        for kind, record in c["coverage"].items():
            units = [donor for donor, n in record["cells_per_donor"].items() if n]
            fit = design_stats(view.meta.loc[units])
            record.update(fit)
            if min(record["by_condition"].values()) < 2:
                flag("TYPE_UNREPLICATED", "BLOCK", f"Exclude or redesign type {kind}.")
            elif fit["rank"] < fit["columns"] or fit["residual_df"] <= 0:
                flag("TYPE_CONFOUNDED", "BLOCK", f"Resolve the donor design for {kind}.")
            elif fit["residual_df"] <= 3 and design["residual_df"] > 3:
                flag("TYPE_SMALL_SAMPLE", "WARN", f"Review limited donor df for {kind}.")
            if record["pseudobulk_zero_fraction"] >= .5 or record["min_cells_present"] < 10:
                flag("SPARSE_PSEUDOBULK", "WARN", f"Check coverage and inference for {kind}.")
    return {"features": len(x), "design": design, "acquisition_order": order, "offsets_log2": offsets(z, flag),
            "dropout": missing, "log2_variance_slope": slope, "slope_features": int(ok.sum()),
            "single_cell": view.cells}


def selection(view, matched, flag, scale):
    mask = view.meta.index.isin(matched)
    result = {"matched": int(mask.sum()), "dropped": int((~mask).sum())}
    if not mask.any() or mask.all():
        return result
    if "condition" in view.meta:
        labels = view.meta.condition
        result["condition"] = association(labels, np.where(mask, "matched", "dropped"))
        a, b = [labels[m].value_counts(normalize=True) for m in (mask, ~mask)]
        gap = float(a.subtract(b, fill_value=0).abs().max())
        result["max_condition_gap"] = gap
        if gap >= .25:
            flag("OVERLAP_CONDITION", "WARN", "Matched and dropped donors differ in condition mix.")
    else:
        flag("NO_OVERLAP_CONDITION", "WARN", "Supply conditions to evaluate overlap selection.")
    if "depth" in view.meta:
        depth = view.meta.depth.astype(float)
        source = "metadata"
    elif view.depth is not None:
        depth, source = view.depth, "cell library total"
    elif scale == "linear" and not (view.x < 0).any().any():
        depth, source = view.x.sum(), "observed total"
    else:
        depth, source = view.x.median(), "median signal proxy"
    require(np.isfinite(depth).all(), "Nonfinite depth")
    x, y = depth[mask], depth[~mask]
    sd = depth.std()
    gap = float((x.mean()-y.mean())/sd) if sd > 0 else 0.
    result["depth"] = {"source": source, "matched_median": float(x.median()), "dropped_median": float(y.median()),
                       "standardized_difference": gap,
                       "mann_whitney_p": float(stats.mannwhitneyu(x, y, method="asymptotic").pvalue)}
    if abs(gap) >= .5:
        flag("OVERLAP_DEPTH", "WARN", "Matched and dropped donors differ in depth or signal.")
    return result


def leverage(x):
    # Median-centered distances on the supplied scale. A single extreme donor
    # should not inflate its own reference center or dispersion.
    distance = np.sqrt(x.sub(x.median(axis=1), axis=0).pow(2).mean(axis=0))
    med = distance.median()
    mad = (distance-med).abs().median()
    cutoff = max(1.5*med, med+3.5*1.4826*mad)
    return {"rms": distance.to_dict(), "cutoff": float(cutoff),
            "outliers": sorted(distance.index[distance > cutoff])}


def wnn(path, flag):
    weights = table(path, True)
    ids(weights["cell_id"], "WNN cell IDs")
    cols = [c for c in weights if c.lower().endswith((".weight", "_weight"))]
    require(len(cols) >= 2, "Supply at least two modality weight columns")
    w = weights[cols].astype(float)
    require(((w >= 0) & (w <= 1)).all().all() and np.allclose(w.sum(axis=1), 1, atol=1e-5),
            "WNN weights must be finite probabilities summing to one")
    if w.median().max() > .95:
        flag("WNN_COLLAPSE", "WARN", "Inspect modality quality and compare single-view neighborhoods.")
    return {"cells": len(w), "median": w.median().to_dict(), "fraction_over_095": (w > .95).mean().to_dict()}


def integrate(views, scale, paired, weights, report):
    require(len(views) >= 2, "Supply at least two views")
    conditions = {}
    for view in views:
        units = ids(view.meta.donor, "donor IDs (aggregate or explicitly resolve repeated samples)")
        view.meta.index = view.x.columns = units
        if view.depth is not None:
            view.depth.index = units
            # Keep cell yield out of variance comparisons. Report it separately.
            view.x = view.x.divide(pd.Series(view.cells["per_donor"]))
        if paired and "condition" in view.meta:
            for donor, condition in view.meta.condition.items():
                require(conditions.setdefault(donor, condition) == condition, "Inconsistent condition for matched donor")
    shared = sorted(set.intersection(*(set(v.x.columns) for v in views))) if paired else []
    report["matched_donors"] = shared
    report["paired"] = paired
    if paired and len(shared) < 3:
        finding(report, "all", "INSUFFICIENT_OVERLAP", "BLOCK", "Fewer than three shared donors.")
    outlier_views = {}
    for view in views:
        def flag(code, severity, detail):
            finding(report, view.name, code, severity, detail)
        x = view.x.loc[:, shared] if len(shared) >= 2 else view.x
        require(x.shape[1] >= 2 and x.count().min() > 0, "Need two usable donor profiles per view")
        variance = x.var(axis=1, ddof=1).dropna()
        total = float(variance.sum())
        if total <= 0:
            flag("CONSTANT_VIEW", "BLOCK", "No usable variance.")
        if len(variance) < len(x):
            flag("SPARSE_VIEW", "WARN", "Some features have fewer than two observations.")
        lev = leverage(x)
        if lev["outliers"]:
            flag("DONOR_LEVERAGE", "WARN", "Refit after leaving out each high-distance donor in turn.")
            for donor in lev["outliers"]:
                outlier_views.setdefault(donor, []).append(view.name)
        report["views"][view.name] = {"features": len(x), "variable_features": int((variance > 0).sum()),
            "variance_donors": x.shape[1], "total_variance": total, "leverage": lev,
            "overlap": selection(view, shared, flag, scale) if paired else None}
    if paired:
        report["multi_view_outliers"] = {k: v for k, v in outlier_views.items() if len(v) > 1}
    for key, code in [("features", "FEATURE_DOMINANCE"), ("total_variance", "VARIANCE_DOMINANCE")]:
        values = {k: v[key] for k, v in report["views"].items()}
        ratio = max(values.values())/min(values.values()) if min(values.values()) > 0 else None
        report[key+"_ratio"] = ratio
        if ratio is not None and ratio >= 10:
            finding(report, max(values, key=values.get), code, "WARN", "Compare balanced and unscaled views.")
    report["wnn"] = {name: wnn(path, lambda *args: finding(report, name, *args))
                     for name, path in weights.items()}


def finding(report, view, code, severity, detail):
    report["findings"].append(dict(view=view, code=code, severity=severity, detail=detail))


def named(entries):
    mapping = {}
    for item in entries or []:
        name, sep, path = item.partition("=")
        require(sep and name and path and name not in mapping, "Use a unique NAME=FILE per view")
        mapping[name] = Path(path)
    return mapping


NO_CELL_WEIGHTS = "Cell-level WNN weights cannot describe donor-level views. Remove them from this analysis"


def donor_view(entry, project, fixture=False):
    """A reviewed single-cell donor view as one View. The shared resolver loads the matrix and its donor ledger
    together. No metadata column is guessed, and no cells or WNN weights are attached."""
    from validate_integration import resolve_donor_view
    v = resolve_donor_view(entry, project, fixture)
    x = pd.DataFrame(v.values, index=ids(v.features, "features"), columns=ids(v.donors, "donor IDs"), dtype=float)
    meta = pd.DataFrame(v.ledger, index=x.columns)
    return View(entry["assay_id"], x, canonical_meta(meta, "donor"), donor_level=True,
                modality=entry.get("modality","single_cell"))


def authorize_views(views, root, source):
    """Missingness is a property of the approved parent matrix, never the integration job."""
    import data_forensics as df
    plan = df.vg.read_json(root/df.PLAN) or {}
    modality = plan.get("modality", "")
    allowed = False
    if modality == "proteomics":
        if (root/df.LOCK).exists():
            plan, _ = df.locked(root)
            allowed = (plan["rule_registry"]["kind"] == "protein" and
                       source.resolve() in {(root/k).resolve() for k in plan["numeric_integrity"]["matrices"]})
        else:
            gate = df.vg.read_json(root/df.D/"design_gate.json") or {}
            counts = gate.get("inputs",{}).get("counts",{})
            allowed = (gate.get("status") == "PASS" and gate.get("modality") == "proteomics" and
                       counts.get("sha256") == df.vg.sha256_file(source) and
                       (root/df.D/counts["path"]).resolve() == source.resolve())
    for view in views:
        view.modality, view.allow_missing = modality, allowed
    return views


def stage_views(directory, project, fixture=False):
    """Views of a Stage 3 manifest. The manifest schema and each parent's recorded identity choose the loader, so a
    single-cell parent without a donor view is an error and never read as an ordinary table."""
    from validate_integration import needs_donor_view, schema_errors
    manifest = json.loads((directory / "04_results/harmonization_manifest.json").read_text())
    problems = schema_errors(manifest)
    require(not problems, "; ".join(problems))
    views, weights = [], {}
    for entry in manifest["upstream_runs"]:
        root = project / entry["run_dir"]
        path = root / entry["primary_table"]
        name = entry["assay_id"]
        if needs_donor_view(entry, project, manifest["regime"], fixture):
            views.append(donor_view(entry, project, fixture))
            continue
        cells = path.suffix in (".h5ad", ".h5mu")
        meta = None if cells else root / "01_download/samples.csv"
        resolved = authorize_views(read_views(name, path, meta, entry.get("unit_column")), root, path)
        for view in resolved:
            if view.allow_missing:
                require(entry.get("modality") == view.modality, "Parent missingness policy mismatch")
        views.extend(resolved)
        weight = root / "04_results/wnn_weights.csv"
        if weight.is_file():
            weights[name] = weight
    local = directory / "04_results/wnn_weights.csv"
    if local.is_file():
        weights["integration"] = local
    require(not (weights and any(v.donor_level for v in views)), NO_CELL_WEIGHTS)
    return views, weights, manifest["regime"] in ("B1", "B2", "B3", "B3_unpaired")


def forensic_scan(views, args, report):
    import data_forensics as df
    for view in views:
        report["findings"].extend(df.scan(view.x, view.name, view.meta.get("condition"), fixture=args.fixture,
                                          missing=view.modality == "proteomics" and view.allow_missing))
    if any(f["severity"] == "SANITY_FAIL" for f in report["findings"]):
        report["status"] = "BLOCK"
        return True
    return False


def analyze(args):
    report = {"audit": args.command, "scale": args.scale, "views": {}, "findings": []}
    if args.command == "raw-qc":
        views = read_views(args.matrix.stem, args.matrix, args.metadata, args.unit_col)
        authorize_views(views, args.run_dir or args.matrix.parent.parent, args.matrix)
        if forensic_scan(views, args, report):
            return report
        for view in views:
            report["views"][view.name] = raw(view, args.scale, lambda *a: finding(report, view.name, *a))
    else:
        if args.integration_dir:
            require(not (args.metadata or args.independent), "Stage 3 manifest supplies metadata and pairing")
            views, weights, paired = stage_views(args.integration_dir, args.project_root, args.fixture)
        else:
            paths, weights, paired = named(args.view), {}, not args.independent
            common = args.metadata and len(args.metadata) == 1 and "=" not in args.metadata[0]
            meta = {k: Path(args.metadata[0]) for k in paths} if common else named(args.metadata)
            require(set(meta) <= set(paths), "Unrecognized metadata view")
            views = [v for k, path in paths.items() for v in read_views(k, path, meta.get(k), subset=bool(common))]
        if args.wnn_weights:
            require(not any(v.donor_level for v in views), NO_CELL_WEIGHTS)
            weights["provided"] = args.wnn_weights
        ids([v.name for v in views], "view names")
        if forensic_scan(views, args, report):
            return report
        integrate(views, args.scale, paired, weights, report)
    status = {f["severity"] for f in report["findings"]}
    report["status"] = "BLOCK" if "BLOCK" in status else "WARN" if status else "PASS"
    return report


def markdown(report):
    lines = [f"# {report['audit']} / {report['status']}", "", "Diagnostic only. Review assumptions before proceeding.", ""]
    for name, view in report["views"].items():
        lines.append(f"## {name}")
        if "design" in view:
            design = view["design"]
            lines.append(view["acquisition_order"]["message"])
            v = (design["batch"] or {}).get("cramers_v")
            lines.append(f"{view['features']} features, {design['donors']} donors, {design['residual_df']} residual df. "
                         f"Batch V {fmt(v)}, offset range {fmt(view['offsets_log2'].get('max_offset_range'))}, "
                         f"signal rho {fmt(view['dropout']['signal_rho'])}, log variance slope {fmt(view['log2_variance_slope'])}.")
            cells = view["single_cell"]
            if cells:
                lines.append(f"Minimum cells {cells['min_cells']}, max/min {fmt(cells['max_min_ratio'])}, Gini {fmt(cells['gini'])}.")
        else:
            lines.append(f"{view['features']} features, total variance {fmt(view['total_variance'])}, "
                         f"{len(view['leverage']['outliers'])} leverage flags.")
            overlap = view["overlap"]
            if overlap and overlap["dropped"]:
                lines.append(f"Dropped {overlap['dropped']} donors, condition gap {fmt(overlap.get('max_condition_gap'))}, "
                             f"depth gap {fmt(overlap.get('depth', {}).get('standardized_difference'))} SD.")
    if "matched_donors" in report:
        lines.extend(["", f"Shared donors {len(report['matched_donors'])}. Feature ratio {fmt(report['features_ratio'])}. "
                      f"Variance ratio {fmt(report['total_variance_ratio'])}."])
        for name, info in report["wnn"].items():
            lines.append(f"WNN {name} median weights " + ", ".join(f"{k} {fmt(v)}" for k, v in info["median"].items()))
    lines.extend(["", "## Findings", ""])
    lines.extend(f"- {f['severity']} / {f['view']} / {f['code']} — {f['detail']}" for f in report["findings"])
    if not report["findings"]:
        lines.append("No thresholds crossed.")
    return "\n".join(lines)+"\n"


def fmt(x):
    return "unavailable" if x is None else f"{x:.3g}"


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--self-test", action="store_true")
    sub = parser.add_subparsers(dest="command")
    raw_cmd = sub.add_parser("raw-qc")
    raw_cmd.add_argument("--matrix", type=Path, required=True)
    raw_cmd.add_argument("--metadata", "--meta", type=Path)
    raw_cmd.add_argument("--unit-col")
    audit = sub.add_parser("integration-audit")
    source = audit.add_mutually_exclusive_group(required=True)
    source.add_argument("--view", action="append", help="Repeat NAME=FILE for each view")
    source.add_argument("--integration-dir", type=Path)
    audit.add_argument("--project-root", type=Path, default=ROOT)
    audit.add_argument("--metadata", "--meta", action="append", help="Shared CSV or repeat NAME=FILE")
    audit.add_argument("--independent", action="store_true", help="Do not match donors across independent cohorts")
    audit.add_argument("--wnn-weights", type=Path)
    raw_cmd.add_argument("--fixture", action="store_true")
    raw_cmd.add_argument("--run-dir", type=Path)
    audit.add_argument("--fixture", action="store_true", help="Accept mock TEST_PASS parents of donor views")
    for cmd in (raw_cmd, audit):
        cmd.add_argument("--scale", choices=["linear", "log2"], default="linear")
        cmd.add_argument("--out", type=Path, required=True, help="New directory for report.json and report.md")
    args = parser.parse_args(argv)
    if args.self_test and not args.command:
        from test_anchors import isolated_anchors
        with isolated_anchors():
            self_test()
        return 0
    if not args.command or args.self_test:
        parser.error("Choose one audit or --self-test")
    try:
        report = analyze(args)
    except (ValueError, KeyError, TypeError, OSError, StopIteration, IndexError,
            AttributeError, RuntimeError, ZeroDivisionError, OverflowError, FloatingPointError) as exc:
        report = dict(audit=args.command, status="BLOCK", views={}, findings=[])
        finding(report, "input", "INVALID_INPUT", "SANITY_FAIL", str(exc) or "Empty input")
    import data_forensics as df
    run = getattr(args, "run_dir", None) or getattr(args, "integration_dir", None)
    if args.command == "raw-qc" and not run and args.matrix.parent.name in ("00_raw", df.D, df.Q):
        run = args.matrix.parent.parent
    if run:
        try:
            df.history_check(run)
        except df.ERRORS as exc:
            finding(report, "run", "CONSERVATION", "SANITY_FAIL", str(exc))
            report["status"] = "BLOCK"
    if run and report["status"] == "BLOCK":
        df.vg._mark(run, "SANITY_FAIL.json", report["findings"], {})
    if run and args.command == "raw-qc" and not (run/df.LOCK).exists():
        df.receipt(run, report["findings"], attempts=0, fixture=args.fixture,
                   raw=df.raw_hashes(run), plan_sha256=df.digest(run,df.PLAN) if (run/df.PLAN).exists() else None,
                   **df.provenance())
    content = json.dumps(report, indent=2, allow_nan=False)
    args.out.mkdir(parents=True, exist_ok=False)
    if not run or args.command == "integration-audit" or (run/df.LOCK).exists():
        df.receipt(args.out, report["findings"], attempts=0, fixture=args.fixture)
    (args.out / "report.json").write_text(content+"\n")
    (args.out / "report.md").write_text(markdown(report))
    print(f"{args.command} {report['status']} / {len(report['findings'])} findings / {args.out}")
    return int(report["status"] == "BLOCK")


def self_test():
    import anndata as ad
    import mudata as md

    with tempfile.TemporaryDirectory(prefix="diagnostic-test-") as temp:
        root = Path(temp)
        def check(name, argv, expected=(), blocked=False):
            folder = root / name
            rc = main([*map(str, argv), "--out", str(folder)])
            report = json.loads((folder / "report.json").read_text())
            actual = {f["code"] for f in report["findings"]}
            require(rc == int(blocked) and actual == set(expected), f"{name} unexpected {report['findings']}")
            require(all(code in (folder / "report.md").read_text() for code in actual), "Markdown lost flags")
            return report

        samples = [f"d{i}" for i in range(12)]
        meta = pd.DataFrame(dict(sample_id=samples, donor=samples, condition=["a"]*6+["b"]*6,
                                 batch=["x", "y"]*6))
        path = root / "samples.csv"
        meta.to_csv(path, index=False)
        rng = np.random.default_rng(451)
        log = np.linspace(5, 15, 200)[:, None]+rng.normal(0, .04, (200, 12))
        x = pd.DataFrame(2**log, columns=samples, index=[f"g{i}" for i in range(len(log))])
        x.to_csv(root / "clean.csv")
        x.to_parquet(root / "clean.parquet")
        raw_args = ["raw-qc", "--metadata", path, "--matrix"]
        clean = check("clean", [*raw_args, root / "clean.csv"])
        require(clean == check("repeat", [*raw_args, root / "clean.csv"]), "Nondeterministic output")
        check("parquet", [*raw_args, root / "clean.parquet"])
        trend = np.linspace(-5, 5, 200)[:, None]
        noisy = trend + rng.normal(size=log.shape) * (.02 * 2**(-trend*.35))
        pd.DataFrame(noisy, columns=samples).to_csv(root / "logged.tsv", sep="\t")
        check("variance", [*raw_args, root / "logged.tsv", "--scale", "log2"], ["MEAN_VARIANCE"])
        shifted = x.copy()
        shifted.iloc[100:130, 6:] /= 8
        shifted.iloc[140:170, 6:] *= 8
        shifted.to_csv(root / "shift.csv")
        check("shift", [*raw_args, root / "shift.csv"], ["COMPOSITION_SHIFT"])
        meta.assign(batch=meta.condition).to_csv(path, index=False)
        check("confounding", [*raw_args, root / "clean.csv"], ["BATCH_CONFOUNDED"], True)
        meta.assign(acquisition_order=range(12)).to_csv(path, index=False)
        check("separated", [*raw_args, root / "clean.csv"], ["ACQUISITION_ORDER_ALIAS"])
        paired = meta.drop(columns="batch").assign(donor=samples[:6]*2)
        order = np.r_[np.arange(0, 12, 2), np.arange(1, 12, 2)]
        times = pd.date_range("2026-01-01", periods=12, freq="h", tz="UTC")
        paired.assign(injection_timestamp=times[order]).to_csv(path, index=False)
        report = check("fixed", [*raw_args, root / "clean.csv"], ["ACQUISITION_ORDER_ALIAS"])
        audit = report["views"]["clean"]["acquisition_order"]["comparisons"][0]
        require(audit["fixed_pair_order"] and not audit["complete_separation"]
                and audit["comparison_later"] == 6, "Missed interleaved within-donor alias")
        order = np.array([0, 3, 4, 7, 8, 11, 1, 2, 5, 6, 9, 10])
        paired.assign(acquisition_order=order, injection_timestamp=times[order]).to_csv(path, index=False)
        check("counterbalanced", [*raw_args, root / "clean.csv"])
        paired.assign(acquisition_order=order, injection_timestamp=times).to_csv(path, index=False)
        check("inconsistent", [*raw_args, root / "clean.csv"], ["INVALID_INPUT"], True)
        meta.to_csv(path, index=False)
        sparse_x = x.copy()
        for i in range(12):
            sparse_x.iloc[:, i] *= 1 - .04*i
            sparse_x.iloc[:20+i*4, i] = 0
        sparse_x.to_csv(root / "truncated.csv")
        check("truncation", [*raw_args, root / "truncated.csv"],
              ["LOW_SIGNAL_TRUNCATION", "DEPTH_DROPOUT", "COMPOSITION_SHIFT"])
        w = pd.DataFrame({"cell_id": samples, "RNA.weight": .55, "ADT.weight": .45})
        w.to_csv(root / "w.csv", index=False)
        audit = ["integration-audit", "--view", f"rna={root/'clean.csv'}", "--view",
                 f"protein={root/'protein.tsv'}", "--metadata", path, "--wnn-weights", root / "w.csv"]
        x.to_csv(root / "protein.tsv", sep="\t")
        check("paired", audit)
        (10*x).to_csv(root / "protein.tsv", sep="\t")
        imbalance = check("scale", audit, ["VARIANCE_DOMINANCE"])
        require(np.isclose(imbalance["total_variance_ratio"], 100), "Incorrect variance ratio")
        # Equalize total variance, leaving only the feature count imbalanced.
        few = x.iloc[-2:]
        (few*np.sqrt(x.var(axis=1).sum()/few.var(axis=1).sum())).to_csv(root / "protein.tsv", sep="\t")
        check("features", audit, ["FEATURE_DOMINANCE"])
        x.to_csv(root / "protein.tsv", sep="\t")
        w.assign(**{"RNA.weight": .99, "ADT.weight": .01}).to_csv(root / "w.csv", index=False)
        check("collapse", audit, ["WNN_COLLAPSE"])
        w.to_csv(root / "w.csv", index=False)
        x.iloc[:,:8].to_csv(root / "protein.tsv", sep="\t")
        meta.assign(depth=[10]*8+[100]*4).to_csv(path, index=False)
        check("drop", audit, ["OVERLAP_CONDITION", "OVERLAP_DEPTH"])
        outlier = x.copy()
        outlier["d3"] *= 20
        outlier.to_csv(root / "clean.csv")
        outlier.to_csv(root / "protein.tsv", sep="\t")
        result = check("outliers", audit, ["DONOR_LEVERAGE"])
        require(result["multi_view_outliers"] == {"d3": ["rna", "protein"]}, "Missing joint outlier")
        entries = []
        for assay in ("one", "two"):
            folder = root / assay / "01_download"
            folder.mkdir(parents=True)
            meta.to_csv(folder / "samples.csv", index=False)
            x.to_csv(folder / "x.csv")
            entries.append(dict(run_dir=assay, assay_id=assay, primary_table="01_download/x.csv",
                                modality="bulk_rnaseq", stage2_gate_file="05_review/critic_gate_stage2_r1.json",
                                stage2_bundle_sha256="0"*64, primary_table_sha256="0"*64,
                                contrast_numerator="b", contrast_denominator="a"))
        (root / "04_results").mkdir()
        (root / "04_results/harmonization_manifest.json").write_text(json.dumps(
            dict(schema_version="1.0", integration_id="self_test", question="Do the two assays share factors?",
                 regime="B1", engine="MOFA2", engine_version="1.0", container="MultiAssayExperiment",
                 upstream_runs=entries, donor_overlap_audit=dict(
                     pairing="matched", n_shared_units=12, cross_layer_donor_correlation=True))))
        check("manifest", ["integration-audit", "--project-root", root, "--integration-dir", root])

        for stress in (False, True):
            n = [30]*12
            if stress:
                n[0] = 600
            obs = meta.loc[meta.index.repeat(n), ["condition", "donor", "batch"]].copy()
            obs.index = [f"c{i}" for i in range(len(obs))]
            obs["cell_type"] = "T"
            a = ad.AnnData(sparse.csr_matrix(np.arange(1, 21) * rng.integers(80, 120, (len(obs), 20))), obs=obs)
            a.write_h5ad(root / "cells.h5ad")
            check("cells"+str(stress), ["raw-qc", "--matrix", root / "cells.h5ad"],
                  ["DONOR_IMBALANCE"] if stress else [])
            if not stress:
                with md.set_options(pull_on_update=False):
                    b = a.copy()
                    b.var_names = ["p"+s for s in b.var_names]
                    md.MuData({"rna": a, "prot": b}).write_h5mu(root / "paired.h5mu")
                report = check("mu", ["raw-qc", "--matrix", root / "paired.h5mu"])
                require(len(report["views"]) == 2, "Missing ADT diagnostics")
                a.obs["cell_type"] = np.where(a.obs.donor.isin(["d0", "d6"]), "rare", "common")
                a.write_h5ad(root / "rare.h5ad")
                check("rare", ["raw-qc", "--matrix", root / "rare.h5ad"], ["TYPE_UNREPLICATED"], True)
                a.obs["cell_type"] = np.where(a.obs.condition.eq("a") == a.obs.batch.eq("x"), "A", "B")
                a.write_h5ad(root / "alias.h5ad")
                check("alias", ["raw-qc", "--matrix", root / "alias.h5ad"], ["TYPE_CONFOUNDED"], True)
    print("Statistical diagnostics controls and planted traps passed.")


if __name__ == "__main__":
    raise SystemExit(main())
