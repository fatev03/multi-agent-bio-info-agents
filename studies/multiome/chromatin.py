"""Condition-blind chromatin filters and donor-level design checks."""
import anndata as ad
import h5py
import mudata as md
from mudata._core.io import _write_h5mu
from scipy import sparse
from sc_qc import counts, labels
from validate_design import check_thresholds

import numpy as np
import pandas as pd


def require(ok, message):
    if not ok:
        raise ValueError(message)


def donor_design(frame, numerator):
    terms = ["condition"] + (["batch"] if "batch" in frame else [])
    meta = frame[["donor", *terms]].drop_duplicates().set_index("donor").sort_index()
    sizes = meta.condition.value_counts()
    require(meta.index.is_unique and len(meta) < len(frame) and numerator in sizes
            and len(sizes) == 2 and sizes.min() >= 2, "Need replicated donors nested in condition and batch")
    design = pd.DataFrame({"Intercept": 1, "treated": meta.condition == numerator}, index=meta.index)
    if "batch" in meta:
        design = design.join(pd.get_dummies(meta.batch, prefix="batch", drop_first=True))
    design = design.astype(float)
    require(len(meta) > design.shape[1] == np.linalg.matrix_rank(design),
            "Need full rank donor design and positive residual df")
    return meta, design


def unsupported(counts, design):
    """Identical fitted design rows define strata. Positive support in every
    stratum implies the positive rows span the full design, excluding separation.
    Conservatively withhold even an isolated empty batch-by-condition stratum.
    """
    require(counts.index.equals(design.index), "Mismatched donor order")
    _, strata = np.unique(design.to_numpy(), axis=0, return_inverse=True)
    return counts.groupby(strata.ravel()).sum().eq(0).any().to_numpy()


def cell_filter(frame, thresholds):
    failures = {}
    for key, limit in thresholds.items():
        direction, metric = key.split("_", 1)
        if metric.startswith("cells_per_"):
            continue
        failures[metric] = frame[metric] < limit if direction == "min" else frame[metric] > limit
    audit = pd.DataFrame(failures, index=frame.index)
    passing = ~audit.any(axis=1)
    sizes = passing.groupby(frame.donor, observed=True).transform("sum")
    audit["low_donor_cells"] = sizes < thresholds["min_cells_per_donor"]
    audit["keep"] = ~audit.any(axis=1)
    return audit


def feature_filter(x, minimum, black):
    return (np.asarray((x > 0).sum(axis=0)).ravel() >= minimum) & ~black


def collapse(weights):
    require(weights.ndim == 2 and weights.shape[1] == 2 and np.isfinite(weights).all()
            and (weights >= 0).all() and (weights <= 1).all()
            and np.allclose(weights.sum(axis=1), 1, atol=1e-6, rtol=0), "Invalid WNN weights")
    return weights.max(axis=1) > .95


def as_counts(x):
    x = sparse.csr_matrix(x, copy=True)
    require(x.dtype.kind in "iuf" and np.isfinite(x.data).all() and (x.data >= 0).all()
            and (x.data < 2**31).all() and (np.floor(x.data) == x.data).all(), "Invalid background bins")
    return x.astype(np.int64)


def numeric(values, name, integral=False):
    a = np.asarray(values, dtype=float)
    require(np.isfinite(a).all() and (a >= 0).all(), f"Invalid {name}")
    if integral:
        require((np.floor(a) == a).all() and (a < 2**53).all(), f"Invalid integer {name}")
        return a.astype(np.int64)
    return a


def check_units(obs):
    require(obs.donor.nunique() < len(obs), "Cell-level donor aliases would inflate residual df")


def fragment_metrics(obs):
    """Use supplied fragment summaries when the component measurements are available."""
    obs = obs.copy()
    for metric, num, den in [("tss_enrichment", "tss_center_density", "tss_flank_density"),
                             ("nucleosome_signal", "mononucleosomal_fragments", "nfr_fragments")]:
        if num in obs or den in obs:
            require(num in obs and den in obs, f"Need both {num} and {den}")
            integral = metric == "nucleosome_signal"
            divisor = numeric(obs[den], den, integral)
            require((divisor > 0).all(), f"Undefined {metric} with zero {den}")
            ratio = numeric(obs[num], num, integral) / divisor
            if metric in obs:
                require(np.allclose(numeric(obs[metric], metric), ratio), f"Inconsistent {metric}")
            obs[metric] = ratio
    return obs


def read_pair(path):
    rna = None
    if path.suffix == ".h5ad":
        raw = ad.read_h5ad(path)
        # Accept a literal peaks-by-cells deposit as well as native AnnData orientation.
        if {"chr", "start", "end"} <= set(raw.obs) and "donor" in raw.var:
            raw = raw.T.copy()
        frames = [raw.obs]
    else:
        # Read the two AnnData groups directly. Wave 0 requires the HDF5
        # signature at byte zero, whereas deposited MuData may have a user block.
        with h5py.File(path, "r") as f:
            require(set(f["mod"]) == {"rna", "atac"}, "Expected rna and atac")
            shared = ad.io.read_elem(f["obs"])
            raw, genes = (ad.io.read_elem(f["mod"][k]) for k in ("atac", "rna"))
        for index in (shared.index, genes.obs_names):
            require(index.is_unique and set(index) == set(raw.obs_names), "Unpaired cell barcodes")
        genes = genes[raw.obs_names].copy()
        frames = [shared.loc[raw.obs_names], raw.obs, genes.obs]
        rna = counts(genes)
        rna.var["chr"] = labels(genes.var["chr"], "gene chromosome")
        rna.var["tss"] = numeric(genes.var["tss"], "gene TSS", True)
    a = counts(raw)
    for k in ("cell_id", "donor", "condition", "cell_type", "batch"):
        vals = [labels(frame[k], k) for frame in frames if k in frame]
        if k == "cell_id":
            vals.append(a.obs_names.to_numpy())
        if not vals and k == "batch":
            continue
        require(vals and all(np.array_equal(v, vals[0]) for v in vals), f"Missing or inconsistent {k}")
        a.obs[k] = vals[0]
    check_units(a.obs)
    frames = [fragment_metrics(f) for f in frames]
    for k in ("total_fragments", "tss_enrichment", "nucleosome_signal", "doublet_score"):
        vals = [numeric(f[k], k, k == "total_fragments") for f in frames if k in f]
        if not vals and k == "doublet_score":
            continue
        require(vals and all(np.array_equal(v, vals[0]) for v in vals), f"Missing or inconsistent {k}")
        a.obs[k] = vals[0]
    a.var["chr"] = labels(raw.var["chr"], "peak chromosome")
    for k in ("start", "end"):
        a.var[k] = numeric(raw.var[k], k, True)
    require((a.var.end > a.var.start).all() and not a.var.duplicated().any(), "Invalid peak intervals")
    black = raw.var["blacklist"]
    require(black.isin([True, False]).all(), "Invalid blacklist flag")
    a.var["blacklist"] = black.to_numpy(bool)
    # Bins are an independent feature axis. Never subset them by the peak mask.
    bins = raw.layers.get("background_bins", raw.obsm.get("background_bins"))
    if bins is not None:
        a.obsm["background_bins"] = as_counts(bins)
    a.obs.index.name = None
    return a, rna


def write_pair(path, a, rna):
    if rna is None:
        a.write_h5ad(path)
    else:
        obj = md.MuData({"rna": rna, "atac": a})
        obj.obs = a.obs.copy()
        with h5py.File(path, "w") as stream:
            _write_h5mu(stream, obj)


def total(x):
    return np.asarray(x.sum(axis=1)).ravel()


def metrics(a, rna):
    cells = a.obs.drop(columns=["condition", "batch", "cell_type"], errors="ignore").copy()
    depth = total(a.X)
    black = total(a.X[:, a.var.blacklist.to_numpy()])
    require((depth <= cells.total_fragments).all(), "Peak counts exceed total fragments")
    cells["fragments_in_peaks"] = depth
    cells["frip"] = depth / np.maximum(1, cells.total_fragments)
    cells["blacklist_fraction"] = black / np.maximum(1, depth)
    cells["sparsity"] = 1 - a.X.getnnz(axis=1) / a.n_vars
    if rna is not None:
        cells["rna_counts"] = total(rna.X)
        cells["paired"] = a.obs_names == rna.obs_names
    return cells


def empirical(q, a, rna):
    cells = metrics(a, rna)
    cells.to_csv(q / "cell_qc.csv", index=False)
    by = cells.groupby("donor", observed=True)
    donors = by.median(numeric_only=True).add_prefix("median_")
    donors["cells"] = by.size()
    donors["cell_fraction"] = by.size() / len(cells)
    donors["pooled_frip"] = by.fragments_in_peaks.sum() / by.total_fragments.sum().clip(lower=1)
    donors.to_csv(q / "donor_qc.csv")
    audits = []
    for key, obj in (("atac", a), ("rna", rna)):
        if obj is not None:
            audits.append(pd.DataFrame({"feature_id": key + ":" + obj.var_names, "na_fraction": 0.,
                                        "zero_fraction": 1 - obj.X.getnnz(axis=0) / obj.n_obs}))
    audit = pd.concat(audits)
    audit.to_csv(q / "zero_audit.csv", index=False)
    from multiome_report import plots
    plots(q, cells, donors)
    return {"source_feature_count": len(audit), "cells": a.n_obs, "donors": len(donors),
            "peaks": a.n_vars, "blacklist_peaks": int(a.var.blacklist.sum()),
            "genes": rna.n_vars if rna is not None else 0,
            "paired_barcodes": int(cells.paired.sum()) if rna is not None else None,
            "donor_qc": donors.to_dict("index"), "doublet_scored": "doublet_score" in cells,
            "quantiles": cells.select_dtypes(include="number").quantile([.05, .5, .95]).to_dict()}


def filter_pair(q, a, rna, f):
    check_thresholds(f)
    ints = {"min_fragments_in_peaks", "min_cells_per_peak", "min_cells_per_donor"}
    fractions = {"min_frip", "max_blacklist_fraction"}
    if rna is not None:
        ints.update(["min_rna_counts", "min_cells_per_gene"])
    if "doublet_score" in a.obs:
        fractions.add("max_doublet_score")
        require(a.obs.doublet_score.max() <= 1, "Invalid doublet scores")
    require(set(f) == ints | fractions | {"min_tss_enrichment", "max_nucleosome_signal"}
            and all(type(f[k]) is int and f[k] > 0 for k in ints)
            and all(f[k] <= 1 for k in fractions), "Invalid QC filter")
    audit = cell_filter(metrics(a, rna), f)
    audit.to_csv(q / "filter_audit.csv", index_label="cell_id")
    keep = audit.keep.to_numpy()
    require(keep.any(), "QC excluded all cells")
    peaks = feature_filter(a.X[keep], f["min_cells_per_peak"], a.var.blacklist.to_numpy())
    a = a[keep, peaks].copy()
    check_units(a.obs)
    if rna is not None:
        genes = feature_filter(rna.X[keep], f["min_cells_per_gene"], np.zeros(rna.n_vars, bool))
        rna = rna[keep, genes].copy()
    for data in (a, rna):
        if data is not None:
            require(data.n_vars and (total(data.X) > 0).all(), "Empty library after feature filtering")
    return a, rna
