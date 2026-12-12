"""Count-only intake, paired modality alignment and empirical QC."""
import csv
import warnings

import anndata as ad
import h5py
import mudata as md
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse

from validate_design import MISSING

md.set_options(pull_on_update=False)
SEED = 1729
DOUBLET_THRESHOLD = 0.2


def require(ok, message):
    if not ok:
        raise ValueError(message)


def labels(values, name):
    s = pd.Series(values, dtype="string")
    require(len(s) and not s.isna().any() and not s.str.lower().isin(MISSING).any()
            and s.str.strip().equals(s) and not s.str.contains(r"[\n\r\t]").any(),
            f"Missing or malformed {name}")
    return s.astype(str).to_numpy()


def counts(data):
    for idx in (data.obs_names, data.var_names):
        labels(idx, "matrix identifiers")
        require(idx.is_unique, "Duplicate matrix identifiers")
    x = sparse.csr_matrix(data.layers.get("counts", data.X), copy=True)
    require(x.dtype.kind in "iuf" and np.isfinite(x.data).all()
            and (x.data >= 0).all() and (x.data == np.floor(x.data)).all()
            and (x.data < 2**31).all(), "Expected finite nonnegative integer raw counts")
    x = x.astype(np.int64)
    x.sum_duplicates()
    x.eliminate_zeros()
    return ad.AnnData(x, obs=pd.DataFrame(index=data.obs_names), var=pd.DataFrame(index=data.var_names))


def read_pair(path):
    if path.suffix == ".h5ad":
        data = ad.read_h5ad(path)
        frames = [data.obs]
        protein = None
    else:
        with warnings.catch_warnings():
            # The Wave 0 canonical file intentionally has no optional MuData user block.
            warnings.filterwarnings("ignore", message="The HDF5 file was not created by muon/mudata.*")
            mu = md.read_h5mu(path)
        keys = [k for k in mu.mod if k.lower() in ("prot", "adt")]
        require("rna" in mu.mod and len(keys) == 1, "Expected rna and one prot/ADT modality")
        data, other = mu.mod["rna"], mu.mod[keys[0]]
        for idx in (other.obs_names, mu.obs_names):
            require(idx.is_unique and set(idx) == set(data.obs_names), "Unpaired RNA and ADT cell IDs")
        frames = [f.loc[data.obs_names] for f in (mu.obs, data.obs, other.obs)]
        protein = counts(other)[data.obs_names].copy()
    rna = counts(data)
    for col in ("cell_id", "donor", "condition", "cell_type", "batch"):
        candidates = [labels(f[col], col) for f in frames if col in f]
        if col == "cell_id":
            candidates.append(rna.obs_names.to_numpy())
        if not candidates and col == "batch":
            continue
        require(candidates and all(np.array_equal(v, candidates[0]) for v in candidates),
                f"Missing or inconsistent {col}")
        rna.obs[col] = candidates[0]
    rna.obs.index.name = None
    if "mt" in data.var:
        require(data.var.mt.dtype.kind == "b" and data.var.mt.notna().all(), "var.mt must be boolean")
        rna.var["mt"] = data.var.mt.to_numpy(dtype=bool)
    else:
        rna.var["mt"] = data.var_names.str.upper().str.startswith("MT-")
    return rna, protein


def background(path, protein, *, filtered=False):
    if path is None:
        return None
    if path.suffix == ".csv":
        with path.open(encoding="utf-8-sig", newline="") as stream:
            header = next(csv.reader(stream))
        require(len(set(header)) == len(header), "Repeated background column")
        tab = pd.read_csv(path, dtype=str, keep_default_na=False).set_index(header[0])
        data = ad.AnnData(tab.to_numpy(dtype=float), obs=pd.DataFrame(index=tab.index),
                          var=pd.DataFrame(index=tab.columns))
    else:
        data = ad.read_h5ad(path)
    bg = counts(data)
    require(bg.n_obs >= 2 and set(protein.var_names) <= set(bg.var_names)
            and (filtered or bg.n_vars == protein.n_vars)
            and not len(bg.obs_names.intersection(protein.obs_names)),
            "Need distinct empty droplets with exactly the ADT panel")
    return bg[:, protein.var_names].copy()


def write_pair(path, rna, protein):
    if protein is None:
        rna.write_h5ad(path)
        return
    # Use the pinned MuData writer without its 512-byte user block. Wave 0
    # requires the HDF5 signature at offset zero, including in h5mu containers.
    from mudata._core.io import _write_h5mu
    obj = md.MuData({"rna": rna, "prot": protein})
    obj.obs = rna.obs.copy()
    with h5py.File(path, "w") as stream:
        _write_h5mu(stream, obj)


def doublets(rna):
    scores = pd.Series(np.nan, index=rna.obs_names)
    for _, group in rna.obs.groupby("donor", sort=True):
        cells = group.index[group.n_genes_by_counts >= 3]
        if len(cells) < 6:
            continue
        a = rna[cells].copy()
        sc.pp.filter_genes(a, min_cells=3)
        if a.n_vars < 3:
            continue
        # Simulate on the same variable features as the observed profiles.
        # Explicit simulation lets us bound PCA rank on small donor libraries.
        scaled = sc.pp.normalize_total(a, target_sum=1e4, inplace=False)["X"]
        mean = np.asarray(scaled.mean(axis=0)).ravel()
        variance = np.asarray(scaled.power(2).mean(axis=0)).ravel() - mean**2
        order = np.argsort(-variance / np.maximum(mean, 1e-8), kind="stable")
        keep = order[variance[order] > 1e-6][:2000]
        if len(keep) < 3:
            continue
        a = a[:, keep].copy()
        sim = sc.pp.scrublet_simulate_doublets(a, random_seed=SEED)
        for obj in (a, sim):
            sc.pp.normalize_total(obj, target_sum=1e6)
        # Use only the continuous scores. Apply the diagnostic cutoff separately
        # so a donor with no simulated scores above it needs no rate estimate.
        sc.pp.scrublet(a, adata_sim=sim, threshold=0.0, random_state=SEED,
                       use_approx_neighbors=False, n_prin_comps=min(20, a.n_obs-1, a.n_vars-1),
                       mean_center=False, verbose=False)
        scores.loc[cells] = a.obs.doublet_score
    return scores


def empirical(q, rna, protein, bg, isotypes):
    sc.pp.calculate_qc_metrics(rna, qc_vars=["mt"], percent_top=None, log1p=False, inplace=True)
    cells = rna.obs.copy()
    cells["doublet_score"] = doublets(rna)
    cells["predicted_doublet"] = (cells.doublet_score > DOUBLET_THRESHOLD).astype("boolean").mask(
        cells.doublet_score.isna())
    metrics = ["total_counts", "n_genes_by_counts", "pct_counts_mt", "doublet_score"]
    assays = {"rna": rna}
    details = {}
    if protein is not None:
        assays["prot"] = protein
        cells["adt_total_counts"] = np.asarray(protein.X.sum(axis=1)).ravel()
        cells["adt_zero_fraction"] = 1 - protein.X.getnnz(axis=1) / protein.n_vars
        metrics.extend(["adt_total_counts", "adt_zero_fraction"])
        details = {"isotypes": isotypes, "empty_droplets": bg.n_obs if bg else 0}
        if isotypes:
            cells["isotype_counts"] = np.asarray(protein[:, isotypes].X.sum(axis=1)).ravel()
            metrics.append("isotype_counts")
        if bg:
            info = pd.DataFrame(index=bg.var_names)
            info["empty_mean"] = np.asarray(bg.X.mean(axis=0)).ravel()
            info["empty_log_sd"] = np.log(bg.X.toarray() + 10).std(axis=0, ddof=1)
            info["cell_mean"] = np.asarray(protein.X.mean(axis=0)).ravel()
            info["isotype"] = info.index.isin(isotypes)
            info.to_csv(q / "background.csv", index_label="feature_id")
            details["low_background_sd"] = info.index[info.empty_log_sd < .05].tolist()
    cells.to_csv(q / "cell_qc.csv", index=False)
    audit = pd.concat([pd.DataFrame({"feature_id": key + ":" + obj.var_names, "assay": key,
                                     "zero_fraction": 1 - obj.X.getnnz(axis=0) / obj.n_obs,
                                     "na_fraction": 0.0}) for key, obj in assays.items()])
    audit.to_csv(q / "zero_audit.csv", index=False)
    stats = cells[metrics].describe().T.replace({np.nan: None}).to_dict("index")
    return cells, {"source_feature_count": len(audit), "cells_per_donor": cells.donor.value_counts().to_dict(),
                   "metrics": stats, "mitochondrial_genes": int(rna.var.mt.sum()),
                   "doublets": {"method": "Scanpy Scrublet per donor", "seed": SEED,
                                "diagnostic_cutoff": DOUBLET_THRESHOLD, "flagged": int(cells.predicted_doublet.sum()),
                                "unscored": int(cells.doublet_score.isna().sum())}, **details}


def filter_pair(q, rna, protein, dec, isotypes):
    f = dec["filter"]
    cells = pd.read_csv(q / "cell_qc.csv", dtype={"cell_id": str, "donor": str}, float_precision="round_trip")
    require(rna.obs_names.equals(pd.Index(cells.cell_id)), "Cell QC join changed")
    keep = ((cells.total_counts >= f["min_counts"]) & (cells.n_genes_by_counts >= f["min_genes"])
            & (cells.pct_counts_mt <= f["max_pct_mt"]) & (cells.doublet_score <= f["max_doublet_score"]))
    if protein is not None:
        keep &= cells.adt_total_counts >= f["min_adt_counts"]
    genes = rna.X[keep.to_numpy()].getnnz(axis=0) >= f["min_cells_per_gene"]
    require(genes.any(), "QC excluded all RNA features")
    keep &= np.asarray(rna.X[:, genes].sum(axis=1)).ravel() > 0
    before = cells.groupby("donor").size()
    after = cells[keep].groupby("donor").size().reindex(before.index, fill_value=0)
    require((after > 0).all(), "A donor was lost entirely. Reassess the study cohort and repeat intake")
    low = after[after < f["min_cells_per_donor"]].to_dict()
    reasons = dec.get("donor_justifications", {})
    require(isinstance(reasons, dict) and set(reasons) == set(low)
            and all(isinstance(s, str) and len(s.strip()) >= 40 for s in reasons.values()),
            f"Provide written donor_justifications for each under-minimum donor {low}")
    audit = pd.DataFrame({"before": before, "after": after, "justification": pd.Series(reasons)})
    audit.to_csv(q / "filter_audit.csv", index_label="donor")
    keep = keep.to_numpy()
    if protein is not None:
        detected = protein.X[keep].getnnz(axis=0) > 0
        protein = protein[keep, detected].copy()
        require(set(isotypes) <= set(protein.var_names) and protein.n_vars - len(isotypes) >= 3,
                "Need detected isotypes and at least three non-control ADTs")
    return rna[keep, genes].copy(), protein
