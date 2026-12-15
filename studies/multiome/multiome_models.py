"""Sparse embeddings, donor pseudobulk fits and descriptive local concordance."""
from importlib.metadata import version
from pathlib import Path
import subprocess
import tempfile

import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse
from scipy.io import mmwrite
from scipy.stats import false_discovery_control, rankdata
from sklearn.decomposition import TruncatedSVD

from chromatin import collapse, donor_design, require, total, unsupported

SEED = 1729
PEAK_ONLY = ("Peak-only TMM assumes most accessible regions are stable. "
             "Global shifts in accessibility may be normalized away.")


def lsi(a, out):
    depth = total(a.X)
    require(np.ptp(depth) > 0, "Constant depth prevents LSI depth audit")
    tf = a.X.multiply((1e4 / depth)[:, None]).tocsr()
    tf.data = np.log1p(tf.data)
    idf = np.log1p(a.n_obs / a.X.getnnz(axis=0))
    k = min(30, min(a.shape) - 1)
    svd = TruncatedSVD(n_components=k, n_iter=10, random_state=SEED)
    scores = svd.fit_transform(tf.multiply(idf).tocsr())
    variable = (scores.std(axis=0) > 1e-10) & (svd.singular_values_ > 1e-10)
    r = np.zeros(k)
    for j in np.flatnonzero(variable):
        r[j] = np.corrcoef(scores[:, j], depth)[0, 1]
    use = variable & np.isfinite(r) & (np.abs(r) <= .7)
    audit = pd.DataFrame({"component": np.arange(1, k+1), "depth_r": r,
                          "variable": variable, "retained": use})
    audit.to_csv(out / "lsi_depth.csv", index=False)
    require(use.sum() >= 2, "Insufficient depth-independent LSI components")
    pd.DataFrame(scores[:, use], index=a.obs_names,
                 columns=[f"LSI_{i+1}" for i in range(use.sum())]).to_csv(out / "lsi.csv", index_label="cell_id")
    return audit.loc[~use, "component"].tolist()


def aggregate(x, obs, meta):
    assignment = sparse.csr_matrix((np.ones(len(obs), dtype=np.int64),
                                    (meta.index.get_indexer(obs.donor), obs.index.to_numpy())),
                                   shape=(len(meta), x.shape[0]))
    return (assignment @ x).toarray()


def pseudobulk(a, rna, numerator, out):
    groups, skipped = [], {}
    for kind, frame in a.obs.reset_index(drop=True).groupby("cell_type", observed=True, sort=True):
        try:
            meta, design = donor_design(frame, numerator)
        except ValueError as exc:
            skipped[kind] = {"reason": str(exc), "cells": len(frame), "donors": frame.donor.nunique()}
            continue
        folder = out / f"pb_{len(groups):03d}"
        folder.mkdir()
        meta.assign(n_cells=frame.donor.value_counts()).to_csv(folder / "donors.csv")
        design.to_csv(folder / "design.csv")
        data = {}
        for key, obj in (("atac", a), ("rna", rna)):
            if obj is None:
                continue
            counts = pd.DataFrame(aggregate(obj.X, frame, meta), index=meta.index, columns=obj.var_names)
            mask = unsupported(counts, design)
            pd.DataFrame({"feature_id": counts.columns, "empty_stratum": mask}).to_csv(
                folder / f"{key}_support.csv", index=False)
            eligible = counts.loc[:, ~mask]
            require(eligible.shape[1] >= 2 and (eligible.sum(axis=1) > 0).all(),
                    f"{kind} {key} lacks supported features or libraries")
            eligible.T.to_csv(folder / f"{key}.csv", index_label="feature_id")
            data[key] = eligible
        if "background_bins" in a.obsm:
            bg = aggregate(a.obsm["background_bins"], frame, meta)
            pd.DataFrame(bg.T, columns=meta.index).to_csv(folder / "background.csv", index_label="bin")
        groups.append((kind, folder, meta, design, data))
    require(groups, "No replicated donor design by cell type")
    return groups, skipped


def run_r(root, out, groups, a, rna):
    with tempfile.TemporaryDirectory() as work:
        tmp = Path(work)
        if rna is not None:
            require(rna.n_obs > 10, "Insufficient paired cells for WNN")
            for key, obj in (("atac", a), ("rna", rna)):
                mmwrite(tmp / f"{key}.mtx", obj.X.T, symmetry="general")
            x = sc.pp.normalize_total(rna, target_sum=1e4, inplace=False)["X"]
            x = sc.pp.log1p(x, copy=True)
            k = min(30, min(x.shape)-1)
            pcs = sc.pp.pca(x, n_comps=k, svd_solver="arpack", random_state=SEED)
            pd.DataFrame(pcs, index=a.obs_names, columns=[f"PC_{i+1}" for i in range(k)]).to_csv(
                tmp / "pca.csv", index_label="cell_id")
        p = subprocess.run(["Rscript", "--vanilla", "scripts/model.R", root / ".geo-qc/R-library",
                            tmp, *(g[1].name for g in groups)], cwd=out, text=True, capture_output=True)
        require(not p.returncode, f"R fit failed\n{p.stdout}\n{p.stderr}")
        (out / "R_log.txt").write_text(p.stdout + p.stderr)
    if rna is None:
        return None
    w = pd.read_csv(out / "wnn_weights.csv", dtype={"cell_id": str}, keep_default_na=False)
    require(w.cell_id.tolist() == a.obs_names.tolist(), "WNN barcode mismatch")
    w["collapse"] = collapse(w[["RNA.weight", "ATAC.weight"]].to_numpy())
    w.to_csv(out / "wnn_weights.csv", index=False)
    return {"collapsed_cells": int(w.collapse.sum()), "mean_rna_weight": float(w["RNA.weight"].mean()),
            "mean_atac_weight": float(w["ATAC.weight"].mean())}


def fit_rna(counts, meta, design):
    from pydeseq2.dds import DeseqDataSet
    from pydeseq2.ds import DeseqStats
    require(version("pydeseq2") == "0.5.2", "Require PyDESeq2 0.5.2")
    fit = DeseqDataSet(counts=counts, metadata=meta, design=design, fit_type="mean",
                       refit_cooks=False, size_factors_fit_type="poscounts", n_cpus=1, quiet=True)
    fit.deseq2()
    contrast = (design.columns == "treated").astype(float)
    stats = DeseqStats(fit, contrast=contrast, independent_filter=False, n_cpus=1, quiet=True)
    stats.summary()
    return stats.results_df.rename_axis("feature_id"), np.asarray(fit.obs["size_factors"])


def check_bh(frame, prefix=""):
    p = frame[prefix + "pvalue"]
    q = frame[prefix + "padj"]
    valid = p.notna()
    require(valid.any() and valid.equals(q.notna()) and np.isfinite(
        frame.loc[valid, prefix + "log2FoldChange"]).all(), "Invalid model output")
    np.testing.assert_allclose(q[valid], false_discovery_control(p[valid]), rtol=1e-8, atol=1e-15)


def cis(kind, a, rna, data, sizes, window=100000):
    # Spearman correlation of library-normalized donor sums. Evaluate only
    # supported features and nearby TSSs on the same chromosome.
    ranks = {}
    for key, counts in data.items():
        values = counts.to_numpy() / sizes[key][:, None]
        z = rankdata(values, axis=0)
        z -= z.mean(axis=0)
        norm = np.linalg.norm(z, axis=0)
        ranks[key] = pd.DataFrame(z / np.where(norm > 0, norm, np.nan), columns=counts.columns)
    genes = rna.var.loc[data["rna"].columns]
    peaks = a.var.loc[data["atac"].columns]
    for chrom, sub in genes.groupby("chr", observed=True):
        sub = sub.sort_values("tss")
        for peak, row in peaks[peaks.chr == chrom].iterrows():
            center = (int(row.start) + int(row.end)) // 2
            left = sub.tss.searchsorted(center-window)
            right = sub.tss.searchsorted(center+window, side="right")
            for gene, tss in sub.tss.iloc[left:right].items():
                rho = ranks["atac"][peak] @ ranks["rna"][gene]
                if np.isfinite(rho):
                    yield kind, peak, gene, center-int(tss), len(data["atac"]), np.clip(rho, -1, 1)


def results(out, groups, a, rna):
    frames, links, fits = {"atac": [], "rna": []}, [], {}
    for kind, folder, meta, design, data in groups:
        df = len(meta) - design.shape[1]
        sizes = {}
        summary = {"folder": folder.name, "donors": len(meta), "residual_df": df,
                   "donors_per_condition": meta.condition.value_counts().to_dict()}
        for key, counts in data.items():
            edge = pd.read_csv(folder / f"{key}_edger.csv", dtype={"feature_id": str},
                               keep_default_na=False).set_index("feature_id")
            require(edge.index.equals(counts.columns), "edgeR IDs changed")
            check_bh(edge)
            if key == "atac":
                check_bh(edge, "voom_")
                table = edge
                lib = pd.read_csv(folder / "atac_sizes.csv", dtype={"donor": str}, keep_default_na=False)
                require(lib.donor.tolist() == meta.index.tolist(), "ATAC donor order changed")
                sizes[key] = lib.effective_size.to_numpy()
                n = a.n_vars
            else:
                de, sizes[key] = fit_rna(counts, meta, design)
                require(de.index.equals(counts.columns), "PyDESeq2 IDs changed")
                check_bh(de)
                table = de.join(edge.add_prefix("edgeR_"))
                n = rna.n_vars
            frames[key].append(table.reset_index().assign(assay=key, cell_type=kind, n_donors=len(meta),
                                                          residual_df=df))
            summary[key] = {"withheld_empty_stratum": n-len(table), "eligible": len(table),
                            "tested": int(table.padj.notna().sum())}
        fits[kind] = summary
        if rna is not None:
            links.extend(cis(kind, a, rna, data, sizes))
    if rna is not None:
        pd.DataFrame(links, columns=["cell_type", "peak_id", "gene_id", "distance_bp", "n_donors",
                                     "spearman_rho"]).to_csv(out / "cis_peak_gene_links.csv", index=False)
    claims = []
    for key, filename in (("atac", "differential_accessibility.csv"), ("rna", "differential_expression.csv")):
        if not frames[key]:
            continue
        table = pd.concat(frames[key], ignore_index=True)
        table.to_csv(out / filename, index=False)
        top = table.dropna(subset=["padj"]).sort_values(["padj", "cell_type", "feature_id"]).head(6)
        claims.append(top[["assay", "cell_type", "feature_id", "log2FoldChange", "padj", "n_donors"]])
    pd.concat(claims).to_csv(out / "claims_table.csv", index=False)
    return fits
