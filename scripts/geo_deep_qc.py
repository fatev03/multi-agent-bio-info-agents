"""Exploratory count QC and a matched edgeR sensitivity fit for GEO studies."""

import json
import os
from pathlib import Path
import subprocess
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import leaves_list, linkage
from scipy.spatial.distance import pdist, squareform
from sklearn.decomposition import PCA

from airway_audit import digest


ROOT = Path(__file__).resolve().parents[1]
PALETTE = ("#007d83", "#cb5b37", "#6460a6", "#9a6800", "#3b793b", "#9a3e73")
ALPHA = 0.05


def save(path, values):
    path.write_text(json.dumps(values, indent=2, allow_nan=False) + "\n")


def export(fig, plots, name):
    for extension in ("png", "pdf"):
        fig.savefig(plots / f"{name}.{extension}", dpi=300, bbox_inches="tight")
    plt.close(fig)


def style():
    plt.rcParams.update({"axes.spines.top": False, "axes.spines.right": False,
                         "font.size": 9, "pdf.fonttype": 42, "axes.titleweight": "bold"})


def plot_ordination(pc, embedding, metadata, variance, plots, name):
    colors = {condition: PALETTE[i % len(PALETTE)]
              for i, condition in enumerate(metadata["condition"].unique())}
    fig, axes = plt.subplots(1, 2, figsize=(9, 3.65), layout="constrained")
    for ax, coords, label in zip(axes, (pc, embedding), ("PCA", "UMAP")):
        for condition, color in colors.items():
            match = metadata["condition"].eq(condition).to_numpy()
            ax.scatter(*coords[match].T, label=condition, color=color, s=38)
            if len(metadata) <= 12:
                # Put nearby replicates on opposite sides in display space, leaving point coordinates intact.
                for i, (point, sample) in enumerate(zip(coords[match], metadata.index[match])):
                    shift = 7 if i % 2 == 0 else -10
                    ax.annotate(sample, point, xytext=(3, shift), textcoords="offset points",
                                fontsize=7, va="center")
        ax.margins(.21)
        ax.legend(frameon=False, fontsize=7, loc="best")
        ax.set_title(label)
    axes[0].set(xlabel=f"PC1 ({variance[0]:.1%})", ylabel=f"PC2 ({variance[1]:.1%})")
    axes[1].set(xlabel="UMAP 1", ylabel="UMAP 2")
    export(fig, plots, name)


def empirical(qc, raw, metadata, *, limit=500):
    """Write QC tables and figures before the model or the filter approval."""
    from importlib.metadata import version

    style()
    python_lib = ROOT / ".geo-qc/python"
    if str(python_lib) not in sys.path:
        sys.path.insert(0, str(python_lib))
    import umap

    plots = qc / "plots"
    plots.mkdir(exist_ok=True)
    colors = {condition: PALETTE[i % len(PALETTE)]
              for i, condition in enumerate(metadata["condition"].unique())}
    sample_colors = [colors[group] for group in metadata["condition"]]
    totals = raw.sum()
    top10 = raw.apply(lambda column: column.nlargest(10).sum()) / totals
    data = metadata.join(pd.DataFrame({
        "reads": totals, "detected_genes": raw.gt(0).sum(), "zero_fraction": raw.eq(0).mean(),
        "top10_fraction": top10, "raw_p50": raw.median(), "raw_p90": raw.quantile(.90),
        "raw_p99": raw.quantile(.99), "raw_max": raw.max(),
        "positive_median": raw.where(raw.gt(0)).median(),
    }))
    data.to_csv(qc / "sample_qc_scorecard.csv")

    edges = np.linspace(0, max(1.0, np.log10(raw.max().max())), 31)
    bins = {name: np.histogram(np.log10(raw[name][raw[name].gt(0)]), bins=edges)[0]
            for name in raw}
    pd.DataFrame({"log10_low": edges[:-1], "log10_high": edges[1:], **bins}).to_csv(
        qc / "raw_count_histogram.csv", index=False
    )
    x = np.arange(len(raw.columns))
    fig, axes = plt.subplots(2, 2, figsize=(9, 6), layout="constrained")
    for ax, values, title, label in (
        (axes[0, 0], totals/1e6, "Library depth", "Reads (millions)"),
        (axes[0, 1], top10 * 100, "Read concentration", "Reads in top 10 genes (%)"),
        (axes[1, 0], data["zero_fraction"] * 100, "Zeros in deposited counts", "Genes with zero reads (%)"),
    ):
        ax.bar(x, values, color=sample_colors)
        ax.set(title=title, ylabel=label, xticks=x, xticklabels=list(raw))
        ax.tick_params(axis="x", labelrotation=35, labelsize=7)
    ax = axes[1, 1]
    for name, color in zip(raw, sample_colors):
        ax.stairs(bins[name] / bins[name].sum(), edges, label=name, color=color, alpha=.7,
                  linestyle="-" if list(raw).index(name) % 2 == 0 else "--")
    ax.set(title="Positive raw counts", xlabel="log10(deposited count)", ylabel="Fraction of positive genes / bin")
    ax.legend(fontsize=6, frameon=False, ncol=2)
    export(fig, plots, "raw_distributions")

    log_cpm = np.log2(1 + raw.div(totals, axis=1).mul(1e6))
    variable = log_cpm.loc[raw.gt(0).sum(axis=1).ge(2) & log_cpm.var(axis=1).gt(0)]
    if len(variable) < 2:
        raise ValueError("Deep QC needs at least two variable features detected in at least two libraries")
    names = list(raw.columns)
    correlations = {method: variable.corr(method=method) for method in ("pearson", "spearman")}
    distances = pd.DataFrame(squareform(pdist(variable.T)), index=names, columns=names)
    distances.to_csv(qc / "sample_distance.csv", index_label="sample_id")
    for method, matrix in correlations.items():
        if not np.isfinite(matrix.to_numpy()).all():
            raise ValueError(f"{method} correlation is undefined for a constant sample profile")
        matrix.to_csv(qc / f"sample_{method}.csv", index_label="sample_id")

    order = [names[i] for i in leaves_list(linkage(squareform(distances.to_numpy()), method="average"))]
    annotations = len(names) <= 12
    shared_low = min(correlations[method].to_numpy().min() for method in correlations)
    low = np.floor(shared_low * 20) / 20
    fig, axes = plt.subplots(1, 3, figsize=(10, 4), layout="constrained")
    for ax, title, table in zip(axes, ("Pearson r", "Spearman rho", "Euclidean distance"),
                               (*correlations.values(), distances)):
        matrix = table.loc[order, order].to_numpy()
        distance = title == "Euclidean distance"
        image = ax.imshow(matrix, vmin=0 if distance else low, vmax=None if distance else 1,
                          cmap="magma_r" if distance else "viridis")
        ax.set(title=title, xticks=x, yticks=x, xticklabels=order, yticklabels=order)
        ax.tick_params(axis="x", labelrotation=65, labelsize=7)
        ax.tick_params(axis="y", labelsize=7)
        if annotations:
            for row, col in np.ndindex(matrix.shape):
                value = matrix[row, col]
                shade = image.cmap(image.norm(value))
                ink = "white" if sum(shade[:3]) < 1.4 else "black"
                ax.text(col, row, f"{value:.0f}" if distance else f"{value:.2f}", ha="center",
                        va="center", color=ink, fontsize=6)
        fig.colorbar(image, ax=ax, fraction=.05, shrink=.63)
    export(fig, plots, "sample_similarity")

    top = variable.var(axis=1).sort_values(ascending=False, kind="stable").head(limit).index
    profile = variable.loc[top].T
    (qc / "ordination_features.txt").write_text("\n".join(map(str, top)) + "\n")
    pca = PCA(n_components=2, svd_solver="full")
    pc = pca.fit_transform(profile)
    neighbors = min(3 if len(raw.columns) <= 10 else 15, len(raw.columns)-1)
    embedding = umap.UMAP(n_neighbors=neighbors, n_components=2, min_dist=.25,
                          init="random", random_state=42, n_jobs=1, metric="euclidean").fit_transform(profile)
    if not np.isfinite(embedding).all():
        raise ValueError("UMAP did not produce finite coordinates for every sample")
    pd.DataFrame(pc, index=metadata.index, columns=["PC1", "PC2"]).join(metadata).to_csv(qc / "pca_scores.csv")
    pd.DataFrame(embedding, index=metadata.index, columns=["UMAP1", "UMAP2"]).join(metadata).to_csv(
        qc / "umap_scores.csv"
    )
    plot_ordination(pc, embedding, metadata, pca.explained_variance_ratio_, plots, "ordination")

    tri = np.triu_indices(len(names), 1)
    save(qc / "deep_qc_summary.json", {
        "sample_ids": names, "input_features": len(raw), "similarity_features": len(variable),
        "ordination_features": len(top), "scale": "log2(1 + CPM) for similarity and embeddings only",
        "similarity_feature_rule": "Variable transformed abundance and detected in at least two libraries",
        "top10_fraction_range": [float(top10.min()), float(top10.max())],
        "pearson_range": [float(correlations["pearson"].to_numpy()[tri].min()),
                          float(correlations["pearson"].to_numpy()[tri].max())],
        "spearman_range": [float(correlations["spearman"].to_numpy()[tri].min()),
                           float(correlations["spearman"].to_numpy()[tri].max())],
        "pca_explained_variance_ratio": pca.explained_variance_ratio_.tolist(),
        "umap": {"version": version("umap-learn"), "seed": 42, "neighbors": neighbors,
                 "min_dist": .25, "init": "random", "metric": "euclidean",
                 "interpretation": "Descriptive only. Six or similarly few samples cannot establish stable clusters."},
    })


def publication_qc(qc):
    style()
    qc_summary = json.loads((qc / "deep_qc_summary.json").read_text())
    pc = pd.read_csv(qc / "pca_scores.csv", index_col="sample_id")
    umap = pd.read_csv(qc / "umap_scores.csv", index_col="sample_id")
    plot_ordination(pc[["PC1", "PC2"]].to_numpy(), umap[["UMAP1", "UMAP2"]].to_numpy(), pc,
                    qc_summary["pca_explained_variance_ratio"], qc / "plots", "ordination_report")
    zero = pd.read_csv(qc / "zero_audit.csv", usecols=["mean", "zero_fraction"])
    figure, axis = plt.subplots(figsize=(7.8, 2.45), layout="constrained")
    density = axis.hexbin(np.log10(1 + zero["mean"]), zero["zero_fraction"], gridsize=42,
                          mincnt=1, bins="log", cmap="GnBu")
    axis.set(xlabel="log10(1 + mean deposited count)", ylabel="Zero fraction", title="Zeros by mean abundance")
    figure.colorbar(density, ax=axis, label="Genes per bin")
    export(figure, qc / "plots", "zero_vs_abundance")


def run_sensitivity(run, model, diagnostic_inputs, de, design, numerator, denominator, config):
    results, qc = run / "04_results", run / "02_qc_and_prep"
    publication_qc(qc)
    env = os.environ.copy()
    env["R_LIBS_USER"] = str(ROOT / ".geo-qc/R-library")
    subprocess.run(["Rscript", "--vanilla", str(ROOT / "scripts/geo_edger.R"), str(qc / "counts_qced.csv"),
                    str(run / "01_download/samples.csv"), str(results), design, numerator, denominator,
                    str(ROOT / "env/geo-qc/R-packages.tsv")], env=env, check=True)
    edge = pd.read_csv(results / "edger_results.csv", index_col="feature_id", dtype={"feature_id": str},
                       float_precision="round_trip")
    if not edge.index.is_unique or set(edge.index) != set(de.index):
        raise ValueError("edgeR and PyDESeq2 must cover the same modeled features")
    ranked = edge["pvalue"].dropna().sort_values()
    adjusted = np.minimum(1, np.minimum.accumulate(
        (ranked.to_numpy() * (len(ranked) / np.arange(1, len(ranked)+1)))[::-1])[::-1])
    np.testing.assert_allclose(edge.loc[ranked.index, "padj"], adjusted, rtol=1e-12, atol=0)
    if not edge["pvalue"].between(0, 1).all():
        raise ValueError("Invalid edgeR p-values")
    merged = de[["log2FoldChange", "padj"]].join(edge[["log2FoldChange", "padj"]],
                                               lsuffix="_pydeseq2", rsuffix="_edger")
    primary = merged["padj_pydeseq2"].lt(ALPHA)
    sensitivity = merged["padj_edger"].lt(ALPHA)
    common = merged[["padj_pydeseq2", "padj_edger"]].notna().all(axis=1)
    lfc1, lfc2 = merged["log2FoldChange_pydeseq2"], merged["log2FoldChange_edger"]
    concordant = lfc1.mul(lfc2).gt(0)
    signed = lfc1.ne(0) & lfc2.ne(0) & lfc1.notna() & lfc2.notna()
    merged["classification"] = np.select(
        [~common, primary & sensitivity & concordant, primary & sensitivity, primary, sensitivity],
        ["unavailable_in_one_method", "both_same_direction", "both_direction_disagreement",
         "pydeseq2_only", "edger_only"], default="neither"
    )
    merged.to_csv(results / "method_comparison.csv")
    corr = float(lfc1.corr(lfc2, method="spearman"))
    summary = {
        "modeled_features": len(merged), "both_adjusted_available": int(common.sum()),
        "pydeseq2_fdr_lt_0_05": int(primary.sum()), "edger_fdr_lt_0_05": int(sensitivity.sum()),
        "both_fdr_lt_0_05": int((primary & sensitivity).sum()),
        "primary_only_common_universe": int((common & primary & ~sensitivity).sum()),
        "edger_only_common_universe": int((common & sensitivity & ~primary).sum()),
        "shared_same_direction": int((primary & sensitivity & concordant).sum()),
        "shared_opposite_direction": int((primary & sensitivity & ~concordant).sum()),
        "nonzero_direction_agreement": float(concordant[signed].mean()) if signed.any() else None,
        "lfc_spearman": corr if np.isfinite(corr) else None,
        "median_absolute_log2fc_difference": float(lfc1.sub(lfc2).abs().median()),
        "edger_bh_verified": True,
        "scope": "Same selected libraries, filtered integer counts, design, and contrast. Different normalization and model engines.",
    }

    if baseline_id := config.get("baseline_run"):
        if Path(baseline_id).name != baseline_id or baseline_id in {".", ".."}:
            raise ValueError("baseline_run must be a run folder name")
        baseline = ROOT / "runs" / baseline_id / "04_results/differential_expression.csv"
        if baseline.is_file():
            earlier = pd.read_csv(baseline, index_col="feature_id", dtype={"feature_id": str},
                                  float_precision="round_trip")
            summary["baseline"] = {"run_id": baseline_id, "sha256": digest(baseline),
                                   "primary_table_value_identical": bool(de.equals(earlier.reindex(de.index)))}
    save(results / "sensitivity_summary.json", summary)

    sizes = pd.DataFrame({"pydeseq2_size_factor": model.obs["size_factors"]})
    tmm = pd.read_csv(results / "edger_normalization.csv", index_col="sample_id")
    sizes = sizes.join(tmm)
    sizes["edger_relative_effective_library"] = sizes["effective_library_size"] / np.exp(
        np.log(sizes["effective_library_size"]).mean()
    )
    sizes.to_csv(results / "normalization_factors.csv", index_label="sample_id")
    diagnostics = model.var[["dispersions", "fitted_dispersions"]].copy()
    diagnostics.insert(0, "base_mean", de["baseMean"])
    diagnostics.to_csv(results / "dispersion_diagnostics.csv", index_label="feature_id")
    diagnostic_inputs.to_csv(results / "sample_influence.csv", index_label="sample_id")

    fig, axes = plt.subplots(2, 2, figsize=(9, 6.1), layout="constrained")
    ax = axes[0, 0]
    for series, color in (("dispersions", "#90a3a5"), ("fitted_dispersions", "#007d83")):
        ax.scatter(diagnostics["base_mean"], diagnostics[series], s=3, alpha=.35, label=series, color=color)
    ax.set(xscale="log", yscale="log", xlabel="Normalized mean count", ylabel="Dispersion", title="Dispersion fit")
    ax.legend(frameon=False, fontsize=7)
    ax = axes[0, 1]
    ax.scatter(de["baseMean"], de["log2FoldChange"], s=4, c=np.where(primary, "#007d83", "#b2bec1"), alpha=.45)
    ax.axhline(0, color="#708186", linewidth=.7)
    ax.set(xscale="log", xlabel="Normalized mean count", ylabel="PyDESeq2 log2 fold change", title="MA plot")
    ax = axes[1, 0]
    ax.scatter(lfc1, lfc2, s=4, c=np.where(primary & sensitivity, "#007d83", "#b2bec1"), alpha=.45)
    left, right = min(lfc1.min(), lfc2.min()), max(lfc1.max(), lfc2.max())
    ax.plot([left, right], [left, right], color="#708186", linewidth=.7)
    ax.set(xlabel="PyDESeq2 log2 fold change", ylabel="edgeR log2 fold change", title="Effect-size comparison")
    ax = axes[1, 1]
    sample_x = np.arange(len(sizes))
    ax.plot(sample_x, sizes["pydeseq2_size_factor"], "o-", color="#007d83", label="PyDESeq2")
    ax.plot(sample_x, sizes["edger_relative_effective_library"], "s--", color="#cb5b37", label="edgeR TMM")
    ax.set(xticks=sample_x, xticklabels=sizes.index, ylabel="Relative scale factor", title="Normalization factors")
    ax.tick_params(axis="x", labelrotation=25, labelsize=7)
    ax.legend(frameon=False, fontsize=7)
    export(fig, qc / "plots", "sensitivity")
    return summary


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description="Render publication figures from existing QC tables.")
    parser.add_argument("--qc-dir", type=Path, required=True)
    publication_qc(parser.parse_args().qc_dir)
