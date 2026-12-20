#!/usr/bin/env python3
"""Replay the pinned single-study airway bulk RNA-seq fixture."""
import argparse
import csv
import hashlib
from importlib.metadata import version
import json
import os
from pathlib import Path
import platform
import shutil
import subprocess
import sys
import tarfile
import tempfile
import warnings

from run_critic import verify_gate
from stage_preflight import small_sample_reasons

import data_forensics as integrity

ROOT = Path(__file__).resolve().parents[1]
ACCESSION = "GSE52778"
SOURCE = "https://bioconductor.org/packages/3.18/data/experiment/src/contrib/airway_1.22.0.tar.gz"
SOURCE_HASH = "79713bc8a6078ba93f306e5e8e7ba74aa09b7fb354153112e48dedaf0c5f45f7"
NUMERATOR, DENOMINATOR = "Dexamethasone", "Untreated"
QUESTION = "Which gene-level abundance changes are associated with dexamethasone within paired airway smooth muscle cell lines?"
THRESHOLDS = {"min_count": 10, "min_samples": 2}


def write_json(path, content):
    path.write_text(json.dumps(content, indent=2, allow_nan=False) + "\n")


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def python(script, *args):
    subprocess.run([sys.executable, "-B", str(ROOT / "scripts" / script), *map(str, args)],
                   cwd=ROOT, check=True)


def intake(run, archive, geo, fixture):
    dest = run / "01_download"
    with tarfile.open(archive, "r:gz") as package:
        member = package.extractfile("airway/data/gse.rda")
        with member, (dest / "source_gse.rda").open("xb") as local:
            shutil.copyfileobj(member, local)
    subprocess.run(["Rscript", "--vanilla", str(ROOT / "scripts/extract_airway.R"),
                    str(dest / "source_gse.rda"), str(dest)], check=True)
    if geo:
        receipt = json.loads((geo / "scout_index.json").read_text())
        if receipt.get("accession") != ACCESSION or receipt.get("status") != "METADATA_ONLY":
            raise ValueError("GEO preflight receipt does not match the airway series.")
        shutil.copytree(geo, dest / "geo_preflight")
    counts, meta = dest / "length_scaled_counts.csv", dest / "samples.csv"
    python("validate_design.py", "--counts", counts, "--meta", meta, "--no-batch", "--donor-col", "donor",
           "--numerator", NUMERATOR, "--denominator", DENOMINATOR, "--out", dest / "design_gate.json")

    with meta.open(newline="") as sample_file:
        sample_rows = list(csv.DictReader(sample_file))
    ids = [row["sample_id"] for row in sample_rows]
    units = {}
    for row in sample_rows:
        units.setdefault(row["condition"], set()).add(row["donor"])
    write_json(dest / "manifest.json", {
        "accession": ACCESSION, "archive_url": SOURCE, "airway_package": "1.22.0",
        "archive_sha256": SOURCE_HASH, "verification_mode": "matched_pinned_local_sha256",
        "geo_preflight": "geo_preflight/scout_index.json" if geo else None,
        "included_samples": [{"sample_id": sample_id, "reason": "Member of a complete donor pair in the packaged fixture."}
                             for sample_id in ids], "excluded_samples": [],
        "not_downloaded": ["GEO/SRA FASTQs", "additional GEO samples outside the packaged fixture"],
        "retained_source": "source_gse.rda", "retained_source_sha256": digest(dest / "source_gse.rda"),
    })
    write_json(dest / "feasibility_report.json", {
        "verdict": "GO_WITH_CAVEATS", "question": QUESTION, "biological_n_donors": 4,
        "biological_units_per_condition": {condition: len(donors) for condition, donors in units.items()},
        "caveats": ["Public packaged fixture, four donor cell lines.", "Technical batch is not recorded.",
                    "Quantified Salmon estimates, with no FASTQ-level QC."],
    })
    write_json(run / "execution_plan.json", {"accession": ACCESSION, "ncbi_taxon_id": 9606,
               "skill": "geo-bulk-rnaseq", "design": "~ donor + condition", "fixture": fixture})
    (dest / "download_subset.sh").write_text(
        '#!/bin/sh\nset -eu\narchive="${1:-airway_1.22.0.tar.gz}"\n'
        'test ! -e "$archive"\ntmp=$(mktemp "${archive}.XXXXXX")\ntrap \'rm -f "$tmp"\' EXIT\n'
        f'curl -fLSs --retry 2 "{SOURCE}" -o "$tmp"\n'
        f'test "$(shasum -a 256 "$tmp" | cut -d " " -f 1)" = "{SOURCE_HASH}"\n'
        'mv "$tmp" "$archive"\n')


def export_plot(fig, where, name):
    fig.savefig(where / f"{name}.pdf", bbox_inches="tight")
    fig.savefig(where / f"{name}.png", dpi=300, bbox_inches="tight")


def analyze(run, caught=()):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np
    import pandas as pd
    from pydeseq2.dds import DeseqDataSet
    from pydeseq2.ds import DeseqStats
    from sklearn.decomposition import PCA

    plt.rcParams.update({"axes.spines.top": False, "axes.spines.right": False,
                         "font.size": 10, "pdf.fonttype": 42})
    intake_dir, qc, results = (run / name for name in ("01_download", "02_qc_and_prep", "04_results"))
    figures = qc / "plots"
    figures.mkdir()
    original = pd.read_csv(intake_dir / "salmon_gene_estimates.csv", index_col=0)
    model = pd.read_csv(intake_dir / "length_scaled_counts.csv", index_col=0)
    meta = pd.read_csv(intake_dir / "samples.csv", index_col=0).loc[model.columns]
    meta["condition"] = pd.Categorical(meta["condition"], categories=[DENOMINATOR, NUMERATOR])
    meta["donor"] = meta["donor"].astype("category")

    integrity.register(run,"bulk",THRESHOLDS)
    sample_qc = pd.DataFrame({"sum_estimated_counts": original.sum(), "zero_fraction": original.eq(0).mean(),
                              "na_fraction": original.isna().mean(), "min": original.min(), "max": original.max(),
                              "skew": original.skew()})
    for quantile in (.01, .25, .50, .75, .99):
        sample_qc[f"p{int(100*quantile):02}"] = original.quantile(quantile)
    sample_qc.join(meta).rename_axis("sample_id").to_csv(qc / "dist_stats.csv")
    pd.DataFrame({"mean_estimate": original.mean(axis=1), "zero_fraction": original.eq(0).mean(axis=1),
                  "na_fraction": original.isna().mean(axis=1)}).rename_axis("feature_id").to_csv(qc / "zero_audit.csv")
    write_json(qc / "qc_empirical.json", {"features": len(original), "samples": len(meta), "donors": 4,
               "all_zero": int(original.eq(0).all(axis=1).sum()), "na_values": int(original.isna().sum().sum())})
    write_json(qc / "qc_thresholds.json", THRESHOLDS)
    python("validate_design.py", "--thresholds-json", qc / "qc_thresholds.json", "--out", qc / "threshold_gate.json")
    keep = model.ge(THRESHOLDS["min_count"]).sum(axis=1).ge(THRESHOLDS["min_samples"])
    filtered = model.loc[keep]
    filtered.rename_axis("feature_id").to_csv(qc / "counts_qced.csv")
    python("validate_design.py", "--counts", qc / "counts_qced.csv", "--meta", intake_dir / "samples.csv",
           "--no-batch", "--donor-col", "donor", "--numerator", NUMERATOR, "--denominator", DENOMINATOR,
           "--out", intake_dir / "design_gate.json")
    write_json(qc / "matrix_registry.json", {"matrices": [
        {"path": "01_download/salmon_gene_estimates.csv", "scale": "fractional Salmon gene-level estimates",
         "permitted_use": ["source QC", "replay"]},
        {"path": "01_download/salmon_gene_tpm.csv", "scale": "Salmon TPM",
         "permitted_use": ["count derivation audit"]},
        {"path": "01_download/mean_effective_length.csv", "scale": "mean effective length across samples",
         "permitted_use": ["count derivation audit"]},
        {"path": "01_download/length_scaled_counts.csv", "scale": "rounded lengthScaledTPM count-scale derivative",
         "permitted_use": ["count model after filtering"]},
        {"path": "02_qc_and_prep/counts_qced.csv", "scale": "filtered rounded lengthScaledTPM count-scale derivative",
         "permitted_use": ["PyDESeq2 differential expression"]},
        {"path": "02_qc_and_prep/exploratory_vst.csv", "scale": "variance-stabilized",
         "permitted_use": ["exploratory PCA", "exploratory variance partition"]},
    ]})

    integrity.declare_bulk(run, intake_dir / "length_scaled_counts.csv", qc / "counts_qced.csv")
    with integrity.attempt(run):
        dds = DeseqDataSet(counts=filtered.T, metadata=meta, design="~ donor + condition",
                           n_cpus=1, refit_cooks=False, quiet=True)
        dds.deseq2()
        stats = DeseqStats(dds, contrast=["condition", NUMERATOR, DENOMINATOR], n_cpus=1, quiet=True)
        stats.run_wald_test()
        raw_wald = stats.p_values.copy()
        cooks_outliers = pd.Series(dds.cooks_outlier(), index=dds.var_names)
        stats.summary()
        de = stats.results_df.rename_axis("feature_id").sort_index()
        de.to_csv(results / "differential_expression.csv")
        dds.vst(use_design=False)
        vst = pd.DataFrame(dds.layers["vst_counts"].T, index=filtered.index, columns=filtered.columns)
        vst.rename_axis("feature_id").to_csv(qc / "exploratory_vst.csv")

        colors = {DENOMINATOR: "#17657b", NUMERATOR: "#bf5a38"}
        palette = [colors[str(value)] for value in meta["condition"]]
        donor_dummies = pd.get_dummies(meta["donor"], drop_first=True, dtype=float).to_numpy()
        condition = meta["condition"].eq(NUMERATOR).to_numpy(dtype=float)
        intercept = np.ones(len(meta))
        design = np.column_stack((intercept, condition, donor_dummies))
        values = vst.T.to_numpy()
        coeffs = np.linalg.lstsq(design, values, rcond=None)[0]
        adjusted = values - donor_dummies @ coeffs[2:]

        def residual_ss(matrix):
            fit = matrix @ np.linalg.lstsq(matrix, values, rcond=None)[0]
            return np.square(values - fit).sum(axis=0)

        full_ss = residual_ss(design)
        total_ss = residual_ss(intercept[:, None])
        safe_ss = np.where(total_ss > 0, total_ss, np.nan)
        fractions = pd.DataFrame({
            "donor_unique_fraction": (residual_ss(design[:, :2]) - full_ss) / safe_ss,
            "condition_unique_fraction": (residual_ss(design[:, [0, 2, 3, 4]]) - full_ss) / safe_ss,
            "residual_fraction": full_ss / safe_ss,
        }, index=vst.index)
        fractions.rename_axis("feature_id").to_csv(run / "03_confounders/variance_partition.csv")

        fig, axes = plt.subplots(1, 2, figsize=(9.0, 3.35), layout="constrained")
        axes[0].bar(range(8), sample_qc["sum_estimated_counts"] / 1e6, color=palette)
        axes[0].set(xticks=range(8), xticklabels=[s[-4:] for s in meta.index],
                    xlabel="Run accession suffix", ylabel="Estimated counts (millions)", title="Library totals")
        mean = original.mean(axis=1).to_numpy()
        zeros = original.eq(0).mean(axis=1).to_numpy()
        axes[1].hexbin(np.log10(1 + mean), zeros, gridsize=42, bins="log", cmap="Blues", mincnt=1)
        axes[1].set(xlabel="log10(1 + mean estimate)", ylabel="Zero fraction across samples", title="Abundance and zeros")
        export_plot(fig, figures, "qc_overview")
        plt.close(fig)

        fig, axes = plt.subplots(1, 2, figsize=(9.0, 3.5), layout="constrained")
        pc_tables = []
        high_var = np.argsort(values.var(axis=0), kind="stable")[-500:]
        for ax, label, matrix in zip(axes, ("Before donor adjustment", "After donor adjustment"), (values, adjusted)):
            projection = PCA(n_components=2, svd_solver="full")
            scores = projection.fit_transform(matrix[:, high_var])
            for donor in meta["donor"].cat.categories:
                indices = np.flatnonzero(meta["donor"].eq(donor).to_numpy())
                ax.plot(*scores[indices].T, color="#a9b5b8", zorder=1, linewidth=1)
            for group, color in colors.items():
                selected = meta["condition"].eq(group)
                ax.scatter(*scores[selected].T, color=color, label=group, s=36, zorder=2)
            share = projection.explained_variance_ratio_ * 100
            ax.set(title=label, xlabel=f"PC1 ({share[0]:.1f}%)", ylabel=f"PC2 ({share[1]:.1f}%)")
            pc_tables.append(pd.DataFrame(scores, columns=["PC1", "PC2"], index=meta.index).assign(view=label))
        axes[0].legend(frameon=False, loc="best", fontsize=8)
        export_plot(fig, figures, "donor_pca")
        plt.close(fig)
        pd.concat(pc_tables).rename_axis("sample_id").to_csv(run / "03_confounders/pca_scores.csv")

        fig, ax = plt.subplots(figsize=(7.1, 3.25), layout="constrained")
        hit = de["padj"].lt(.05)
        ax.scatter(de.loc[~hit, "baseMean"], de.loc[~hit, "log2FoldChange"], color="#849a9b", s=3, alpha=.26)
        ax.scatter(de.loc[hit, "baseMean"], de.loc[hit, "log2FoldChange"], color="#17657b", s=6, alpha=.7)
        ax.axhline(0, color="#607176", linewidth=.8)
        ax.set(xscale="log", xlabel="Mean normalized count", ylabel="log2 fold change", title="Dexamethasone versus untreated")
        export_plot(fig, figures, "differential_expression")
        plt.close(fig)

        ready = de.dropna(subset=["padj", "lfcSE"]).copy()
        top = ready.assign(abs_effect=ready["log2FoldChange"].abs()).sort_values(
            ["padj", "abs_effect"], ascending=[True, False], kind="stable").head(6).drop(columns="abs_effect")
        cols = ["log2FoldChange", "lfcSE", "padj"]
        top.loc[:, cols].to_csv(results / "claims_table.csv")
        write_json(results / "analysis_summary.json", {
            "features_source": len(original), "features_modeled": len(de), "features_tested": int(de["padj"].notna().sum()), "features_fdr_available": int(de["padj"].notna().sum()),
            "features_fdr_lt_0_05": int(hit.sum()), "all_zero_source": int(original.eq(0).all(axis=1).sum()),
            "sample_ids": meta.index.tolist(), "samples": len(meta), "donors": 4,
            "library_min_millions": float(sample_qc["sum_estimated_counts"].min()/1e6),
            "library_max_millions": float(sample_qc["sum_estimated_counts"].max()/1e6),
            "median_donor_unique_fraction": float(fractions["donor_unique_fraction"].median()),
            "median_condition_unique_fraction": float(fractions["condition_unique_fraction"].median()),
        })
        from airway_audit import write_audit
        write_audit(run, ROOT / "scripts/extract_airway.R", raw_wald, cooks_outliers)
        version_record = {"python": platform.python_version(), "platform": platform.platform(),
                          "model_warnings": list(dict.fromkeys(str(item.message) for item in caught
                                                              if "pydeseq2" in item.filename)),
                          "packages": {name: version(name) for name in
                                       ("pydeseq2", "numpy", "pandas", "matplotlib", "reportlab", "jsonschema")}}
        write_json(run / "04_results/runtime.json", version_record)
    return version_record


def write_proposal(run, model_warnings):
    """Stage 2 proposal, including the caveats stage_preflight.py --stage gate_a requires."""
    design = json.loads((run / "01_download/design_gate.json").read_text())
    with (run / "01_download/samples.csv").open(newline="") as handle:
        rows = list(csv.DictReader(handle))
    units = {}
    for row in rows:
        units.setdefault(row["condition"], set()).add(row["donor"])
    units = {condition: len(donors) for condition, donors in units.items()}
    text = (
        "# Airway benchmark review\n\n"
        "A paired negative-binomial model compares dexamethasone with untreated samples using a donor fixed effect. "
        "Input was processed with the lengthScaledTPM formula, filtered at 10 counts in at least two samples, "
        "and tested with a two-sided Wald contrast and BH FDR. Batch is not available. "
        "The benchmark covers eight samples from four donor cell lines. Interpret it as a within-donor result "
        "for this public subset.\n\n"
        "See run/04_results/airway_audit.json for the hash-bound source replay, count reconstruction, "
        "filter reconciliation, and independent BH check. run/04_results/fdr_audit.csv records every "
        "fitted feature, the pre-Cook Wald p-value, eligibility and recomputed adjusted p-value. "
    )
    if small_sample_reasons(run, design):
        text += (
            "\n\n## Small-sample caveat\n\n"
            f"The donor-blocked design leaves {design.get('residual_df')} residual degrees of freedom, with "
            f"{min(units.values())} donor cell lines per condition "
            f"({', '.join(f'{k} {v}' for k, v in units.items())}). Dispersion estimates are fragile at this size, "
            "so effect sizes and adjusted p-values are provisional. Gene-level results should not be described "
            "as validated, robust, or confirmed.\n"
        )
    warnings_seen = list(dict.fromkeys(model_warnings))
    if warnings_seen:
        text += "\n## Model warnings\n\n" + "".join(f"- {item}\n" for item in warnings_seen)
    (run / "05_review/stage2_proposal.md").write_text(text)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", required=True, type=Path)
    parser.add_argument("--run-dir", required=True, type=Path)
    parser.add_argument("--geo-preflight", type=Path)
    parser.add_argument("--prepare-only", action="store_true", help="Prepare evidence for live review.")
    args = parser.parse_args()
    archive, run = args.archive.resolve(), args.run_dir.resolve()
    if digest(archive) != SOURCE_HASH:
        parser.error("The archive does not match the pinned airway 1.22.0 SHA-256.")
    run.mkdir(parents=True, exist_ok=False)
    for name in ("01_download", "02_qc_and_prep", "03_confounders", "04_results", "05_review"):
        (run / name).mkdir()
    with tempfile.TemporaryDirectory(prefix="airway-matplotlib-") as cache:
        os.environ.setdefault("MPLCONFIGDIR", cache)
        # A --prepare-only run is evidence for a live review ("fixture": false); the replay uses mock reviewers
        # and stays a fixture. visual_gate.py refuses to package a fixture-marked run as live.
        integrity.preregister(run,"bulk",THRESHOLDS)
        intake(run, archive, args.geo_preflight, fixture=not args.prepare_only)
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            version_record = analyze(run, caught)
    write_proposal(run, version_record["model_warnings"])
    integrity.disclose(run, run / "05_review/stage2_proposal.md")
    for filename in ("run_airway.py", "extract_airway.R", "validate_design.py", "run_critic.py", "visual_gate.py",
                     "gate_verify.py", "airway_audit.py", "airway_report.py", "stage_preflight.py"):
        target = run / "04_results/scripts"
        target.mkdir(exist_ok=True)
        shutil.copy2(ROOT / "scripts" / filename, target)
    if args.prepare_only:
        print(f"Review evidence ready: {run}")
        return
    python("run_critic.py", "--run-dir", run, "--stage", "stage2", "--fixture",
           "--gemini-adapter", "mock", "--codex-adapter", "mock")
    verify_gate(run, "stage2", fixture=True, project_root=ROOT)
    from airway_report import package
    package(run, ROOT, fixture=True)                  # matches execution_plan.json "fixture": true
    print(f"Fixture complete: {run / 'final_handoff'}")


if __name__ == "__main__":
    main()
