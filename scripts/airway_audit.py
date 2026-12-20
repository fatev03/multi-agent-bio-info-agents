"""Reconcile the Airway source, fitted counts, and multiple-testing results."""

import hashlib
import json
from pathlib import Path
import subprocess
import tempfile

import numpy as np
import pandas as pd


def verify_counts(run, extractor):
    intake = run / "01_download"
    exports = ("salmon_gene_estimates.csv", "salmon_gene_tpm.csv", "mean_effective_length.csv",
               "length_scaled_counts.csv", "samples.csv")
    with tempfile.TemporaryDirectory(prefix="airway-source-replay-") as directory:
        subprocess.run(["Rscript", "--vanilla", str(extractor), str(intake / "source_gse.rda"),
                        directory], check=True)
        for name in exports:
            if digest(Path(directory) / name) != digest(intake / name):
                raise ValueError(f"Source replay mismatch: {name}")

    original, tpm, lengths, unfiltered = [
        pd.read_csv(intake / name, index_col=0) for name in exports[:4]
    ]
    samples = pd.read_csv(intake / "samples.csv", dtype=str)["sample_id"].tolist()
    fitted = pd.read_csv(run / "02_qc_and_prep/counts_qced.csv", index_col=0)
    manifest = json.loads((intake / "manifest.json").read_text())
    included = [row["sample_id"] for row in manifest["included_samples"]]
    source_hash = digest(intake / "source_gse.rda")
    if source_hash != manifest["retained_source_sha256"]:
        raise ValueError("Retained source hash differs from the intake manifest")
    if (len(samples) != len(set(samples)) or
            any(list(ids) != samples for ids in
                (included, original.columns, unfiltered.columns, tpm.columns, fitted.columns))):
        raise ValueError("Intake, source matrices, fitted counts and metadata must align exactly")
    if (not original.index.is_unique or
            any(not frame.index.equals(original.index) for frame in (tpm, lengths, unfiltered))):
        raise ValueError("Source and intermediate feature IDs must align exactly")

    weighted = tpm.mul(lengths["mean_effective_length"], axis=0)
    reconstructed = weighted.mul(original.sum() / weighted.sum(), axis=1)
    np.testing.assert_array_equal(np.rint(reconstructed.to_numpy()), unfiltered.to_numpy())
    thresholds = json.loads((run / "02_qc_and_prep/qc_thresholds.json").read_text())
    keep = unfiltered.ge(thresholds["min_count"]).sum(axis=1).ge(thresholds["min_samples"])
    pd.testing.assert_frame_equal(
        unfiltered.loc[keep].rename_axis("feature_id"), fitted, check_exact=True
    )
    return {
        "source_features": len(original), "fitted_features": len(fitted),
        "samples": samples, "source_export_match": "byte-identical independent R extraction",
        "length_scaled_reconstruction_exact": True, "fitted_filter_exact": True,
        "thresholds": thresholds,
    }


def audit_fdr(run, raw_wald, cooks_outliers):
    results = run / "04_results"
    output = pd.read_csv(results / "differential_expression.csv", index_col="feature_id",
                         dtype={"feature_id": str}, float_precision="round_trip")
    claims = pd.read_csv(results / "claims_table.csv", index_col="feature_id",
                         dtype={"feature_id": str}, float_precision="round_trip")
    source = pd.read_csv(run / "02_qc_and_prep/counts_qced.csv", index_col="feature_id", dtype={"feature_id": str})
    if not output.index.is_unique or not output.index.equals(source.sort_index().index):
        raise ValueError("Differential expression features differ from the fitted count rows")
    wald = raw_wald.reindex(output.index)
    cooks = cooks_outliers.reindex(output.index)
    if cooks.isna().any():
        raise ValueError("Cook's filter mask failed to align")

    pvalues = wald.mask(cooks)
    np.testing.assert_allclose(pvalues, output["pvalue"], rtol=1e-14, atol=0)
    has_fdr = output["padj"].notna()
    cutoff = float(output.loc[has_fdr, "baseMean"].min())
    eligible = pvalues.notna() & output["baseMean"].ge(cutoff)
    np.testing.assert_array_equal(eligible, has_fdr)
    sorted_p = pvalues.loc[eligible].sort_values()
    if not sorted_p.between(0, 1).all() or sorted_p.empty:
        raise ValueError("Invalid probability values in the BH family")
    ranks = np.arange(1, len(sorted_p) + 1)
    scaled = sorted_p.to_numpy() * (len(sorted_p) / ranks)
    adjusted = np.minimum(1, np.minimum.accumulate(scaled[::-1])[::-1])
    recomputed = pd.Series(adjusted, index=sorted_p.index).reindex(output.index)
    np.testing.assert_allclose(recomputed, output["padj"], rtol=1e-14, atol=0)
    if not claims.index.is_unique or not claims.equals(output.loc[claims.index, claims.columns]):
        raise ValueError("Selected findings differ from the result table")
    discovery_count = int(recomputed.lt(0.05).sum())
    summary = json.loads((results / "analysis_summary.json").read_text())
    if (len(output), int(eligible.sum()), int(eligible.sum()), discovery_count) != (
        summary["features_modeled"],
        summary["features_tested"], summary["features_fdr_available"], summary["features_fdr_lt_0_05"]
    ):
        raise ValueError("Model, BH family, or discovery totals differ from the summary")

    reason = pd.Series("eligible", index=output.index)
    reason.loc[~eligible] = "below_independent_filter_cutoff"
    reason.loc[wald.isna()] = "missing_wald_pvalue"
    reason.loc[cooks] = "cooks_outlier"
    pd.DataFrame({
        "base_mean": output["baseMean"], "raw_wald_p": wald, "p_after_cooks": pvalues,
        "eligible": eligible, "eligibility_reason": reason, "reported_padj": output["padj"],
        "recomputed_padj": recomputed,
    }).to_csv(results / "fdr_audit.csv")
    return {
        "adjustment": "Benjamini–Hochberg on the selected PyDESeq2 independent-filter family",
        "lowest_eligible_base_mean": cutoff, "model_features": len(output),
        "eligible_features": int(eligible.sum()), "eligibility_reasons": reason.value_counts().to_dict(),
        "discoveries_fdr_lt_0_05": discovery_count, "claim_rows_reconciled": len(claims),
        "adjusted_values_match": True, "comparison_relative_tolerance": 1e-14,
    }


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def write_audit(run, extractor, raw_wald, cooks_outliers):
    counts = verify_counts(run, extractor)
    fdr = audit_fdr(run, raw_wald, cooks_outliers)
    inputs = {
        "source": "01_download/source_gse.rda", "metadata": "01_download/samples.csv",
        "manifest": "01_download/manifest.json", "estimates": "01_download/salmon_gene_estimates.csv",
        "tpm": "01_download/salmon_gene_tpm.csv", "lengths": "01_download/mean_effective_length.csv",
        "unfiltered": "01_download/length_scaled_counts.csv", "counts": "02_qc_and_prep/counts_qced.csv",
        "thresholds": "02_qc_and_prep/qc_thresholds.json", "results": "04_results/differential_expression.csv",
        "claims": "04_results/claims_table.csv", "fdr_audit": "04_results/fdr_audit.csv",
        "summary": "04_results/analysis_summary.json",
    }
    report = {
        "kind": "airway_audit", "tier": "A", "verified": True, "status": "PASS", "errors": [],
        "counts": counts, "fdr": fdr,
        "inputs": {
            key: {"path": "../" + name, "sha256": digest(run / name)} for key, name in inputs.items()
        },
    }
    (run / "04_results/airway_audit.json").write_text(json.dumps(report, indent=2) + "\n")
