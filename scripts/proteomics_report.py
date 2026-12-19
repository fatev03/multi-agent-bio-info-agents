"""Bulk protein group diagnostics and packaging for verified Gate A runs.

Packaging goes through scripts/visual_gate.py: the handoff starts visual_inspection PENDING and release_status
BLOCKED_PENDING_VISUAL_REVIEW until a receipt binds a PASS to every rendered page."""
import json
from pathlib import Path
import shutil
import tempfile
from xml.sax.saxutils import escape

import numpy as np
import pandas as pd

from run_critic import sha256_file as digest
import visual_gate
import numeric_report

PLOT_SCRIPT = "04_results/scripts/proteomics_report.py"
FIGURES = {
    "distributions": {"sources": ["01_download/raw_intensities.csv", "02_qc_and_prep/zero_audit.csv"],
                      "plot_script": PLOT_SCRIPT,
                      "biological_unit": "Panel A: sample (observed log2 intensities per run). Panel B: protein "
                                         "group (mean observed intensity against missing fraction).",
                      "uncertainty": "Panel A shows boxplot quartiles and whiskers of observed values; panel B "
                                     "point values. Before filtering."},
    "similarity": {"sources": ["02_qc_and_prep/sample_pearson.csv", "02_qc_and_prep/pca_scores.csv"],
                   "plot_script": PLOT_SCRIPT,
                   "biological_unit": "sample (pairwise Pearson r of observed log2 values; exploratory PCA scores)",
                   "uncertainty": "None drawn. Correlations use pairwise-complete observations (denominators in "
                                  "sample_overlap.csv); PCA uses median fill for display only."},
}


def read(path):
    return json.loads(path.read_text())


def empirical(q, raw, meta, filters, order):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from sklearn.decomposition import PCA

    z = np.log2(raw.where(raw > 0))
    observed = z.notna()
    audit = pd.DataFrame({"mean_log2_observed": z.mean(axis=1), "zero_fraction": raw.eq(0).mean(axis=1),
                          "na_fraction": raw.isna().mean(axis=1), "missing_fraction": z.isna().mean(axis=1),
                          "observed_samples": observed.sum(axis=1)})
    for level, group in meta.groupby("condition"):
        audit["missing_fraction_" + level] = z[group.index].isna().mean(axis=1)
    audit.to_csv(q / "zero_audit.csv")
    stats = pd.DataFrame({"observed_groups": observed.sum(), "zero_fraction": raw.eq(0).mean(),
                          "na_fraction": raw.isna().mean(), "missing_fraction": z.isna().mean(),
                          "median_log2": z.median(), "p05_log2": z.quantile(.05), "p95_log2": z.quantile(.95)})
    stats.join(meta).to_csv(q / "dist_stats.csv")
    corr = z.corr(min_periods=2)
    corr.to_csv(q / "sample_pearson.csv")
    obs = observed.astype(int)
    (obs.T @ obs).to_csv(q / "sample_overlap.csv")
    # Protein-median fill is only used for the descriptive projection.
    variable = z.loc[(observed.sum(axis=1) >= 2) & (z.var(axis=1) > 0)]
    if len(variable) < 2:
        raise ValueError("PCA requires two variable proteins with multiple observations")
    pca = PCA(n_components=2, svd_solver="full")
    scores = pd.DataFrame(pca.fit_transform(variable.T.fillna(variable.median(axis=1))),
                          columns=["PC1", "PC2"], index=meta.index).join(meta)
    scores.to_csv(q / "pca_scores.csv")
    display = audit.dropna(subset=["mean_log2_observed"])
    rho = None
    if display.mean_log2_observed.nunique() > 1 and display.missing_fraction.nunique() > 1:
        rho = float(display.mean_log2_observed.corr(display.missing_fraction, method="spearman"))
    plots = q / "plots"
    plots.mkdir()
    n = meta.unit.nunique()

    def pair():
        fig, ax = plt.subplots(1, 2, figsize=(10, 4), layout="constrained")
        for a in ax:
            a.spines[["top", "right"]].set_visible(False)
            a.tick_params(labelsize=8)
        return fig, ax

    def export(fig, name, source):
        fig.supxlabel(f"Descriptive QC   /   {n} biological units   /   {source}", fontsize=8, color="#385262")
        for ext in ("pdf", "png"):
            fig.savefig(plots / f"{name}.{ext}", dpi=300)
        plt.close(fig)

    fig, (a, b) = pair()
    a.boxplot([z[c].dropna() for c in z], patch_artist=True, boxprops={"facecolor": "#96d4ce"},
              medianprops={"color": "#153447"}, flierprops={"markersize": 2})
    a.set(xticks=range(1, len(z.columns)+1), xticklabels=z.columns, ylabel="log2 positive intensity",
          title="Observed intensities")
    a.tick_params(axis="x", rotation=65)
    b.scatter(display.mean_log2_observed, display.missing_fraction, s=12, alpha=.5, color="#097977")
    b.set(xlabel="Mean observed log2 intensity", ylabel="Missing fraction (zero or NA)",
          ylim=(-.05, 1.05), title="Protein detection")
    export(fig, "distributions", "raw_intensities.csv  /  zero_audit.csv")
    fig, (a, b) = pair()
    # Show the full observed range and print the coefficients on small matrices.
    floor = np.floor(corr.min().min() * 10) / 10 if corr.notna().any().any() else -1.
    heat = a.imshow(corr, cmap="viridis", vmin=min(.9, floor), vmax=1)
    if len(meta) <= 10:
        for i, j in np.ndindex(corr.shape):
            r = corr.iat[i, j]
            label = f"{r:.2f}" if np.isfinite(r) else "NA"
            a.text(j, i, label, ha="center", va="center", fontsize=8,
                   color="white" if np.isfinite(r) and heat.norm(r) < .5 else "#142435")
    a.set(xticks=range(len(meta)), yticks=range(len(meta)), xticklabels=meta.index,
          yticklabels=meta.index, title="Pairwise Pearson r")
    a.tick_params(axis="x", rotation=65)
    fig.colorbar(heat, ax=a, fraction=.045)
    labels = []
    distance = np.maximum(np.ptp(scores[["PC1", "PC2"]].to_numpy(), axis=0), 1e-8) * .06
    for name, group in scores.groupby("condition"):
        b.scatter(group.PC1, group.PC2, s=44, label=name)
        if len(meta) <= 16:
            for label, row in group.iterrows():
                xy = np.array([row.PC1, row.PC2])
                near = sum(np.all(np.abs(xy - prev) < distance) for prev in labels)
                labels.append(xy)
                b.annotate(label, xy, xytext=(5, 5 if near == 0 else -11 * near),
                           textcoords="offset points", fontsize=8)
    b.margins(.2)
    b.legend(fontsize=8, frameon=False, loc="best")
    b.set(title="Exploratory PCA", xlabel=f"PC1  {pca.explained_variance_ratio_[0]:.1%}",
          ylabel=f"PC2  {pca.explained_variance_ratio_[1]:.1%}")
    export(fig, "similarity", "sample_pearson.csv  /  pca_scores.csv")
    evidence = {p.relative_to(q).as_posix(): digest(p) for p in sorted(q.rglob("*")) if p.is_file()}
    evidence["../01_download/intake_manifest.json"] = digest(q.parent / "01_download/intake_manifest.json")
    data = {"acquisition_order": order, "source_feature_count": len(raw), "sample_count": len(meta), "biological_units": int(n),
            "identification_filters": filters, "missing_entries": int(z.isna().sum().sum()),
            "zeros": int(raw.eq(0).sum().sum()), "na_entries": int(raw.isna().sum().sum()),
            "missing_fraction": float(z.isna().to_numpy().mean()), "missing_by_sample": stats.missing_fraction.to_dict(),
            "intensity_missingness_spearman": rho, "all_missing_groups": int((~observed.any(axis=1)).sum()),
            "interpretation": "A negative trend is consistent with low-signal dropout. Observed data alone "
                              "cannot distinguish MNAR from MAR. Zero and absent intensities are missing.",
            "correlation": "Pairwise observed log2 values. See sample_overlap.csv for denominators.",
            "pca": "Variable proteins with at least two observations, median fill for display only.",
            "pca_proteins": len(variable), "explained_variance": pca.explained_variance_ratio_.tolist(),
            "evidence_sha256": evidence}
    (q / "qc_empirical.json").write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")


def scope_text(summary):
    if summary["estimand_scope"] == "descriptive_fixed_order":
        return ("Descriptive fixed-order comparison. Estimates describe the observed condition and injection "
                "sequence together. They cannot identify an order-independent treatment effect.")
    return "Associational comparison. The estimated differences do not establish a causal treatment effect."


def order_text(summary):
    intake, retained = summary["intake_order"], summary["acquisition_order"]
    if intake["message"] == retained["message"]:
        return retained["message"]
    return f"Intake / {intake['message']} Retained cohort / {retained['message']}"


def imputation_text(method):
    return "no imputation" if method == "none" else "left-censored imputation"


def attrition_text(audit):
    reasons = audit["reason_counts"]
    return (f"{audit['input_groups']:,} groups entered filtering. {reasons['min_completeness']:,} failed overall "
            f"completeness and another {reasons['min_per_group']:,} failed per-group coverage. "
            f"Of {audit['passed_completeness']:,} passing both, {reasons['rank_deficient']:,} had a rank-deficient "
            f"observed design and {reasons['no_residual_df']:,} had no residual degrees of freedom. "
            f"{audit['modeled']:,} entered the fit.")


def sensitivity_text(method, check):
    label = {"qfeatures_limma": "QFeatures median log2 precursor aggregation",
             "no_imputation": "Observed values only", "left_censored": "Left-censored MNAR sensitivity"}[method]
    return (f"{label}. Of {check['shared']:,} shared groups, {check['same_direction']:,} agreed in direction "
            f"({check['direction_concordance']:.1%}). At BH < 0.05, {check['primary_bh_lt_005']:,} passed in "
            f"the primary fit, {check['alt_bh_lt_005']:,} in this fit and {check['shared_bh_lt_005']:,} in both "
            f"({check['gained']:,} gained, {check['lost']:,} lost).")


def report(output, cfg, gate):
    from reportlab.lib import colors
    from reportlab.lib.styles import getSampleStyleSheet
    from reportlab.platypus import Image, PageBreak, Paragraph, SimpleDocTemplate, Spacer

    q = output / "02_qc_and_prep"
    emp = read(q / "qc_empirical.json")
    dec = read(q / "qc_decision.json")
    summary = read(output / "04_results/analysis_summary.json")
    styles = getSampleStyleSheet()
    styles["Heading1"].textColor = colors.HexColor("#153447")
    styles["Heading2"].textColor = colors.HexColor("#097977")
    styles["BodyText"].leading = 15
    flow = []
    status = "SYNTHETIC FIXTURE   /   TEST_PASS ONLY" if gate["fixture"] else f"GATE A   /   {gate['gate_status']}"

    def line(text, style="BodyText"):
        flow.append(Paragraph(escape(str(text)), styles[style]))

    def picture(name):
        flow.extend([Spacer(1, 12), Image(str(q / "plots" / f"{name}.png"), width=490, height=196),
                     Spacer(1, 10)])

    line(f"{cfg['accession']}  /  Protein abundance", "Heading1")
    line(cfg["question"])
    line("Acquisition order and claim scope", "Heading2")
    line(order_text(summary))
    line(scope_text(summary))
    line("Identification and completeness", "Heading2")
    filt = emp["identification_filters"]
    line(f"{filt['input_rows']:,} source rows. {filt['flagged_or_decoy']:,} flagged rows excluded. "
         f"{filt['retained_rows']:,} rows passed identification filters. Precursor and protein group FDR "
         "cutoffs were at most 1%. See manifest.json for fields or upstream attestations.")
    line(f"{emp['sample_count']} samples across {emp['biological_units']} biological units. "
         f"{emp['source_feature_count']:,} protein groups before completeness filtering. "
         f"{emp['missing_fraction']:.1%} missing ({emp['zeros']} zeros and {emp['na_entries']} absent values).")
    picture("distributions")
    rho = emp["intensity_missingness_spearman"]
    line("Missingness and signal", "Heading2")
    line("Spearman correlation between observed mean log2 intensity and missing fraction was "
         + (f"{rho:.3f}. " if rho is not None else "undefined. ") + emp["interpretation"])
    line(f"{emp['all_missing_groups']} groups with no positive observations are absent from the scatterplot.")
    line("Sample completeness", "Heading2")
    fractions = emp["missing_by_sample"]
    worst = max(fractions, key=fractions.get)
    line(f"Missingness ranged from {min(fractions.values()):.1%} to {max(fractions.values()):.1%} across "
         f"samples. {worst} had the largest missing fraction. See dist_stats.csv for all samples.")
    flow.append(PageBreak())
    line("Sample agreement and model", "Heading1")
    line(emp["correlation"] + " " + emp["pca"] + " These diagnostics precede filtering and normalization.")
    picture("similarity")
    line("QC decision and retained cohort", "Heading2")
    line(dec["reason"])
    line(f"{summary['samples']} retained samples. Excluded {len(summary['excluded_samples'])}. "
         "See qc_decision.json for sample-level reasons.")
    line("Differential protein abundance", "Heading2")
    line(f"{' versus '.join(summary['contrast'])} with design {summary['design']}. "
         f"Minimum observed fraction {dec['filter']['min_completeness']:.0%}, "
         f"minimum per contrast group {dec['filter']['min_per_group']}. "
         f"Log2 intensities with {dec['normalization']} normalization and {imputation_text(dec['imputation'])}.")
    if summary["normalization_warning"]:
        line(summary["normalization_warning"])
    line(f"Robust limma empirical Bayes moderated t-tests (trend={summary['trend']}) with "
         f"{summary['residual_df']} design residual df. "
         f"{summary['features_fdr_lt_0_05']:,} of {summary['features_tested']:,} groups had BH-adjusted "
         "p-values below 0.05. See differential_expression.csv.")
    if summary["caveat"]:
        line(summary["caveat"])
    flow.append(PageBreak())
    line("Protein attrition and sensitivity", "Heading1")
    for label, audit in summary["attrition"].items():
        line("Primary protein model" if label == "primary" else "QFeatures sensitivity", "Heading2")
        line(attrition_text(audit))
    line("See model_attrition.json and filter_audit.csv for counts, reasons and protein identifiers.")
    line("Missing-not-at-random (MNAR) sensitivity", "Heading2")
    line("Left-censored values were drawn below each sample's first percentile. This assumes low-signal "
         "censoring. The fitted standard errors omit imputation uncertainty.")
    for method, check in summary["sensitivity"].items():
        line(sensitivity_text(method, check))
    line("Review scope", "Heading2")
    line("Synthetic data and mock reviewers. No research use." if gate["fixture"] else
         "Gate A covers the frozen analysis. See analyst_vs_critic_log.md for reviewer caveats. "
         "Cross-assay findings require separate integration review.")

    def footer(canvas, doc):
        canvas.setFillColor(colors.HexColor("#375466"))
        canvas.setFont("Helvetica-Bold", 9)
        canvas.drawString(48, 32, status)
        canvas.drawRightString(545, 32, f"BULK PROTEOMICS     /     {doc.page:02d}")

    flow.extend(numeric_report.flowables(output))
    SimpleDocTemplate(str(output / "QC_Report.pdf"), leftMargin=48, rightMargin=48, topMargin=40,
                      bottomMargin=52, title="Bulk proteomics QC").build(flow, onFirstPage=footer, onLaterPages=footer)


def package(run, cfg, gate):
    review = run / "05_review"
    number = gate["round"]
    evidence = read(review / f"evidence_manifest_stage2_r{number}.json")
    with tempfile.TemporaryDirectory(dir=run) as staging:
        out = Path(staging) / "handoff"
        out.mkdir()
        for entry in evidence["files"]:
            if not entry["path"].startswith("run/"):
                continue
            rel = Path(entry["path"][4:])
            if rel.is_absolute() or ".." in rel.parts:
                raise ValueError("Invalid bundle path")
            target = out / rel
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(run / rel, target)
            if digest(target) != entry["sha256"]:
                raise ValueError(f"Evidence changed during handoff: {rel}")
        shutil.copytree(review, out / "05_review", ignore=shutil.ignore_patterns("*.lock"))
        shutil.copyfile(run / "execution_plan.json", out / "execution_plan.json")
        notes = [f"# Gate A / {gate['gate_status']}", ""]
        for name, record in gate["reviewers"].items():
            response = read(out / record["raw_file"])
            if (response["bundle_sha256"] != gate["bundle_sha256"] or response["reviewer"] != name
                    or response["verdict"] != "PASS" or response["blocking_findings"]):
                raise ValueError("Inconsistent review transcript")
            notes.append(f"## {name} via {record['adapter']}")
            notes.extend(f"- {item['caveat']} ({item['file_path']})" for item in response["non_blocking_caveats"])
        (out / "analyst_vs_critic_log.md").write_text("\n".join(notes) + "\n")
        report(out, cfg, gate)
        q = out / "02_qc_and_prep"
        results = out / "04_results"
        shutil.copytree(q / "plots", out / "figures")
        shutil.copytree(results / "scripts", out / "scripts")
        clean = out / "cleaned_tables"
        clean.mkdir()
        for src in (q / "intensities_qced.csv", q / "matrix_registry.json", out / "01_download/samples.csv",
                    results / "differential_expression.csv", results / "claims_table.csv"):
            shutil.copyfile(src, clean / src.name)
        summary = read(results / "analysis_summary.json")
        (out / "trace.md").write_text(
            f"# {cfg['accession']} / {gate['gate_status']}\n\n"
            "## Data handling\nSee 01_download/manifest.json for input hashes and identification filters.\n"
            f"## Method selection\n{summary['design']} on normalized log2 intensities. See qc_decision.json.\n"
            "## Statistical rigor\nModerated t-tests and BH. See runtime.json and sensitivity_summary.json.\n"
            "## Biological interpretation\nNo interpreted claims. Numerical examples only.\n"
            f"## Limitations\n{summary['caveat']} See analyst_vs_critic_log.md. Mock results cannot authorize science.\n")
        primary = "02_qc_and_prep/intensities_qced.csv"
        parent = {"assay_id": cfg["accession"], "modality": "proteomics", "run_dir": str(run),
                  "unit_column": "unit", "primary_table": primary, "primary_table_sha256": digest(out / primary),
                  "stage2_gate_file": f"05_review/critic_gate_stage2_r{number}.json",
                  "stage2_bundle_sha256": gate["bundle_sha256"],
                  "contrast_numerator": summary["contrast"][0], "contrast_denominator": summary["contrast"][1]}
        emp = read(run / "02_qc_and_prep/qc_empirical.json")
        figures = visual_gate.figures_from_specs(
            run, out, FIGURES, n_independent_donors=int(emp["biological_units"]),
            donor_count_source="02_qc_and_prep/qc_empirical.json: biological_units at intake",
            synthetic=gate["fixture"])
        fields = {"schema_version": "1.0", "study_id": cfg["accession"], "run_id": run.name,
                  "gate_a": gate["gate_status"], "gate_b": "NOT_APPLICABLE", "approved_scientific_claims": [],
                  "scientific_question": cfg["question"], "estimand_scope": summary["estimand_scope"],
                  "acquisition_order": summary["acquisition_order"], "qc_report": "QC_Report.pdf",
                  "differential_expression": "04_results/differential_expression.csv", "integration_parent": parent}
        index = visual_gate.seal_handoff(
            run, out, gate=gate, figures=figures, handoff_fields=fields,
            reports=[{"report_id": "qc_report", "file": "QC_Report.pdf", "media_type": "pdf"}],
            required_instructions=("CLAUDE.md", "agents/handoff-compiler.md", "agents/proteomics-analyst.md"))
    print(f"Packaged {gate['gate_status']} handoff at {run / 'final_handoff'}: release {index['release_status']}")
    return index
