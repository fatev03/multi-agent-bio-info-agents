"""Plot GEO count QC and package the hash-verified benchmark handoff."""

import json
from pathlib import Path
import shutil
import tempfile
from xml.sax.saxutils import escape

from airway_audit import digest

import visual_gate
import numeric_report

REPORT_SCRIPT, DEEP_SCRIPT = "04_results/scripts/geo_report.py", "04_results/scripts/geo_deep_qc.py"
QC = "02_qc_and_prep/"
SAMPLE_UNIT = "deposited sample (biological unit per analysis_summary.json)"
FIGURES = {
    "count_qc": {"sources": [QC + "dist_stats.csv", QC + "zero_audit.csv"], "plot_script": REPORT_SCRIPT,
                 "biological_unit": f"Panel A: {SAMPLE_UNIT}, library totals. Panel B: gene, mean against zeros.",
                 "uncertainty": "None drawn. Point totals and a hexbin density of genes."},
    "model_qc": {"sources": [QC + "pca_scores.csv", "04_results/differential_expression.csv"],
                 "plot_script": REPORT_SCRIPT,
                 "biological_unit": f"Panel A: {SAMPLE_UNIT}, exploratory PCA. Panel B: gene, fold change "
                                    "estimated across samples.",
                 "uncertainty": "None drawn. Point log2 fold changes; BH adjusted P values and lfcSE are in "
                                "differential_expression.csv."},
    "raw_distributions": {"sources": [QC + "sample_qc_scorecard.csv", QC + "raw_count_histogram.csv"],
                          "plot_script": DEEP_SCRIPT, "biological_unit": f"{SAMPLE_UNIT}, deposited counts",
                          "uncertainty": "None drawn. Histograms and per-sample summaries before filtering."},
    "sample_similarity": {"sources": [QC + "sample_distance.csv", QC + "sample_pearson.csv",
                                      QC + "sample_spearman.csv"], "plot_script": DEEP_SCRIPT,
                          "biological_unit": f"{SAMPLE_UNIT}, pairwise distances and correlations",
                          "uncertainty": "None drawn. Point correlations and distances."},
    "ordination": {"sources": [QC + "pca_scores.csv", QC + "umap_scores.csv"], "plot_script": DEEP_SCRIPT,
                   "biological_unit": f"{SAMPLE_UNIT}, exploratory PCA and UMAP coordinates",
                   "uncertainty": "None drawn. Exploratory embeddings, not tests."},
    "ordination_report": {"sources": [QC + "pca_scores.csv", QC + "umap_scores.csv", QC + "deep_qc_summary.json"],
                          "plot_script": DEEP_SCRIPT,
                          "biological_unit": f"{SAMPLE_UNIT}, exploratory PCA and UMAP coordinates",
                          "uncertainty": "None drawn. Exploratory embeddings, not tests."},
    "zero_vs_abundance": {"sources": [QC + "zero_audit.csv"], "plot_script": DEEP_SCRIPT,
                          "biological_unit": "gene (mean deposited count against zero fraction)",
                          "uncertainty": "None drawn. Hexbin density of genes."},
    "sensitivity": {"sources": ["04_results/method_comparison.csv", "04_results/normalization_factors.csv",
                                "04_results/dispersion_diagnostics.csv", "04_results/sample_influence.csv"],
                    "plot_script": DEEP_SCRIPT,
                    "biological_unit": "Panels A-C: gene (method comparison and dispersion). Panel D: deposited "
                                       "sample (normalization factors).",
                    "uncertainty": "None drawn. Point estimates from PyDESeq2 and edgeR; tables hold the tests."},
}


def make_plots(qc, selected, fitted, metadata, de):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np
    import pandas as pd
    from sklearn.decomposition import PCA

    plots = qc / "plots"
    plots.mkdir(exist_ok=True)  # safe for a Round 2 rerun in the same run directory
    totals = selected.sum()
    log_cpm = np.log2(1 + fitted.div(totals, axis=1).mul(1e6))
    high_variance = log_cpm.var(axis=1).sort_values(kind="stable").tail(500).index
    pca = PCA(n_components=2, svd_solver="full")
    scores = pd.DataFrame(pca.fit_transform(log_cpm.loc[high_variance].T), index=metadata.index,
                          columns=["PC1", "PC2"]).join(metadata)
    scores.to_csv(qc / "pca_scores.csv")

    def export(figure, name):
        for extension in ("pdf", "png"):
            figure.savefig(plots / f"{name}.{extension}", dpi=300, bbox_inches="tight")
        plt.close(figure)

    fig, axes = plt.subplots(1, 2, figsize=(9, 3.5), layout="constrained")
    positions = np.arange(len(totals))
    axes[0].bar(positions, totals / 1e6, color="#177386")
    axes[0].set(xticks=positions, xticklabels=totals.index, ylabel="Reads (millions)", title="Library totals")
    axes[0].tick_params(axis="x", labelrotation=60, labelsize=7)
    axes[1].hexbin(np.log10(1 + selected.mean(axis=1)), selected.eq(0).mean(axis=1),
                   gridsize=40, bins="log", cmap="Blues", mincnt=1)
    axes[1].set(xlabel="log10(1 + mean count)", ylabel="Zero fraction", title="Abundance and zeros")
    export(fig, "count_qc")
    fig, axes = plt.subplots(1, 2, figsize=(9, 3.5), layout="constrained")
    for level, group in scores.groupby("condition", observed=True):
        axes[0].scatter(group["PC1"], group["PC2"], label=level)
    axes[0].legend(frameon=False, loc="best", fontsize=8)
    axes[0].set(xlabel=f"PC1 ({pca.explained_variance_ratio_[0]:.1%})",
                ylabel=f"PC2 ({pca.explained_variance_ratio_[1]:.1%})", title="Exploratory log-CPM PCA")
    hits = de["padj"].lt(.05)
    for mask, color in ((~hits, "#90a3a5"), (hits, "#177386")):
        axes[1].scatter(de.loc[mask, "baseMean"], de.loc[mask, "log2FoldChange"], s=4, alpha=.3, color=color)
    axes[1].axhline(0, linewidth=.7, color="#526f78")
    axes[1].set(xscale="log", xlabel="Normalized mean count", ylabel="log2 fold change", title="Differential expression")
    export(fig, "model_qc")


def report(path, run, cfg, summary, review_notes):
    if "edgeR_sensitivity" in summary:
        return deep_report(path, run, cfg, summary, review_notes)
    from reportlab.lib import colors
    from reportlab.lib.styles import getSampleStyleSheet
    from reportlab.platypus import Image, PageBreak, Paragraph, SimpleDocTemplate, Spacer

    styles = getSampleStyleSheet()
    styles["Title"].textColor = colors.HexColor("#143740")
    styles["Heading2"].textColor = colors.HexColor("#177386")
    flow = []

    def paragraph(text, style="BodyText"):
        flow.append(Paragraph(escape(text), styles[style]))

    def picture(name):
        img = Image(str(run / "02_qc_and_prep/plots" / f"{name}.png"))
        img._restrictSize(500, 220)
        flow.extend((Spacer(1, 12), img, Spacer(1, 12)))

    paragraph(f'{cfg["accession"]} | Gene-count QC', "Title")
    paragraph(cfg["question"])
    paragraph("Cohort and input", "Heading2")
    paragraph(f'{summary["samples"]} of {summary["source_samples"]} archive samples were analyzed. '
              f'The source covers {summary["features_source"]:,} genes.')
    paragraph("Independent biological units by condition " +
              ", ".join(f"{key} {value}" for key, value in summary["biological_units_per_condition"].items()) + ".")
    for note in cfg.get("notes", []):
        paragraph(note)
    picture("count_qc")
    empirical = json.loads((run / "02_qc_and_prep/qc_empirical.json").read_text())
    alerts = ", ".join(empirical["low_depth_flagged"]) or "none"
    paragraph(f"Samples below 25% of the median library depth: {alerts}. The alert does not remove libraries.")
    flow.append(PageBreak())
    paragraph("Model and live review", "Title")
    con = cfg["contrast"]
    paragraph(f'{con["numerator"]} versus {con["denominator"]} using model {summary["design"]}.')
    paragraph(f'{summary["features_modeled"]:,} genes entered the model, '
              f'{summary["features_fdr_available"]:,} received an adjusted p-value, and '
              f'{summary["features_fdr_lt_0_05"]:,} were below BH FDR 0.05.')
    picture("model_qc")
    paragraph("Review scope", "Heading2")
    paragraph("The deterministic audit verified the count subset and recalculated the adjusted p-values. "
              "Antigravity and Codex both passed the frozen evidence.")
    paragraph("The reported counts describe this analysis. The review record retains the limitations and does not approve broader scientific claims.")
    for name, count in review_notes.items():
        paragraph(f"{name} recorded {count} non-blocking caveats. See analyst_vs_critic_log.md for details.")

    def footer(canvas, doc):
        canvas.setFont("Helvetica", 9)
        canvas.setFillColor(colors.HexColor("#49626b"))
        canvas.drawString(48, 34, f'{cfg["accession"]} / observed data and model results')
        canvas.drawRightString(564, 34, str(doc.page))

    flow.extend(numeric_report.flowables(run))
    SimpleDocTemplate(str(path), leftMargin=48, rightMargin=48, topMargin=44, bottomMargin=52,
                      title=f'{cfg["accession"]} quality control report').build(flow, onFirstPage=footer, onLaterPages=footer)


def deep_report(path, run, cfg, summary, review_notes):
    import csv

    from reportlab.lib import colors
    from reportlab.lib.styles import getSampleStyleSheet
    from reportlab.platypus import Image, PageBreak, Paragraph, SimpleDocTemplate, Spacer, Table, TableStyle

    qc = run / "02_qc_and_prep"
    deep = json.loads((qc / "deep_qc_summary.json").read_text())
    empirical = json.loads((qc / "qc_empirical.json").read_text())
    compare = summary["edgeR_sensitivity"]
    styles = getSampleStyleSheet()
    teal = colors.HexColor("#007d83")
    ink = colors.HexColor("#163842")
    styles["Heading1"].textColor = ink
    styles["Heading2"].textColor = teal
    styles["BodyText"].leading = 14
    flow = []

    def line(value, style="BodyText"):
        flow.append(Paragraph(escape(value), styles[style]))

    def figure(name, source, height=324):
        image = Image(str(qc / "plots" / f"{name}.png"))
        image._restrictSize(496, height)
        flow.extend((Spacer(1, 10), image))
        line(source, "Italic")

    line(f'{cfg["accession"]} | RNA-seq quality control', "Heading1")
    line(cfg["question"])
    line("QC decision and method sensitivity", "Heading2")
    line(f'{summary["samples"]} of {summary["source_samples"]} libraries retained. '
         f'{summary["features_source"]:,} deposited gene rows and {compare["modeled_features"]:,} modeled genes.')
    alerts = ", ".join(empirical["low_depth_flagged"]) or "none"
    line(f"Low-depth alerts at 25% of median library depth were {alerts}.")
    line("No sample exclusions were made based on the QC visualizations.")
    line(f'At BH FDR < 0.05, PyDESeq2 reported {compare["pydeseq2_fdr_lt_0_05"]:,} genes and '
         f'edgeR reported {compare["edger_fdr_lt_0_05"]:,}. Both reported {compare["both_fdr_lt_0_05"]:,}, '
         f'with {compare["shared_same_direction"]:,} in the same direction.')
    for note in cfg.get("notes", []):
        line(note)
    if compare.get("baseline", {}).get("primary_table_value_identical"):
        line("Every primary PyDESeq2 result matched the previous run after alignment by feature ID.")
    line("Sample scorecard", "Heading2")
    with (qc / "sample_qc_scorecard.csv").open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    data = [["Sample", "Condition", "Reads (M)", "Detected genes", "Zero genes", "Top 10 reads"]]
    data.extend([row["sample_id"], row["condition"], f'{int(row["reads"])/1e6:.2f}',
                 f'{int(row["detected_genes"]):,}', f'{float(row["zero_fraction"]):.1%}',
                 f'{float(row["top10_fraction"]):.1%}'] for row in rows)
    scorecard = Table(data, repeatRows=1, colWidths=[72, 90, 68, 87, 72, 78])
    scorecard.setStyle(TableStyle([
        ("BACKGROUND", (0, 0), (-1, 0), ink), ("TEXTCOLOR", (0, 0), (-1, 0), colors.white),
        ("FONTNAME", (0, 0), (-1, 0), "Helvetica-Bold"), ("FONTSIZE", (0, 0), (-1, -1), 9),
        ("ALIGN", (2, 0), (-1, -1), "RIGHT"), ("BOTTOMPADDING", (0, 0), (-1, -1), 6),
        ("ROWBACKGROUNDS", (0, 1), (-1, -1), [colors.HexColor("#eaf5f5"), colors.white]),
    ]))
    flow += [Spacer(1, 6), scorecard]
    line("Source tables are sample_qc_scorecard.csv and sensitivity_summary.json.", "Italic")

    flow.append(PageBreak())
    line("Deposited count distributions", "Heading1")
    line("Depth, zero frequency, and read concentration use the selected, unfiltered raw integer count table. "
         "The positive-count distribution uses a log10 display axis and common bins across libraries. "
         "Zeros appear in their own panel.")
    figure("raw_distributions", "Source tables are sample_qc_scorecard.csv and raw_count_histogram.csv.", 315)
    if (qc / "plots/zero_vs_abundance.png").is_file():
        figure("zero_vs_abundance", "Source table is zero_audit.csv.", 153)

    flow.append(PageBreak())
    line("Sample similarity and ordination", "Heading1")
    line(f'Pearson and Spearman sample correlations and Euclidean distances use {deep["similarity_features"]:,} '
         f'variable genes on the log2(1 + CPM) scale. PCA and UMAP use the {deep["ordination_features"]:,} most variable.')
    figure("sample_similarity", "Source tables are sample_pearson.csv, sample_spearman.csv, and sample_distance.csv.", 209)
    export_name = "ordination_report" if (qc / "plots/ordination_report.png").is_file() else "ordination"
    figure(export_name, "Source tables are pca_scores.csv and umap_scores.csv.", 203)
    line(f'UMAP uses {deep["umap"]["neighbors"]} neighbors and seed {deep["umap"]["seed"]}. '
         "With this sample size, the embedding is exploratory. Cluster sizes and spacing are not inferential statistics.")

    flow.append(PageBreak())
    line("Model diagnostics and sensitivity", "Heading1")
    con = cfg["contrast"]
    line(f'{con["numerator"]} versus {con["denominator"]} using {summary["design"]}. '
         "Both methods use the same filtered integer counts. edgeR uses TMM and a robust quasi-likelihood fit.")
    figure("sensitivity", "Sources are dispersion_diagnostics.csv, normalization_factors.csv, differential_expression.csv, and method_comparison.csv.", 307)
    unit_count = min(summary["biological_units_per_condition"].values())
    line(f'The smallest group has {unit_count} independent biological units. Agreement is within-study sensitivity evidence. '
         "Stored zero p-values reflect floating-point underflow and are below numerical reporting precision.")
    if review_notes:
        line("Live review passed", "Heading2")
        for name, count in review_notes.items():
            label = "Antigravity" if name == "gemini" else "Codex" if name == "codex" else name
            line(f"{label} recorded {count} caveats. See analyst_vs_critic_log.md.")
    else:
        line("Analysis report awaiting live review", "Heading2")

    def footer(canvas, doc):
        canvas.setStrokeColor(colors.HexColor("#d4e4e6"))
        canvas.line(48, 47, 547, 47)
        canvas.setFillColor(ink)
        canvas.setFont("Helvetica", 8)
        canvas.drawString(48, 31, f'{cfg["accession"]}  /  evidence and diagnostics')
        canvas.drawRightString(547, 31, str(doc.page))

    flow.extend(numeric_report.flowables(run))
    SimpleDocTemplate(str(path), leftMargin=48, rightMargin=48, topMargin=42, bottomMargin=57,
                      title=f'{cfg["accession"]} deeper RNA-seq QC').build(flow, onFirstPage=footer, onLaterPages=footer)


def independent_units(run):
    """Distinct biological units in 01_download/samples.csv (paired donors are counted once, never per condition),
    cross-checked against feasibility_report.json biological_units and design_gate.json biological_n_donors when
    those are recorded. Any disagreement blocks packaging."""
    import csv
    with open(run / "01_download/samples.csv", newline="", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    if not rows or "unit" not in rows[0] or any(not r["unit"].strip() for r in rows):
        raise ValueError("01_download/samples.csv needs a non-empty unit column")
    n = len({r["unit"] for r in rows})
    checks = {"01_download/feasibility_report.json": "biological_units", "01_download/design_gate.json":
              "biological_n_donors"}
    for rel, key in checks.items():
        path = run / rel
        recorded = json.loads(path.read_text()).get(key) if path.is_file() else None
        if recorded is not None and recorded != n:
            raise ValueError(f"{rel} {key}={recorded} disagrees with {n} distinct units in samples.csv")
    return n, "01_download/samples.csv: distinct unit (cross-checked with feasibility and design gates)"


def package(run, project, gate):
    review = run / "05_review"
    number = gate["round"]
    evidence = json.loads((review / f"evidence_manifest_stage2_r{number}.json").read_text())
    cfg = json.loads((run / "01_download/study_config.json").read_text())
    summary = json.loads((run / "04_results/analysis_summary.json").read_text())
    with tempfile.TemporaryDirectory(prefix="geo_handoff_", dir=run) as staging:
        output = Path(staging) / "handoff"
        output.mkdir()
        for item in evidence["files"]:
            path = item["path"]
            if not path.startswith("run/"):
                continue
            relative = path.removeprefix("run/")
            destination = output / relative
            destination.parent.mkdir(exist_ok=True, parents=True)
            shutil.copy2(run / relative, destination)
            if digest(destination) != item["sha256"]:
                raise ValueError(f"Evidence changed during packaging: {relative}")
        shutil.copytree(review, output / "05_review", ignore=shutil.ignore_patterns("*.lock"))
        policy = review / "policy_snapshot" / f"stage2_r{number}" / "CLAUDE.md"
        for path in ("requirements-airway.txt", "CLAUDE.md", "schemas/critic_review.schema.json"):
            destination = output / path
            destination.parent.mkdir(parents=True, exist_ok=True)
            # Ship the policy the reviewers actually judged against, not today's repository copy.
            shutil.copy2(policy if path == "CLAUDE.md" and policy.is_file() else project / path, destination)
        notes = ["# Independent review and remaining caveats", ""]
        review_notes = {}
        for name, info in gate["reviewers"].items():
            response = json.loads((run / info["raw_file"]).read_text())
            caveats = response["non_blocking_caveats"]
            notes.extend((f"## {name} via {info['adapter']}", "", f"{info['effective_status']}", ""))
            notes.extend(f'- {item["caveat"]} Evidence `{item["file_path"]}`.' for item in caveats)
            notes.append("")
            review_notes[name] = len(caveats)
        (output / "analyst_vs_critic_log.md").write_text("\n".join(notes))
        report(output / "QC_Report.pdf", run, cfg, summary, review_notes)
        shutil.copytree(run / "02_qc_and_prep/plots", output / "figures")
        donors, donor_source = independent_units(run)
        figures = visual_gate.figures_from_specs(
            run, output, FIGURES, n_independent_donors=donors, donor_count_source=donor_source, synthetic=False)
        fields = {
            "schema_version": "1.0", "study_id": cfg["accession"], "run_id": run.name,
            "scientific_question": cfg["question"], "gate_a": gate["gate_status"],
            "gate_b": "NOT_APPLICABLE", "approved_scientific_claims": [],
            "samples": summary["samples"], "review_bundle_sha256": gate["bundle_sha256"],
            "qc_report": "QC_Report.pdf", "audit": "04_results/geo_audit.json",
            "differential_expression": "04_results/differential_expression.csv",
        }
        index = visual_gate.seal_handoff(
            run, output, gate=gate, figures=figures, handoff_fields=fields,
            reports=[{"report_id": "qc_report", "file": "QC_Report.pdf", "media_type": "pdf"}],
            required_instructions=("CLAUDE.md", "agents/handoff-compiler.md", "agents/stat-modeler.md"))
    print(f"Packaged GEO handoff at {run / 'final_handoff'}: release {index['release_status']}")
    return index
