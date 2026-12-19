"""Verify the Airway result rows and assemble the PDF and machine handoff.

Packaging goes through scripts/visual_gate.py: the handoff starts visual_inspection PENDING and release_status
BLOCKED_PENDING_VISUAL_REVIEW (FIXTURE_ONLY for the packaged fixture) until a receipt binds a PASS to every
rendered page. reportlab is imported only when the PDF is drawn."""
import argparse
import hashlib
import json
from pathlib import Path
import shutil
import tempfile

import pandas as pd

import visual_gate
import numeric_report

PALETTE = {"INK": "#15343d", "TEAL": "#156375", "MUTED": "#4a6369", "LIGHT": "#e5f0f0"}
PLOT_SCRIPT = "04_results/scripts/run_airway.py"
FIGURES = {
    "qc_overview": {"sources": ["02_qc_and_prep/dist_stats.csv", "02_qc_and_prep/zero_audit.csv"],
                    "plot_script": PLOT_SCRIPT,
                    "biological_unit": "Panel A: sample (library totals, 2 per donor). Panel B: gene (mean against "
                                       "zero fraction).",
                    "uncertainty": "None drawn. Point totals and a hexbin density of genes."},
    "donor_pca": {"sources": ["02_qc_and_prep/exploratory_vst.csv", "03_confounders/pca_scores.csv"],
                  "plot_script": PLOT_SCRIPT,
                  "biological_unit": "sample, exploratory VST PCA before and after donor adjustment; lines join "
                                     "the two samples of each donor",
                  "uncertainty": "None drawn. Exploratory embeddings, not tests."},
    "differential_expression": {"sources": ["04_results/differential_expression.csv"], "plot_script": PLOT_SCRIPT,
                                "biological_unit": "gene, paired donor fold change from PyDESeq2",
                                "uncertainty": "None drawn. Point log2 fold changes; lfcSE and BH adjusted P values "
                                               "are in differential_expression.csv."},
}


def load(path):
    return json.loads(path.read_text())


def sha256(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def make_pdf(destination, figures, summary, claims, gate, geo_preflight):
    from reportlab.lib import colors
    from reportlab.lib.utils import ImageReader
    from reportlab.pdfgen.canvas import Canvas
    INK, TEAL, MUTED, LIGHT = (colors.HexColor(PALETTE[k]) for k in ("INK", "TEAL", "MUTED", "LIGHT"))
    doc = Canvas(str(destination), pagesize=(612, 792), invariant=1)
    doc.setTitle("Airway RNA-seq fixture | Quality control report")
    live = not gate["fixture"]

    def page(number, label, title):
        doc.setFillColor(TEAL)
        doc.rect(0, 778, 612, 14, fill=1, stroke=0)
        doc.setFont("Helvetica-Bold", 9)
        doc.drawString(43, 744, label)
        doc.setFillColor(INK)
        doc.setFont("Helvetica-Bold", 26)
        doc.drawString(43, 707, title)
        doc.setStrokeColor(LIGHT)
        doc.line(43, 58, 569, 58)
        doc.setFont("Helvetica", 9)
        doc.setFillColor(MUTED)
        doc.drawString(43, 40, "GSE52778 / airway 1.22.0 / fixture run")
        doc.drawRightString(569, 40, f"{number} / 3")

    def paragraph(y, lines):
        line_object = doc.beginText(43, y)
        line_object.setFont("Helvetica", 10.5)
        line_object.setLeading(16)
        line_object.setFillColor(INK)
        for line in lines:
            line_object.textLine(line)
        doc.drawText(line_object)

    def label(y, value):
        doc.setFont("Helvetica-Bold", 12)
        doc.setFillColor(TEAL)
        doc.drawString(43, y, value)

    def picture(name, top, max_height):
        graphic = ImageReader(str(figures / f"{name}.png"))
        width, height = graphic.getSize()
        scale = min(526 / width, max_height / height)
        doc.drawImage(graphic, 43 + (526 - width * scale) / 2, top - height * scale,
                      width * scale, height * scale, mask="auto")

    page(1, "INPUTS AND RAW-ESTIMATE QC", "Airway RNA-seq pilot")
    paragraph(675, [
        "Within-donor comparison of dexamethasone-treated and untreated human",
        "airway smooth muscle cell lines. Four donors contributed one sample each",
        "per condition. Source is the Bioconductor airway 1.22.0 packaged fixture.",
    ])
    doc.setFillColor(LIGHT)
    doc.rect(43, 524, 526, 71, stroke=0, fill=1)
    for x, value, caption in ((60, "4", "Independent donors"), (228, "8", "Sequencing runs"),
                              (391, f"{summary['features_source']:,}", "Source genes")):
        doc.setFillColor(INK)
        doc.setFont("Helvetica-Bold", 22)
        doc.drawString(x, 555, value)
        doc.setFont("Helvetica", 10)
        doc.drawString(x, 537, caption)
    picture("qc_overview", 499, 230)
    label(252, "Source diagnostics")
    paragraph(232, [
        f"Library totals span {summary['library_min_millions']:.2f} to {summary['library_max_millions']:.2f} million "
        "estimated counts.",
        f"{summary['all_zero_source']:,} genes are zero in all eight samples. The source matrix has no missing values.",
        "The zero plot describes observed sparsity. Missingness mechanisms were not inferred.",
        "All eight samples were retained. No FASTQ-level measurements were examined.",
        "Live GEO file inventory captured." if geo_preflight else "Input archive verified against the pinned SHA-256.",
    ])
    doc.showPage()

    page(2, "DESIGN AND NORMALIZATION", "Model donor pairing explicitly")
    paragraph(674, [
        "Full-rank model ~ donor + condition. The fitted condition effect compares",
        "dexamethasone with untreated samples within donor. The study fixture",
        "does not provide a technical batch variable, so no batch correction was applied.",
    ])
    picture("donor_pca", 603, 230)
    label(355, "Exploratory PCA")
    paragraph(335, [
        "Lines connect samples from the same donor. Both views use the same 500",
        "high-variance genes from the variance-stabilized matrix. The second view",
        "subtracts fitted donor effects while retaining the condition term.",
        "The adjusted matrix is used for this display only.",
    ])
    label(243, "Count model inputs")
    paragraph(223, [
        "The source contains fractional Salmon estimates. Length-scaled count inputs",
        "were derived using abundance and effective lengths, then rounded for PyDESeq2.",
        "The feature filter retained genes with at least 10 counts in at least two samples.",
        f"Median unique variance fractions in the exploratory matrix were "
        f"{summary['median_donor_unique_fraction']:.1%} for donor",
        f"and {summary['median_condition_unique_fraction']:.1%} for condition across genes with nonzero variance.",
    ])
    doc.showPage()

    page(3, "RESULTS AND RELEASE STATUS", "Paired differential expression")
    paragraph(675, [
        f"{summary['features_tested']:,} genes entered the PyDESeq2 model. "
        f"{summary['features_fdr_available']:,} received an adjusted p-value.",
        f"{summary['features_fdr_lt_0_05']:,} met BH FDR < 0.05 in this fixture. Effect sizes are unshrunken.",
    ])
    picture("differential_expression", 627, 211)
    label(400, "Selected rows from the verified results table")
    doc.setFillColor(LIGHT)
    doc.rect(43, 363, 526, 20, stroke=0, fill=1)
    doc.setFillColor(INK)
    doc.setFont("Helvetica-Bold", 9)
    for x, value in ((48, "Ensembl feature ID"), (279, "log2 fold change"), (392, "SE"), (462, "BH FDR")):
        doc.drawString(x, 370, value)
    doc.setFont("Helvetica", 9)
    for row_i, (feature, row) in enumerate(claims.iterrows()):
        row_y = 347 - 16 * row_i
        doc.setFillColor(INK)
        doc.drawString(48, row_y, feature)
        doc.drawString(279, row_y, f"{row['log2FoldChange']:.3f}")
        doc.drawString(392, row_y, f"{row['lfcSE']:.3f}")
        doc.drawString(462, row_y, f"{row['padj']:.2e}")
    label(223, "Benchmark handoff")
    status_text = (
        ["Gate A passed with independent live Antigravity and Codex reviews.",
         "The scope is the public benchmark and its four donor cell lines."]
        if live else
        ["Gate A returned TEST_PASS with two mock reviewers.",
         "Results are for pipeline validation."]
    )
    paragraph(203, [
        *status_text,
        "The model warned that the small residual degrees of freedom limit dispersion estimation.",
        "The project used one study, so multi-study integration did not apply.",
        "Sources: Bioconductor airway (Himes et al., 2014, PMID 24926665);",
        "tximport lengthScaledTPM documentation; PyDESeq2 0.5.2.",
    ])
    doc.showPage()
    numeric_report.canvas_pages(doc, summary.get("disclosure"))
    doc.save()


def package(run, project, *, fixture=True):
    from run_critic import verify_gate

    gate = verify_gate(run, "stage2", fixture=fixture, project_root=project)
    results = run / "04_results"
    analysis = load(results / "analysis_summary.json")
    intake = load(run / "01_download/manifest.json")
    claims = pd.read_csv(results / "claims_table.csv", index_col="feature_id")
    de = pd.read_csv(results / "differential_expression.csv", index_col="feature_id")
    if not claims.index.is_unique or len(claims) != 6 or not claims.equals(de.loc[claims.index, claims.columns]):
        raise ValueError("Selected result rows do not match the reviewed result table.")

    with tempfile.TemporaryDirectory(prefix="airway_handoff_", dir=run) as staging:
        output = Path(staging) / "handoff"
        tables, figures, scripts, evidence = (output / name for name in
                                             ("cleaned_tables", "figures", "scripts", "review_evidence"))
        for path in (tables, figures, scripts, evidence, output / "schemas"):
            path.mkdir(parents=True)
        for path in (
            "01_download/samples.csv", "01_download/manifest.json", "01_download/R_session.txt",
            "01_download/source_gse.rda", "01_download/salmon_gene_estimates.csv",
            "01_download/length_scaled_counts.csv", "01_download/salmon_gene_tpm.csv",
            "01_download/mean_effective_length.csv",
            "02_qc_and_prep/counts_qced.csv", "02_qc_and_prep/dist_stats.csv", "02_qc_and_prep/zero_audit.csv",
            "03_confounders/variance_partition.csv", "03_confounders/pca_scores.csv",
            "04_results/claims_table.csv", "04_results/differential_expression.csv", "04_results/analysis_summary.json",
            "04_results/runtime.json", "04_results/airway_audit.json", "04_results/fdr_audit.csv",
        ):
            if not fixture or (run / path).is_file():
                shutil.copy2(run / path, tables)
        shutil.copy2(run / "02_qc_and_prep/exploratory_vst.csv", tables)
        registry = load(run / "02_qc_and_prep/matrix_registry.json")
        for matrix in registry["matrices"]:
            filename = Path(matrix["path"]).name
            matrix["sha256"] = sha256(run / matrix["path"])
            matrix["path"] = filename
        (tables / "matrix_registry.json").write_text(json.dumps(registry, indent=2) + "\n")
        for path in (run / "02_qc_and_prep/plots").iterdir():
            shutil.copy2(path, figures)
        for path in (results / "scripts").iterdir():
            key = f"run/04_results/scripts/{path.name}"
            if sha256(path) != gate["script_hashes"].get(key):
                raise ValueError(f"Unapproved replay script: {path.name}")
            shutil.copy2(path, scripts)
        download = run / "01_download/download_subset.sh"
        if sha256(download) != gate["script_hashes"].get("run/01_download/download_subset.sh"):
            raise ValueError("Unapproved intake script.")
        shutil.copy2(download, scripts)
        shutil.copy2(project / "requirements-airway.txt", output)
        policy = run / "05_review" / "policy_snapshot" / f"stage2_r{gate['round']}" / "CLAUDE.md"
        shutil.copy2(policy if policy.is_file() else project / "CLAUDE.md", output / "CLAUDE.md")
        shutil.copy2(project / "schemas/critic_review.schema.json", output / "schemas")
        for path in (run / "05_review").glob("*"):
            if path.is_file() and path.suffix in {".json", ".md"}:
                shutil.copy2(path, evidence)
        for path in ("01_download/design_gate.json", "02_qc_and_prep/threshold_gate.json"):
            shutil.copy2(run / path, evidence)
        if gate.get("numeric_integrity"):
            analysis = dict(analysis, disclosure=numeric_report.report(run))
        make_pdf(output / "QC_Report.pdf", figures, analysis, claims, gate, bool(intake["geo_preflight"]))
        notes = [
            "# Airway review record", "",
            f"The required deterministic checks passed. Gate A returned {gate['gate_status']}.",
        ]
        for name, reviewer in gate["reviewers"].items():
            raw = load(run / reviewer["raw_file"])
            notes.extend(["", f"## {name} via {reviewer['adapter']}", "",
                          f"Verdict {reviewer['effective_status']}."])
            notes.extend(f"- {item['caveat']} Evidence: `{item['file_path']}`."
                         for item in raw["non_blocking_caveats"])
        (output / "analyst_vs_critic_log.md").write_text("\n".join(notes) + "\n")
        (output / "trace.md").write_text(
            "# Airway fixture trace\n\n"
            "1. Intake used the pinned Bioconductor airway 1.22.0 archive and four complete donor pairs.\n"
            "2. Empirical QC preceded a predeclared filter of 10 counts in at least two samples.\n"
            "3. PyDESeq2 fitted the paired donor and condition design to rounded length-scaled inputs.\n"
            "4. Each reported result row was checked against the saved analysis table.\n"
            "5. Batch metadata is absent. Results are for validation of the pipeline.\n")
        design = load(run / "01_download/design_gate.json")
        donors = design.get("biological_n_donors")
        figures_manifest = visual_gate.figures_from_specs(
            run, output, FIGURES, n_independent_donors=donors,
            donor_count_source="01_download/design_gate.json: biological_n_donors",
            synthetic=False)  # deposited airway counts are real data, even when the reviewers are mocks
        fields = {
            "schema_version": "1.0", "run_id": run.name, "study_id": "GSE52778",
            "gate_a": gate["gate_status"], "gate_b": "NOT_APPLICABLE", "approved_scientific_claims": [],
            "condition_contrast": "Dexamethasone vs Untreated", "biological_n_donors": donors,
            "samples": analysis["samples"], "findings": "cleaned_tables/claims_table.csv",
            "evidence": "cleaned_tables/differential_expression.csv", "qc_report": "QC_Report.pdf",
            "review_bundle_sha256": gate["bundle_sha256"],
            "usage": "Pipeline validation and exploratory review only.",
        }
        return visual_gate.seal_handoff(
            run, output, gate=gate, figures=figures_manifest, handoff_fields=fields,
            reports=[{"report_id": "qc_report", "file": "QC_Report.pdf", "media_type": "pdf"}])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-dir", type=Path, required=True)
    args = parser.parse_args()
    run_dir = args.run_dir.resolve()
    # The run's own execution plan decides fixture versus live; visual_gate.py enforces it again centrally.
    plan = load(run_dir / "execution_plan.json")
    if not isinstance(plan.get("fixture"), bool):
        parser.error("execution_plan.json must set fixture to true or false")
    package(run_dir, Path(__file__).resolve().parents[1], fixture=plan["fixture"])
