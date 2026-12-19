"""Empirical single-cell figures and the verified Gate A handoff.

Packaging goes through scripts/visual_gate.py: the handoff starts visual_inspection PENDING and release_status
BLOCKED_PENDING_VISUAL_REVIEW until a receipt binds a PASS to every rendered page."""
import json
from pathlib import Path
import shutil
import tempfile
from xml.sax.saxutils import escape

import pandas as pd
from validate_design import sha256
import visual_gate
import numeric_report

PLOT_SCRIPT = "04_results/scripts/sc_report.py"
FIGURES = {
    "rna_qc": {"sources": ["02_qc_and_prep/cell_qc.csv"], "plot_script": PLOT_SCRIPT,
               "biological_unit": "cell (RNA counts, genes detected and mitochondrial % per cell at intake)",
               "uncertainty": "None drawn. Per-cell point values; undefined percentages are omitted."},
    "donor_qc": {"sources": ["02_qc_and_prep/cell_qc.csv"], "plot_script": PLOT_SCRIPT,
                 "biological_unit": "Panel A: cell (Scrublet score). Panel B: donor (cells at intake).",
                 "uncertainty": "None drawn. Histogram of scored cells and per-donor counts."},
    "adt_qc": {"sources": ["02_qc_and_prep/cell_qc.csv"], "plot_script": PLOT_SCRIPT,
               "biological_unit": "cell (ADT counts and zero-ADT fraction per cell at intake)",
               "uncertainty": "None drawn. Per-cell point values."},
}


def plots(q, cells):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    def export(fig, name):
        fig.supxlabel(f"cell_qc.csv    /    {cells.donor.nunique()} independent donors",
                      fontsize=8, color="#385262")
        fig.savefig(q / name, dpi=300)
        fig.savefig(q / Path(name).with_suffix(".pdf"), metadata={"CreationDate": None})
        plt.close(fig)

    def scatter(name, x, y, color, labels):
        fig, ax = plt.subplots(figsize=(8, 3.2), layout="constrained")
        marks = ax.scatter(cells[x], cells[y], c=cells[color], s=9, cmap="viridis", alpha=.8)
        ax.set(xlabel=labels[0], ylabel=labels[1])
        ax.spines[["top", "right"]].set_visible(False)
        fig.colorbar(marks, ax=ax, label=labels[2])
        export(fig, name)

    scatter("rna_qc.png", "total_counts", "n_genes_by_counts", "pct_counts_mt",
            ["RNA counts per cell", "Genes detected", "Mitochondrial %"])
    fig, (a, b) = plt.subplots(1, 2, figsize=(8, 3.2), layout="constrained")
    a.hist(cells.doublet_score.dropna(), bins=25, color="#16776f")
    a.set(xlabel="Scrublet score", ylabel="Scored cells")
    n = cells.donor.value_counts().sort_index()
    b.bar(range(len(n)), n, color="#304d69")
    b.set(xlabel="Donor (sorted by ID)", ylabel="Cells at intake")
    if len(n) <= 12 and max(map(len, n.index)) <= 12:
        b.set_xticks(range(len(n)), n.index, rotation=45, ha="right")
    for ax in (a, b):
        ax.spines[["top", "right"]].set_visible(False)
    export(fig, "donor_qc.png")
    if "adt_total_counts" in cells:
        iso = "isotype_counts" in cells
        scatter("adt_qc.png", "adt_total_counts", "adt_zero_fraction", "isotype_counts" if iso else "total_counts",
                ["ADT counts per cell", "Fraction of zero ADTs", "Isotype counts" if iso else "RNA counts"])


def read(path):
    return json.loads(path.read_text())


def report(out, cfg, gate):
    from reportlab.lib import colors
    from reportlab.lib.pagesizes import A4
    from reportlab.lib.styles import ParagraphStyle
    from reportlab.platypus import Image, PageBreak, Paragraph, SimpleDocTemplate, Spacer, Table, TableStyle

    q, results = out / "02_qc_and_prep", out / "04_results"
    summary = read(results / "analysis_summary.json")
    emp = read(q / "qc_empirical.json")
    doc = SimpleDocTemplate(str(out / "QC_Report.pdf"), pagesize=A4, leftMargin=42, rightMargin=42,
                            topMargin=55, bottomMargin=50, title="Single-cell analysis | " + cfg["accession"])
    ink, sea = "#15334A", "#076E69"
    story = []

    def text(s, size=11, bold=False, color=ink):
        style = ParagraphStyle("body", fontName="Helvetica-Bold" if bold else "Helvetica", fontSize=size,
                               leading=size * 1.32, textColor=colors.HexColor(color), spaceAfter=9)
        story.append(Paragraph(escape(str(s)), style))

    def page(canvas, doc):
        canvas.setFillColor(colors.HexColor(sea))
        canvas.setFont("Helvetica-Bold", 9)
        canvas.drawString(48, 804, "SINGLE-CELL ANALYSIS   /   " + cfg["modality"].upper())
        canvas.drawRightString(547, 804, "SYNTHETIC   /   TEST_PASS" if gate["fixture"]
                               else f"GATE A   /   {gate['gate_status']}")
        canvas.setFont("Helvetica", 9)
        canvas.drawString(48, 29, "Evidence SHA-256   /   " + gate["bundle_sha256"][:24])
        canvas.drawRightString(547, 29, str(doc.page))

    text(cfg["accession"], 22, True)
    text(cfg["question"], 13, True, sea)
    units = summary["biological_units_per_condition"]
    text(f"{summary['cells']:,} of {sum(emp['cells_per_donor'].values()):,} cells retained   /   "
         f"{sum(units.values())} donors   /   {summary['residual_df']} residual degrees of freedom", 12, True)
    text("Intake quality", 15, True, sea)
    doublets = emp["doublets"]
    text(f"Scrublet flagged {doublets['flagged']} profiles above {doublets['diagnostic_cutoff']}. "
         f"QC excluded {doublets['unscored']} without a score. The RNA scatter omits undefined percentages.")
    for name in ("rna_qc.png", "donor_qc.png"):
        story.extend([Image(str(q / name), 468, 187.2), Spacer(1, 10)])
    text("QC decision", 13, True, sea)
    text(read(q / "qc_decision.json")["reason"], 10)
    story.append(PageBreak())
    text("Donor-level RNA estimates", 20, True)
    text(" versus ".join(summary["contrast"]), 13, True, sea)
    text("PyDESeq2 Wald tests and edgeR quasi-likelihood sensitivity checks use raw counts summed per donor "
         "within each cell type. Each method adjusts p-values within type using Benjamini-Hochberg (BH).")
    if summary["caveat"]:
        text(summary["caveat"], 11, True, "#9A4427")
    rows = [["Cell type", "Feature", "Log2 FC", "BH", "edgeR FC", "edgeR BH"]]
    estimates = pd.read_csv(results / "claims_table.csv", dtype=str, keep_default_na=False)
    for row in estimates.itertuples(index=False):
        rows.append([Paragraph(escape(s), ParagraphStyle("id", fontSize=9, leading=11))
                     for s in (row.cell_type, row.feature_id)] +
                    [f"{float(x):.3g}" for x in (row.log2FoldChange, row.padj, row.edgeR_log2FoldChange, row.edgeR_padj)])
    table = Table(rows, colWidths=[90, 106, 63, 69, 76, 80], repeatRows=1)
    table.setStyle(TableStyle([("BACKGROUND", (0, 0), (-1, 0), colors.HexColor(ink)),
                               ("TEXTCOLOR", (0, 0), (-1, 0), colors.white),
                               ("FONTNAME", (0, 0), (-1, 0), "Helvetica-Bold"),
                               ("FONTSIZE", (0, 0), (-1, -1), 9),
                               ("ALIGN", (2, 0), (-1, -1), "RIGHT"),
                               ("ROWBACKGROUNDS", (0, 1), (-1, -1), [colors.HexColor("#EAF3F2"), colors.white])]))
    story.extend([table, Spacer(1, 10)])
    text("Up to six examples ranked by primary BH, then absolute effect. Both effects use log2 units. "
         "See differential_expression.csv for all tests and runtime.json for model warnings.", 10)
    for kind, fit in summary["fits"].items():
        text(f"Cell type {kind}   /   {fit['donors']} donors, {fit['residual_df']} residual df. "
             f"The two methods agree on direction for {fit['same_direction']} of {fit['features']} features.", 10)
    if summary["skipped"]:
        text("Insufficient donor replication or rank excluded " + ", ".join(summary["skipped"]))
    if summary["adt"]:
        text("Antibody measurements", 13, True, sea)
        text(f"{emp['empty_droplets']} empty droplets and {len(emp['isotypes'])} isotype controls. "
             + summary["adt"], 10)
        story.append(Image(str(q / "adt_qc.png"), 450, 180))
    story.extend(numeric_report.flowables(out))
    doc.build(story, onFirstPage=page, onLaterPages=page)


def supporting_files(out, gate):
    results, q = out / "04_results", out / "02_qc_and_prep"
    summary = read(results / "analysis_summary.json")
    figures, tables = out / "figures", out / "cleaned_tables"
    figures.mkdir()
    tables.mkdir()
    for path in q.glob("*_qc.*"):
        if path.suffix in (".pdf", ".png"):
            shutil.copyfile(path, figures / path.name)
    shutil.copytree(results / "scripts", out / "scripts")
    for path in (results / "differential_expression.csv", results / "claims_table.csv",
                 q / "matrix_registry.json", q / "filter_audit.csv", q / "obs.csv"):
        shutil.copyfile(path, tables / path.name)
    audit = pd.read_csv(results / "claims_table.csv", dtype=str, keep_default_na=False)
    audit.assign(source_table="04_results/differential_expression.csv", verified=True).to_csv(
        out / "claim_audit.csv", index=False)
    notes = ["# Gate A review", ""]
    for number in range(1, gate["round"] + 1):
        review = read(out / "05_review" / f"critic_gate_stage2_r{number}.json")
        notes.append(f"## Round {number} / {review['gate_status']}")
        for name, record in review["reviewers"].items():
            response = read(out / record["raw_file"])
            if number == gate["round"] and (response["bundle_sha256"] != gate["bundle_sha256"]
                    or response["reviewer"] != name or response["verdict"] != "PASS" or response["blocking_findings"]):
                raise ValueError("Inconsistent approval transcript")
            notes.append(f"### {name} via {record['adapter']}")
            notes.extend(f"- {item}" for item in response["blocking_findings"])
            notes.extend(f"- {item['caveat']} ({item['file_path']})" for item in response["non_blocking_caveats"])
        if number < gate["round"]:
            notes.append((out / "05_review" / f"stage2_rebuttal_r{number}.md").read_text())
    (out / "analyst_vs_critic_log.md").write_text("\n".join(notes) + "\n")
    (out / "trace.md").write_text(
        f"# {gate['gate_status']} / {summary['modality']}\n\n"
        "## Intake\nSource hashes and donor IDs are in 01_download/manifest.json. See 02_qc_and_prep/filter_audit.csv for exclusions.\n"
        f"## Methods\nDonor pseudobulk RNA by cell type. {summary['adt']}\n"
        "## Statistical checks\nPyDESeq2 Wald and edgeR quasi-likelihood fits use donor designs. "
        "BH correction is separate for each method and type. See 04_results/analysis_summary.json.\n"
        "## Interpretation\nOnly numerical estimates were checked. No biological claims are approved.\n"
        f"## Limitations\n{summary['caveat']} See analyst_vs_critic_log.md and 04_results/runtime.json.\n")


def integration_parents(run, out, cfg, gate, approved):
    """One harmonization-manifest entry per reviewed assay and cell type, read from the copied descriptors.
    Nothing is rebuilt here: every descriptor must be the file approved at Gate A."""
    parents = []
    for path in sorted((out / "04_results/integration_views").glob("pb_*/*.view.json")):
        rel = path.relative_to(out).as_posix()
        if approved.get(f"run/{rel}") != sha256(path):
            raise ValueError(f"Unreviewed integration view {rel}")
        view = read(path)
        for item in (view["matrix"], view["metadata"]):
            if approved.get(f"run/{item['path']}") != item["sha256"] or sha256(out / item["path"]) != item["sha256"]:
                raise ValueError(f"Integration view {rel} names an unreviewed file {item['path']}")
        parents.append({
            "assay_id": f"{cfg['accession']}.{view['group_id']}.{view['assay']}", "modality": cfg["modality"],
            "run_dir": str(run), "unit_column": "donor", "primary_table": view["matrix"]["path"],
            "primary_table_sha256": view["matrix"]["sha256"], "primary_table_format": "csv",
            "donor_view": {"path": rel, "sha256": sha256(path), "assay": view["assay"]},
            "stage2_gate_file": f"05_review/critic_gate_stage2_r{gate['round']}.json",
            "stage2_bundle_sha256": gate["bundle_sha256"], "contrast_numerator": cfg["contrast"]["numerator"],
            "contrast_denominator": cfg["contrast"]["denominator"]})
    if not parents:
        raise ValueError("No reviewed donor-level integration view. Rerun the model step in a fresh run")
    return parents


def package(run, cfg, gate):
    rev = run / "05_review"
    manifest = read(rev / f"evidence_manifest_stage2_r{gate['round']}.json")
    with tempfile.TemporaryDirectory(dir=run) as tmp:
        out = Path(tmp) / "handoff"
        out.mkdir()
        for item in manifest["files"]:
            if not item["path"].startswith("run/"):
                continue
            rel = Path(item["path"][4:])
            if rel.is_absolute() or ".." in rel.parts:
                raise ValueError("Invalid reviewed path")
            target = out / rel
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(run / rel, target)
            if sha256(target) != item["sha256"]:
                raise ValueError(f"Evidence changed during handoff {rel}")
        shutil.copytree(rev, out / "05_review", ignore=shutil.ignore_patterns("*.lock"))
        shutil.copyfile(run / "execution_plan.json", out / "execution_plan.json")
        supporting_files(out, gate)
        report(out, cfg, gate)
        registry = read(out / "02_qc_and_prep/matrix_registry.json")
        canonical = {**next(m for m in registry["matrices"] if m.get("canonical")), "unit_level": registry["unit_level"]}
        parents = integration_parents(run, out, cfg, gate, {i["path"]: i["sha256"] for i in manifest["files"]})
        cells = pd.read_csv(run / "02_qc_and_prep/cell_qc.csv", dtype={"donor": str}, usecols=["donor"])
        figures = visual_gate.figures_from_specs(
            run, out, FIGURES, n_independent_donors=int(cells.donor.nunique()),
            donor_count_source="02_qc_and_prep/cell_qc.csv: distinct donor IDs at intake",
            synthetic=gate["fixture"])
        fields = {"schema_version": "1.1", "study_id": cfg["accession"], "run_id": run.name,
                  "gate_a": gate["gate_status"], "gate_b": "NOT_APPLICABLE",
                  "canonical_matrix": canonical, "integration_parents": parents,
                  "approved_scientific_claims": [], "scientific_question": cfg["question"],
                  "qc_report": "QC_Report.pdf", "differential_expression": "04_results/differential_expression.csv"}
        return visual_gate.seal_handoff(
            run, out, gate=gate, figures=figures, handoff_fields=fields,
            reports=[{"report_id": "qc_report", "file": "QC_Report.pdf", "media_type": "pdf"}],
            required_instructions=("CLAUDE.md", "agents/handoff-compiler.md", "agents/sc-analyst.md"))
