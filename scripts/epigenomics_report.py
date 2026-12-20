"""Empirical peak QC panels and the reviewed handoff. No model fitting.

Packaging writes final_handoff/ with HANDOFF.json through scripts/visual_gate.py (no standalone review.json): the
handoff starts visual_inspection PENDING and release_status BLOCKED_PENDING_VISUAL_REVIEW until a receipt binds a
PASS to every rendered page. Report wording states the Gate A result only, so sign-off never rewrites it."""
import json
from pathlib import Path
import shutil
from xml.sax.saxutils import escape

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

import visual_gate
import numeric_report

INK, TEAL, ALERT, BLUE = "#132E46", "#007D79", "#B74429", "#406AB3"
Q, OUT = "02_qc_and_prep", "04_results"
PLOT_SCRIPT = "04_results/scripts/epigenomics_report.py"
LIBRARY = "library (one sequenced sample per biological unit) before exclusions"


def donor_counts(run):
    """(intake donors, modeled donors). Intake QC figures show every library before exclusions, so they count the
    distinct donors in 01_download/intake_samples.csv. Modeled figures count the filtered design gate's
    biological_units. Paired donors are counted once in both (never summed per condition)."""
    import csv
    with open(run / "01_download/intake_samples.csv", newline="", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    if not rows or "donor" not in rows[0] or any(not r["donor"].strip() for r in rows):
        raise ValueError("01_download/intake_samples.csv needs a non-empty donor column")
    intake = len({r["donor"] for r in rows})
    modeled = json.loads((run / "01_download/design_gate.json").read_text()).get("biological_units")
    if type(modeled) is not int or not 1 <= modeled <= intake:
        raise ValueError(f"design_gate.json biological_units {modeled!r} must be between 1 and the {intake} intake donors")
    return intake, modeled


def figure_specs(run, intake, modeled):
    fragments = sorted(p.relative_to(run).as_posix() for p in (run / "01_download").glob("original_fragments*"))
    intake_source = "01_download/intake_samples.csv: distinct donors before exclusions"
    specs = {
        "tss_enrichment": {"sources": [f"{Q}/qc_empirical.json"], "plot_script": PLOT_SCRIPT,
                           "biological_unit": f"{LIBRARY}, TSS enrichment",
                           "uncertainty": "None drawn. Point values; dashed lines mark review guides."},
        "frip": {"sources": [f"{Q}/qc_empirical.json"], "plot_script": PLOT_SCRIPT,
                 "biological_unit": f"{LIBRARY}, fraction of reads in peaks",
                 "uncertainty": "None drawn. Point values; dashed lines mark FRiP 0.15 and 0.30."},
        "fragments": {"sources": [f"{Q}/qc_empirical.json", *fragments], "plot_script": PLOT_SCRIPT,
                      "biological_unit": f"{LIBRARY}, fragment length distribution",
                      "uncertainty": "None drawn. Per-library fractions."},
        "pca": {"sources": ["01_download/counts.csv", f"{Q}/pca_scores.csv"], "plot_script": PLOT_SCRIPT,
                "biological_unit": f"{LIBRARY}, exploratory PCA of log2(CPM + 1)",
                "uncertainty": "None drawn. Exploratory embedding, not a test."},
        "effect_sizes": {"sources": [f"{OUT}/differential_expression.csv"], "plot_script": PLOT_SCRIPT,
                         "biological_unit": "consensus region, edgeR fold change across retained biological units",
                         "uncertainty": "None drawn. Point log2 fold changes; standard errors and BH adjusted P values "
                                        "are in differential_expression.csv.",
                         "n_independent_donors": modeled,
                         "donor_count_source": "01_download/design_gate.json: biological_units after exclusions"},
    }
    for name in ("tss_enrichment", "frip", "fragments", "pca"):
        specs[name].update(n_independent_donors=intake, donor_count_source=intake_source)
    return specs


def plots(q, x, meta, records, hist):
    ids = list(x.columns)
    qc = pd.DataFrame(records).set_index("sample_id")
    labels = len(ids) <= 24
    colors = [ALERT if flags else TEAL for flags in qc["flags"]]

    def panel():
        fig, ax = plt.subplots(figsize=(6, 3.65), layout="constrained")
        ax.spines[["right", "top"]].set_visible(False)
        ax.spines[["left", "bottom"]].set_color("#BCD0D9")
        ax.tick_params(colors=INK, labelsize=10)
        ax.set_axisbelow(True)
        ax.grid(axis="y", alpha=.18)
        return fig, ax

    def finish(fig, name):
        fig.savefig(q / (name + ".png"), dpi=300)
        plt.close(fig)

    pos = np.arange(len(ids))
    for key, threshold, good, label in (("tss_enrichment", 6, 10, "TSS enrichment"),
                                         ("frip", .15, .30, "Fraction of reads in peaks")):
        fig, ax = panel()
        ax.bar(pos, qc[key], color=colors)
        if key == "frip" or any(v["strong_TSS"] is not None for v in records):
            for value, color in [(threshold, ALERT), (good, TEAL)]:
                ax.axhline(value, linestyle="--", color=color, linewidth=1)
        if labels:
            ax.set_xticks(pos, ids, rotation=45, ha="right")
        else:
            ax.set_xlabel("Sample index")
        ax.set_ylabel(label)
        finish(fig, key)
    fig, ax = panel()
    if hist is not None:
        for sid, color in zip(ids, colors):
            y = hist.loc[hist.sample_id == sid].groupby("length_bp").fraction.sum()
            ax.plot(y.index, 100*y.to_numpy(), color=color, alpha=.65)
        ax.set(xlabel="Fragment length (bp)", ylabel="Fragments per bin (%)")
    else:
        ax.bar(pos-.19, qc.nfr_fraction, width=.38, color=TEAL, label="Nucleosome-free")
        ax.bar(pos+.19, qc.mono_fraction, width=.38, color=BLUE, label="Mononucleosome")
        if labels:
            ax.set_xticks(pos, ids, rotation=45, ha="right")
        ax.set_ylabel("Fraction of fragments")
        ax.legend(frameon=False, loc="upper right")
        ax.set_ylim(top=ax.get_ylim()[1]*1.4)
    finish(fig, "fragments")
    z = np.log2(1 + x.to_numpy(dtype=float).T * (1e6/x.sum().to_numpy())[:, None])
    u, s, _ = np.linalg.svd(z-z.mean(axis=0), full_matrices=False)
    score = u[:, :2]*s[:2]
    pd.DataFrame(score, columns=["PC1", "PC2"], index=x.columns).rename_axis("sample_id").to_csv(q / "pca_scores.csv")
    pct = s**2 / max(float(s @ s), 1e-20)*100
    fig, ax = panel()
    for color, (condition, group) in zip((TEAL, BLUE), meta.groupby("condition")):
        ii = group.index
        ax.scatter(*score[ii].T, color=color, label=condition, s=42)
    if labels:
        for sid, point in zip(ids, score):
            ax.annotate(sid, point, xytext=(4, 4), textcoords="offset points", fontsize=9)
    ax.margins(.18)
    ax.set(xlabel=f"PC1 ({pct[0]:.1f}%)", ylabel=f"PC2 ({pct[1]:.1f}%)")
    ax.legend(loc="upper center", bbox_to_anchor=(.5, 1.18), ncol=2, frameon=False)
    finish(fig, "pca")


def scope(cfg):
    if cfg["estimand_scope"] == "descriptive_fixed_order":
        return "Descriptive fixed-order comparison. Condition and acquisition sequence are interpreted jointly."
    if cfg["estimand_scope"] == "descriptive":
        return "Descriptive comparison limited to the observed samples."
    return "Associational comparison. These estimates do not establish causal effects."


def normalization(cfg):
    method = cfg["normalization"]
    if method.startswith("background_"):
        name = "Cyclic loess" if method == "background_loess" else "TMM"
        return f"{name} uses independent background bins. Check that the bins are stable across groups."
    name = "Cyclic loess" if method == "cyclic_loess" else "TMM"
    return (f"{name} estimates relative changes from peaks. Widespread one-way opening can make unchanged peaks "
            "appear lower. Use independent stable background bins to assess global shifts.")


def intake_text(assay, emp):
    """Intake QC sentences. The numeric audit grounds the same text in the hashed empirical record."""
    rows = emp["samples"]
    flags = [f"{r['sample_id']} ({', '.join(f.replace('_',' ') for f in r['flags'])})" for r in rows if r["flags"]]
    return {"counts": f"{len(rows)} libraries   /   {len(flags)} flagged   /   {emp['source_feature_count']:,} consensus regions",
            "guides": "Rust bars mark any QC flag. Dashed lines mark FRiP 0.15 and 0.30." +
                      (" ATAC TSS guides are 6 and 10." if assay == "bulk_atac" else " TSS is descriptive for binding assays."),
            "flagged": "Flagged at intake. " + ", ".join(flags) if flags else "No libraries crossed the review thresholds.",
            "medians": f"Median mitochondrial fraction {np.median([r['mt_fraction'] for r in rows]):.1%}. "
                       f"Median blacklist read fraction {np.median([r['blacklist_fraction'] for r in rows]):.1%}. "
                       "NSC below 1.05 or RSC below 0.80 triggers review."}


def attrition(a):
    return (f"{a['input']} input regions. Removed {a['blacklist']} blacklist overlaps first, then {a['low_count']} "
            f"low-count regions. Both fits tested {a['modeled']} regions.")


def sensitivity(s):
    return (f"At BH < 0.05, edgeR identified {s['primary_hits']} regions and voom identified {s['voom_hits']}. "
            f"They shared {s['shared_hits']} hits and agreed on direction for {s['direction_concordance']:.1%} of all regions.")


def proposal(cfg, summary, emp):
    c = cfg["contrast"]
    blacklist = "" if summary["blacklist_audited"] else " Blacklist overlap could not be assessed."
    donors = ", ".join(f"{k} ({v})" for k, v in summary["biological_units_per_condition"].items())
    excluded = "\n".join(f"- Excluded sample {sid} ({reason})" for sid, reason in summary["excluded"].items())
    flagged = sum(bool(r["flags"]) for r in emp["samples"])
    order = summary["acquisition_order"]["message"]
    if emp["acquisition_order"]["message"] != order:
        order = f"Intake. {emp['acquisition_order']['message']}\n\nRetained cohort. {order}"
    return f"""# {cfg['accession']} / {cfg['assay']} / Gate A

{cfg['study_question']}

## Contrast and scope

{c['numerator']} versus {c['denominator']}. {cfg['estimand_scope']}. {scope(cfg)}

{order}

## Cohort and QC

Design `{cfg['design']}`, {summary['residual_df']} residual degrees of freedom.
Donors by condition. {donors}. Intake flagged {flagged} of {len(emp['samples'])} libraries.
See run/02_qc_and_prep/qc_empirical.json.

{excluded or "All libraries retained."}

{attrition(summary['attrition'])}{blacklist}

{summary['caveat']}

## Differential accessibility or binding

{normalization(cfg)} Primary robust edgeR quasi-likelihood F-test on raw counts.
lfcSE is an approximate log2 Wald standard error from the moderated negative-binomial information,
with fitted means floored at 0.125. The QL test supplies p-values. baseMean uses the geometric
mean effective library scale. Sensitivity uses limma-voom with robust empirical Bayes.
BH is applied separately across each complete tested family. {sensitivity(summary['sensitivity'])}

See run/04_results/differential_expression.csv and run/04_results/limma_voom.csv.
The first six ordered by adjusted p-value, absolute effect descending and ID are numerical examples.
Peak coordinates alone do not assign target genes.
"""


def report(run, folder, cfg, record):
    """Draw QC_Report.pdf and figures/effect_sizes.png into folder (reportlab is imported here only)."""
    from reportlab.lib.colors import HexColor
    from reportlab.lib.pagesizes import A4
    from reportlab.lib.styles import ParagraphStyle
    from reportlab.platypus import Image, PageBreak, Paragraph, SimpleDocTemplate, Table

    q, out = run / Q, run / OUT
    emp = json.loads((q / "qc_empirical.json").read_text())
    summary = json.loads((out / "analysis_summary.json").read_text())
    de = pd.read_csv(out / "differential_expression.csv")
    fixture = record["gate_status"] == "TEST_PASS"
    status = "SYNTHETIC   /   TEST_PASS ONLY" if fixture else f"GATE A   /   {record['gate_status']}"
    story = []

    def line(text, size=10, color=INK, bold=False, before=0):
        style = ParagraphStyle("body", fontName="Helvetica-Bold" if bold else "Helvetica", fontSize=size,
                               textColor=HexColor(color), leading=size*1.35, spaceBefore=before, spaceAfter=5)
        story.append(Paragraph(escape(text), style))

    def footer(canvas, doc):
        canvas.setTitle("Consensus peak QC")
        canvas.setFillColor(HexColor(TEAL))
        canvas.rect(40, 795, 512, 3, fill=1, stroke=0)
        canvas.setFont("Helvetica-Bold", 9)
        canvas.drawString(40, 807, "EPIGENOMICS     /     " + cfg["assay"].upper())
        canvas.drawRightString(552, 807, status)
        canvas.setFillColor(HexColor(INK))
        canvas.setFont("Helvetica", 9)
        canvas.drawString(40, 29, cfg["accession"][:52])
        canvas.drawRightString(552, 29, f"CONSENSUS REGIONS     /     {doc.page:02d}")

    def pair(a, b):
        panels = [[Image(str(q / (key+".png")), 250, 152) for key in (a, b)]]
        story.append(Table(panels, colWidths=[255, 255], style=[("LEFTPADDING", (0, 0), (-1, -1), 0)]))

    line("Library quality before filtering", 22, bold=True)
    line(cfg["study_question"], 11)
    review = intake_text(cfg["assay"], emp)
    line(review["counts"], 12, TEAL, True, 6)
    line("Enrichment and reads in peaks", 13, bold=True, before=8)
    pair("tss_enrichment", "frip")
    line(review["guides"], 9)
    line("Fragment lengths and sample variation", 13, bold=True, before=8)
    pair("fragments", "pca")
    line("Fragment data from " + emp["fragment_source"] + ". PCA uses centered log2(CPM + 1) before exclusions.", 9)
    line("QC review", 13, TEAL, True, 9)
    line(review["flagged"])
    line(review["medians"])
    line(emp["acquisition_order"]["message"], color=ALERT if emp["acquisition_order"]["aliased"] else INK)
    story.append(PageBreak())
    line("Differential " + ("accessibility" if cfg["assay"] == "bulk_atac" else "binding"), 22, bold=True)
    c = cfg["contrast"]
    line(f"{c['numerator']} versus {c['denominator']}   /   {cfg['design']}   /   {cfg['residual_df']} residual df", 11, TEAL, True)
    line(scope(cfg))
    line("Retained cohort", 13, TEAL, True, 7)
    line("Donors by condition. " + ", ".join(f"{k} ({v})" for k,v in summary["biological_units_per_condition"].items()))
    for sid, reason in summary["excluded"].items():
        line(f"Excluded sample {sid} ({reason})")
    line(attrition(summary["attrition"]))
    if not summary["blacklist_audited"]:
        line("No blacklist supplied. Overlap could not be assessed.", color=ALERT)
    if summary["acquisition_order"]["message"] != emp["acquisition_order"]["message"]:
        line("After exclusions. " + summary["acquisition_order"]["message"])
    line("Effect size by abundance", 13, TEAL, True, 6)
    fig, ax = plt.subplots(figsize=(8, 3.2), layout="constrained")
    ax.axhline(0, color="#B4C4CF", linewidth=.8)
    ax.spines[["top", "right"]].set_visible(False)
    for selected, label, color in [(False, "BH >= 0.05", "#97ABBC"), (True, "BH < 0.05", TEAL)]:
        points = de[(de.padj < .05) == selected]
        ax.scatter(np.log2(points.baseMean+1), points.log2FoldChange, s=12, color=color, alpha=.8, label=label)
    ax.set(xlabel="log2(mean normalized count + 1)", ylabel="edgeR log2 fold change")
    ax.legend(frameon=False, loc="upper left", bbox_to_anchor=(1, 1))
    (folder / "figures").mkdir(exist_ok=True)
    fig.savefig(folder / "figures/effect_sizes.png", dpi=300)
    plt.close(fig)
    story.append(Image(str(folder / "figures/effect_sizes.png"), 490, 196))
    line("Sensitivity and interpretation", 13, TEAL, True, 7)
    line("Robust edgeR quasi-likelihood F-test and limma-voom with robust empirical Bayes. " +
         sensitivity(summary["sensitivity"]))
    line(normalization(cfg))
    line("The log2 standard errors approximate uncertainty using moderated negative-binomial information. "
         "The quasi-likelihood F-test supplies the primary p-values.")
    if summary["caveat"]:
        line(summary["caveat"], color=ALERT, bold=True)
    line("Numerical results only. Region coordinates alone do not assign target genes.", 9)
    doc = SimpleDocTemplate(str(folder / "QC_Report.pdf"), pagesize=A4, topMargin=60, bottomMargin=45,
                            leftMargin=35, rightMargin=35)
    story.extend(numeric_report.flowables(run))
    doc.build(story, onFirstPage=footer, onLaterPages=footer)


def package(run, folder, cfg, record):
    """Draw the report, copy the reviewed tables and seal final_handoff/ through scripts/visual_gate.py."""
    q, out = run / Q, run / OUT
    report(run, folder, cfg, record)
    for file in ("differential_expression.csv", "limma_voom.csv", "claims_table.csv", "runtime.json",
                 "sensitivity_summary.json", "model_attrition.json", "analysis_summary.json", "normalization.csv"):
        shutil.copyfile(out / file, folder / file)
    for file in ("qc_decision.json", "qc_empirical.json", "filter_audit.csv", "matrix_registry.json"):
        shutil.copyfile(q / file, folder / file)
    shutil.copyfile(run / "05_review/stage2_proposal.md", folder / "stage2_proposal.md")
    for name in ("tss_enrichment", "frip", "fragments", "pca"):
        shutil.copyfile(q / f"{name}.png", folder / f"figures/{name}.png")
    intake, modeled = donor_counts(run)
    fixture = record["gate_status"] == "TEST_PASS"
    figures = visual_gate.figures_from_specs(
        run, folder, figure_specs(run, intake, modeled), n_independent_donors=modeled,
        donor_count_source="01_download/design_gate.json: biological_units after exclusions", synthetic=fixture)
    fields = {"schema_version": "1.0", "study_id": cfg["accession"], "run_id": Path(run).name,
              "assay": cfg["assay"], "gate_a": record["gate_status"], "gate_b": "NOT_APPLICABLE",
              "approved_scientific_claims": [], "scientific_question": cfg["study_question"],
              "qc_report": "QC_Report.pdf", "differential_expression": "differential_expression.csv"}
    return visual_gate.seal_handoff(
        run, folder, gate=record, figures=figures, handoff_fields=fields,
        reports=[{"report_id": "qc_report", "file": "QC_Report.pdf", "media_type": "pdf"}],
        required_instructions=("CLAUDE.md", "agents/handoff-compiler.md", "agents/epigenomics-analyst.md"))
