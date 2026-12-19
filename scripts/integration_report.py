"""Static Stage 3 plots and the reviewed integration handoff.

Packaging writes final_handoff/ with HANDOFF.json through scripts/visual_gate.py (no standalone review.json).
Integration_Report.pdf and integration_schematic.html are both inspected reports: each is rendered to pages and
bound into HANDOFF.json["package"]["reports"]. Release starts BLOCKED_PENDING_VISUAL_REVIEW. Report wording
states the Gate B result only, so sign-off never rewrites it."""
from html import escape
import json
from pathlib import Path
import shutil

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

import visual_gate
import numeric_report

INK, TEAL, ACCENT, SKY = "#122F46", "#006E67", "#A63D25", "#E6F3F4"
PLOT_SCRIPT = "04_results/scripts/integration_report.py"
MODEL_SOURCES = {"A": ["04_results/meta_results.csv", "02_harmonization/model_inputs/effects.csv"],
                 "C": ["04_results/shared_effects.csv"]}


MATCHED_DONORS = ("B1", "B2")


def parent_unit_sets(upstream_runs, resolve):
    """{assay_id: (distinct biological unit ids, source)} for each parent, through validate_integration.unit_ids
    (the same verified mechanism the integration gate uses). Works for unpaired bulk GEO parents, whose design gate
    has biological_n_donors null and no biological_units field."""
    import validate_integration as vi
    out = {}
    for entry in upstream_runs:
        ids, column = vi.unit_ids(resolve(entry), entry)
        if not ids or not column:
            raise ValueError(f"{entry.get('assay_id')}: parent has no verifiable unit column")
        view = entry.get("donor_view")
        ledger = f"{Path(view['path']).parent.as_posix()}/donors.csv" if view else "01_download/samples.csv"
        out[entry["assay_id"]] = (set(ids), f"{entry['run_dir']}/{ledger}: distinct {column}")
    return out


def parent_label(upstream_runs):
    """Count studies by resolved run directory: the RNA and ADT views of one CITE-seq run are one study, however
    each entry spells the path."""
    from validate_integration import ROOT, resolve_run
    runs, views = len({resolve_run(e, ROOT) for e in upstream_runs}), len(upstream_runs)
    return f"{views} parent studies" if runs == views else f"{views} views from {runs} parent studies"


def donor_count(regime, attrition, parent_units):
    """Independent donors behind the Stage 3 figures, never assuming parents are disjoint without checking.
    B1/B2 (matched donors): the common donors in model_attrition.json. A (independent studies): the sum of each
    parent's distinct units. B3, B3_unpaired and C: the size of the union of the parents' unit sets, with the
    overlap recorded, so shared donors are counted once."""
    if regime in MATCHED_DONORS:
        if attrition.get("common_unit") != "donors":
            raise ValueError(f"Regime {regime} needs common donors in model_attrition.json")
        return int(attrition["common"]), "04_results/model_attrition.json: common donors across parents"
    if not parent_units or set(parent_units) != set(attrition["views"]):
        raise ValueError("Distinct unit sets are required for every parent view")
    sizes = ", ".join(f"{k}={len(ids)} ({src})" for k, (ids, src) in sorted(parent_units.items()))
    if regime == "A":
        return sum(len(ids) for ids, _ in parent_units.values()), f"independent studies, summed: {sizes}"
    seen, shared = set(), set()
    for ids, _ in parent_units.values():
        shared |= seen & ids
        seen |= ids
    return len(seen), f"union of parent unit sets ({len(shared)} shared across parents, counted once): {sizes}"


def figure_specs(regime):
    model = {"A": ("feature, per-study log2 fold change with 95% intervals and the random-effects pooled estimate",
                   "95% confidence intervals (1.96 x SE per study; pooled interval from metafor)."),
             "C": ("feature, side-by-side per-study effects (no pooling, no cross-layer donor correlation)",
                   "None drawn. Point effects from each parent's verified table.")}.get(
        regime, ("view, fraction of variance explained per latent factor across matched donors",
                 "None drawn. Point R2 values from the fitted model."))
    return {
        "variance": {"sources": ["04_results/integration_audit.json"], "plot_script": PLOT_SCRIPT,
                     "biological_unit": "view (total variance on its input scale)",
                     "uncertainty": "None drawn. Point totals."},
        "leverage": {"sources": ["04_results/integration_audit.json"], "plot_script": PLOT_SCRIPT,
                     "biological_unit": "donor (RMS distance of median-centered profiles within each view)",
                     "uncertainty": "None drawn. Point distances; the vertical tick marks the review cutoff."},
        "model": {"sources": MODEL_SOURCES.get(regime, ["04_results/variance_explained.csv"]),
                  "plot_script": PLOT_SCRIPT, "biological_unit": model[0], "uncertainty": model[1]},
    }


def finish(fig, path):
    for ax in fig.axes:
        ax.spines[["right","top"]].set_visible(False)
        ax.spines[["left","bottom"]].set_color("#AFC2CA")
        ax.tick_params(colors=INK, labelsize=10)
        ax.set_axisbelow(True)
        ax.grid(axis="x", alpha=.16)
    fig.savefig(path, dpi=300)
    plt.close(fig)


def plot_audit(report, folder):
    names = list(report["views"])
    views = list(report["views"].values())
    height = max(3.35, .39*len(names))
    for label in ("variance","leverage"):
        fig, ax = plt.subplots(figsize=(5.4,height), layout="constrained")
        if label == "variance":
            totals = [v["total_variance"] for v in views]
            if report["total_variance_ratio"] >= 10:
                ax.set_xscale("log")
                ax.scatter(totals, names, s=60, color=TEAL)
                ax.set_xlabel("Total variance on input scale (log axis)")
            else:
                ax.barh(names,totals,color=TEAL)
                ax.set_xlabel("Total variance on input scale")
        else:
            for i,v in enumerate(views):
                lev = v["leverage"]
                x = np.array(list(lev["rms"].values()))
                ax.scatter(x, np.full(len(x),i), s=25, color=np.where(x>lev["cutoff"],ACCENT,TEAL),alpha=.8)
                ax.scatter(lev["cutoff"], i, marker="|", s=180, color=INK)
            ax.set_yticks(range(len(names)), names)
            ax.set_ylim(-.6,len(names)-.4)
            ax.set_xlabel("Donor RMS distance and cutoff (vertical tick)")
        ax.invert_yaxis()
        finish(fig,folder/(label+".png"))


def model_plot(out, folder, regime):
    fig,ax = plt.subplots(figsize=(8,4),layout="constrained")
    if regime=="A":
        data = pd.read_csv(out/"meta_results.csv",dtype={"feature_id":str},keep_default_na=False)
        row = data.sort_values(["padj","feature_id"]).iloc[0]
        effects = pd.read_csv(folder/"effects.csv",dtype={"feature_id":str,"study":str},keep_default_na=False)
        g = effects[effects.feature_id == row.feature_id]
        ax.axvline(0,color="#95ABB8",lw=1)
        ax.errorbar(g.effect,np.arange(len(g)),xerr=1.96*g.se,fmt="o",capsize=4,color=TEAL)
        ax.errorbar(row.log2FoldChange,len(g),xerr=[[row.log2FoldChange-row.ci_lower],
                    [row.ci_upper-row.log2FoldChange]],fmt="D",capsize=4,color=ACCENT)
        ax.set_yticks(range(len(g)+1), [*g.study,"Pooled"])
        ax.invert_yaxis()
        ax.set_xlabel(f"{row.feature_id}    /    log2 fold change and 95% interval")
        ax.margins(y=.25)
    elif regime=="C":
        data = pd.read_csv(out/"shared_effects.csv",index_col=0)
        ax.scatter(data.iloc[:,0],data.iloc[:,1],color=TEAL,s=24,alpha=.82)
        ax.axhline(0,color="#95ABB8",lw=1)
        ax.axvline(0,color="#95ABB8",lw=1)
        ax.set(xlabel=data.columns[0]+" effect",ylabel=data.columns[1]+" effect")
    else:
        data = pd.read_csv(out/"variance_explained.csv",dtype={"view":str})
        wide = data.pivot(index="view",columns="factor",values="R2")
        wide.plot.barh(ax=ax,color=[TEAL, "#45799C", ACCENT] if len(wide.columns)==3 else None,width=.7)
        ax.set(xlim=(0,1),xlabel="Fraction of view variance explained",ylabel="")
        ax.legend(frameon=False, loc="upper right",title=None)
    finish(fig,out/"model.png")


def narrative(lock, stats):
    doc = lock["manifest"]
    regime = doc["regime"]
    if regime=="A":
        k = len(doc["upstream_runs"])
        caveat = ("With k = 2, the Knapp-Hartung t reference has 1 df. The large critical value can be conservative, "
                  "yet nearly identical estimates can still give very narrow intervals. Heterogeneity is imprecise. "
                  "Each omission leaves a single estimate." if k==2 else
                  f"With k = {k}, the Knapp-Hartung t reference has {k-1} df. Inspect leave-one-study-out results.")
        return ("Independent cohorts",
                f"Random effects with REML and Knapp-Hartung inference across {lock['common']} eligible features. "
                f"{stats['BH_hits']} passed BH < 0.05. Median I-squared was {stats['median_I2']:.1f}%. "
                f"{stats['direction_conflicts']} features had discordant signs.",
                "First feature by adjusted p-value and ID. Parent intervals use 1.96 SE. The pooled interval uses t.",
                caveat)
    if regime=="C":
        p = stats["pairs"][0]
        rho = "undefined" if p["spearman_r"] is None else f"{p['spearman_r']:.3f}"
        return ("Side-by-side comparison",
                f"{p['study_a']} and {p['study_b']} share {p['shared']} eligible features across all views. "
                f"Spearman r was {rho}. Sign agreement was {p['sign_agreement']:.1%}.",
                "The plot shows feature effects for the first pair. See concordance.csv for every pair.",
                "NO_STATISTICAL_POOLING. Differences in populations, scale or contrast can change the signs. "
                "These associations describe features and cannot measure donor-level coupling.")
    batch = stats["max_batch_R2"]
    return ("Shared latent factors" if regime=="B1" else "Supervised DIABLO components",
            f"{lock['common']} matched donors. Every view entered with equal total variance. "
            + ("No variable batch labels were available." if batch is None else
               f"The largest in-sample association with a batch label had R-squared {batch:.2f}."),
            "Marginal R-squared projects the centered view onto one score. Joint uses the score span. "
            "Marginal values need not add.",
            "Small-sample caveat. Factor signs are arbitrary and loadings can be unstable. "
            "These exploratory in-sample summaries cannot establish predictive performance. "
            "Check stability on held-out donors before using the scores.")


def proposal(lock, audit, metrics):
    doc, plan = lock["manifest"],lock["decision"]
    title, summary, caption, caveat = narrative(lock,metrics)
    parents = "\n".join(f"- {p['assay_id']} / {p['contrast_numerator']} versus {p['contrast_denominator']}"
                        + (f" / donor-level {p['donor_view']['assay']} view {p['donor_view']['path']}"
                           if p.get("donor_view") else "") for p in doc["upstream_runs"])
    label = parent_label(doc["upstream_runs"])
    if "views" in label:
        parents += f"\n\n{label}. Views of one run are assays of the same study, not independent evidence."
    decisions = ", ".join(audit["caveats"]) or "None"
    return f"""# Gate B / {doc['integration_id']}

{doc['question']}

## Parent evidence

{parents}

Regime {doc['regime']} with {doc['engine']} {doc['engine_version']}. The reviewed plan uses
{plan['feature_selection']} and scaling {plan['view_scaling']}. {plan['reason']}

## {title}

{summary}

{caption}

{caveat}

## Diagnostics and eligibility

Acknowledged caveats. {decisions}.

Review the parent-specific counts in run/04_results/model_attrition.json, the locked inputs in
run/04_results/harmonized_manifest_locked.json and the donor audit in run/04_results/integration_audit.json.
Only eligible shared features enter effect comparisons. Matched models use complete variable features.
See the recorded environment and engine log for runtime advisories where applicable.
"""


def schematic(lock, attrition):
    """Use only the two verified count records. Equal-sized boxes denote steps, never magnitudes."""
    if lock["counts"]!=attrition["views"] or lock["common"]!=attrition["common"]:
        raise ValueError("Schematic counts disagree with locked inputs")
    cards = []
    for i,(name,record) in enumerate(attrition["views"].items()):
        start, retained = record["input"], record["retained"]
        y = 52+115*i
        cards.append(f'''<g transform="translate(0 {y})">
        <text x="24" y="-10" class="name">{escape(name)}</text>
        <rect x="24" width="216" height="62" rx="6" fill="#e6f3f4"/>
        <text x="40" y="39">{start:,} input features</text>
        <path d="M240 31H300 M510 31H570" fill="none" stroke="#006e67" stroke-width="3" marker-end="url(#arrow)"/>
        <rect x="304" width="206" height="62" rx="6" fill="#fbeee8"/>
        <text x="320" y="39">{start-retained:,} excluded</text>
        <rect x="574" width="216" height="62" rx="6" fill="#e6f3f4"/>
        <text x="590" y="39">{retained:,} retained</text></g>''')
    across = parent_label(lock["manifest"]["upstream_runs"])
    return f'''<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width">
<title>Integration flow</title><style>body{{margin:6vw auto;padding:0 4vw;max-width:870px;background:#fff;color:#122f46;
font:18px/1.5 system-ui}}h1{{line-height:1.15}}text{{fill:#122f46;font-size:18px}}.name,b{{fill:#006e67;color:#006e67;
font-weight:700}}svg{{width:100%}}footer{{border-top:3px solid #006e67;padding:1em 0}}</style>
<body><b>{"SYNTHETIC / TEST_PASS" if lock["fixture"] else "GATE B / PASS"}</b>
<h1>How the analysis set was formed</h1><p>Each row traces one approved {"view" if "view" in across else "parent"}. Boxes show steps at equal size.</p>
<svg viewBox="0 0 820 {115*len(cards)+34}" role="img" aria-labelledby="label">
<title id="label">Input features, exclusions and retained features per study</title>
<defs><marker id="arrow" markerWidth="6" markerHeight="6" refX="6" refY="3" orient="auto">
<path d="M0 0L6 3L0 6Z" fill="#006e67"/></marker></defs>{''.join(cards)}</svg>
<footer><b>{lock['common']:,} shared {escape(attrition['common_unit'])}</b> across {across}.
Regime {escape(attrition['regime'])}.</footer></body></html>'''


def report(run, dest, lock, record):
    """Draw integration_schematic.html and Integration_Report.pdf into dest (reportlab is imported here only)."""
    from reportlab.lib.colors import HexColor
    from reportlab.lib.pagesizes import A4
    from reportlab.lib.styles import ParagraphStyle
    from reportlab.platypus import SimpleDocTemplate, Image, Table, Paragraph, PageBreak

    out = run/"04_results"
    doc = lock["manifest"]
    audit = json.loads((out/"integration_audit.json").read_text())
    counts = json.loads((out/"model_attrition.json").read_text())
    metrics = json.loads((out/"analysis_summary.json").read_text())
    (dest/"integration_schematic.html").write_text(numeric_report.schematic(run, schematic(lock,counts)))
    story = []

    def line(text, size=11, color=INK, bold=False, before=0):
        style = ParagraphStyle("text",fontSize=size,leading=size*1.35,textColor=HexColor(color),
                               spaceBefore=before,spaceAfter=7,fontName="Helvetica-Bold" if bold else "Helvetica")
        story.append(Paragraph(escape(str(text)),style))

    def frame(canvas, pdf):
        canvas.setTitle("Integration review")
        canvas.setFillColor(HexColor(TEAL))
        canvas.rect(40,794,514,3,stroke=0,fill=1)
        canvas.setFont("Helvetica-Bold",9)
        canvas.drawString(40,807,"STAGE 3     /     REGIME "+doc["regime"])
        canvas.drawRightString(554,807,"SYNTHETIC   /   TEST_PASS ONLY" if lock["fixture"]
                               else f"GATE B   /   {record['gate_status']}")
        canvas.setFillColor(HexColor(INK))
        canvas.drawString(40,29,doc["integration_id"][:55])
        canvas.drawRightString(554,29,f"INTEGRATION     /     {pdf.page:02d}")

    line("Cohort and assay review",23,bold=True)
    line(doc["question"],12)
    line(f"{parent_label(doc['upstream_runs'])}   /   {counts['common']:,} common {counts['common_unit']}",13,TEAL,True,8)
    for name,c in counts["views"].items():
        detail = f"   /   {c['unmatched']} unmatched donors" if "unmatched" in c else ""
        line(f"{name}   /   {c['retained']:,} of {c['input']:,} features retained{detail}")
        if "reasons" in c:
            removed = [f"{v} {k.replace('_', ' ')}" for k,v in c["reasons"].items() if k != "eligible"]
            if removed:
                line("Excluded rows by reason. "+", ".join(removed)+".", 10)
    line("Before harmonization",14,TEAL,True,12)
    story.append(Table([[Image(str(out/name),244,151) for name in ("variance.png","leverage.png")]],
                       colWidths=[253,253],style=[("LEFTPADDING",(0,0),(-1,-1),0)]))
    line("Variance depends on measurement units and feature counts. Donor distances use median-centered profiles. "
         "Rust marks observations beyond the review cutoff.",10)
    line("Reviewed diagnostics",14,TEAL,True,12)
    line(f"Maximum to minimum variance ratio {audit['total_variance_ratio']:.2f}. "
         f"Feature count ratio {audit['features_ratio']:.2f}.")
    for f in audit["findings"]:
        line(f"{f['view']} / {f['code']}. {f['detail']}",10,ACCENT)
    line("Plan rationale",13,TEAL,True,8)
    line(lock["decision"]["reason"])
    story.append(PageBreak())
    title, summary, caption, caveat = narrative(lock,metrics)
    line(title,22,bold=True)
    engine = "Descriptive effects" if doc["regime"]=="C" else f"{doc['engine']} {doc['engine_version']}"
    line(f"{engine}   /   {lock['decision']['feature_selection'].replace('_',' ')}   /   "
         f"scaling {lock['decision']['view_scaling'].replace('_',' ')}",11,TEAL,True,4)
    line(summary,12,before=8)
    story.append(Image(str(out/"model.png"),490,245))
    line(caption,10)
    line("Limits on interpretation",14,TEAL,True,14)
    line(caveat,11,ACCENT)
    line("Review record",14,TEAL,True,12)
    line(f"Gate B round {record['round']}. The accompanying tables, reviewed plan and schematic record the "
         "inputs, exclusions and analysis scope.")
    if lock["fixture"]:
        line("Simulated measurements and mock review. No scientific claims are authorized.",10,bold=True)
    pdf = SimpleDocTemplate(str(dest/"Integration_Report.pdf"),pagesize=A4,leftMargin=36,rightMargin=36,
                            topMargin=62,bottomMargin=48)
    story.extend(numeric_report.flowables(run))
    pdf.build(story,onFirstPage=frame,onLaterPages=frame)


def package(run, dest, lock, record, reviewed, parent_units=None):
    """Draw both reports, copy the reviewed tables and figures, and seal final_handoff/ through visual_gate.
    parent_units: {assay_id: (distinct unit ids, source)} from parent_unit_sets()."""
    out = run/"04_results"
    report(run, dest, lock, record)
    (dest/"figures").mkdir(exist_ok=True)
    for path in out.iterdir():
        if (path.is_file() and "run/04_results/"+path.name in reviewed
                and path.suffix in (".csv",".json",".png",".log",".txt")):
            shutil.copyfile(path, dest/("figures" if path.suffix == ".png" else "")/path.name)
    shutil.copyfile(run/"05_review/stage3_proposal.md",dest/"stage3_proposal.md")
    doc = lock["manifest"]
    attrition = json.loads((out/"model_attrition.json").read_text())
    donors, source = donor_count(doc["regime"], attrition, parent_units)
    figures = visual_gate.figures_from_specs(run, dest, figure_specs(doc["regime"]), n_independent_donors=donors,
                                             donor_count_source=source, synthetic=lock["fixture"])
    fields = {"schema_version": "1.0", "study_id": doc["integration_id"], "run_id": Path(run).name,
              "regime": doc["regime"], "gate_a": "PER_PARENT", "gate_b": record["gate_status"],
              "approved_scientific_claims": [], "scientific_question": doc["question"],
              "qc_report": "Integration_Report.pdf", "schematic": "integration_schematic.html",
              "upstream_runs": [{k: e.get(k) for k in ("assay_id", "modality", "run_dir", "stage2_bundle_sha256")}
                                | ({"donor_view": e["donor_view"]} if e.get("donor_view") else {})
                                for e in doc["upstream_runs"]]}
    return visual_gate.seal_handoff(
        run, dest, gate=record, figures=figures, handoff_fields=fields,
        reports=[{"report_id": "integration_report", "file": "Integration_Report.pdf", "media_type": "pdf"},
                 {"report_id": "integration_schematic", "file": "integration_schematic.html", "media_type": "html"}],
        required_instructions=("CLAUDE.md", "agents/handoff-compiler.md", "agents/integration-specialist.md"))
