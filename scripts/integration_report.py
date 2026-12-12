"""Static Stage 3 plots and approved integration handoff."""
from html import escape
import json
import shutil

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

INK, TEAL, ACCENT, SKY = "#122F46", "#006E67", "#A63D25", "#E6F3F4"


def finish(fig, path):
    for ax in fig.axes:
        ax.spines[["right","top"]].set_visible(False)
        ax.spines[["left","bottom"]].set_color("#AFC2CA")
        ax.tick_params(colors=INK, labelsize=10)
        ax.set_axisbelow(True)
        ax.grid(axis="x", alpha=.16)
    fig.savefig(path, dpi=155)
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
                        for p in doc["upstream_runs"])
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
    return f'''<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width">
<title>Integration flow</title><style>body{{margin:6vw auto;padding:0 4vw;max-width:870px;background:#fff;color:#122f46;
font:18px/1.5 system-ui}}h1{{line-height:1.15}}text{{fill:#122f46;font-size:18px}}.name,b{{fill:#006e67;color:#006e67;
font-weight:700}}svg{{width:100%}}footer{{border-top:3px solid #006e67;padding:1em 0}}</style>
<body><b>{"SYNTHETIC / TEST_PASS" if lock["fixture"] else "GATE B / APPROVED"}</b>
<h1>How the analysis set was formed</h1><p>Each row traces one approved parent. Boxes show steps at equal size.</p>
<svg viewBox="0 0 820 {115*len(cards)+34}" role="img" aria-labelledby="label">
<title id="label">Input features, exclusions and retained features per study</title>
<defs><marker id="arrow" markerWidth="6" markerHeight="6" refX="6" refY="3" orient="auto">
<path d="M0 0L6 3L0 6Z" fill="#006e67"/></marker></defs>{''.join(cards)}</svg>
<footer><b>{lock['common']:,} shared {escape(attrition['common_unit'])}</b> across {len(cards)} parents.
Regime {escape(attrition['regime'])}.</footer></body></html>'''


def package(run, dest, lock, record, reviewed):
    from reportlab.lib.colors import HexColor
    from reportlab.lib.pagesizes import A4
    from reportlab.lib.styles import ParagraphStyle
    from reportlab.platypus import SimpleDocTemplate, Image, Table, Paragraph, PageBreak

    out = run/"04_results"
    doc = lock["manifest"]
    audit = json.loads((out/"integration_audit.json").read_text())
    counts = json.loads((out/"model_attrition.json").read_text())
    metrics = json.loads((out/"analysis_summary.json").read_text())
    (dest/"integration_schematic.html").write_text(schematic(lock,counts))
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
        canvas.drawRightString(554,807,"SYNTHETIC   /   TEST_PASS ONLY" if lock["fixture"] else "GATE B   /   PASS")
        canvas.setFillColor(HexColor(INK))
        canvas.drawString(40,29,doc["integration_id"][:55])
        canvas.drawRightString(554,29,f"INTEGRATION     /     {pdf.page:02d}")

    line("Cohort and assay review",23,bold=True)
    line(doc["question"],12)
    line(f"{len(counts['views'])} parent studies   /   {counts['common']:,} common {counts['common_unit']}",13,TEAL,True,8)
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
    pdf.build(story,onFirstPage=frame,onLaterPages=frame)
    for path in out.iterdir():
        if (path.is_file() and "run/04_results/"+path.name in reviewed
                and path.suffix in (".csv",".json",".png",".log",".txt")):
            shutil.copyfile(path,dest/path.name)
    shutil.copyfile(run/"05_review/stage3_proposal.md",dest/"stage3_proposal.md")
    (dest/"review.json").write_text(json.dumps({k: record[k] for k in ("gate_status","round","bundle_sha256")},
                                               indent=2)+"\n")
