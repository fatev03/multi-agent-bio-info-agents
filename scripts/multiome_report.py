"""Wave 3A QC plots and reviewed handoff."""
import json
from pathlib import Path
import shutil
import subprocess
import tempfile
import textwrap

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from reportlab.pdfgen.canvas import Canvas
from reportlab.lib.pagesizes import A4

from validate_design import sha256

INK, TEAL, ORANGE = "#153047", "#087970", "#bb501c"


def plots(q, cells, donors):
    with plt.rc_context({"axes.spines.top": False, "axes.spines.right": False,
                         "axes.titlelocation": "left", "text.color": INK}):
        fig, axes = plt.subplots(3, 2, figsize=(10, 9), layout="constrained")
        for ax, key, label in zip(axes.flat,
                ["fragments_in_peaks", "tss_enrichment", "frip", "nucleosome_signal", "blacklist_fraction"],
                ["Fragments in peaks", "TSS enrichment", "FRiP", "Nucleosome signal", "Blacklist fraction"]):
            ax.hist(cells[key], bins=25, color=TEAL)
            ax.set_title(label)
            ax.set_ylabel("Cells")
        ax = axes[-1, -1]
        ax.bar(np.arange(len(donors)), donors.cells, color=INK)
        ax.set_title("Cell balance by donor")
        ax.set_ylabel("Cells")
        ax.set_xlabel("Donor index")
        fig.savefig(q / "chromatin_qc.png", dpi=150)
        plt.close(fig)

def read(path):
    return json.loads(path.read_text())


def verified_flow(run):
    q = run / "02_qc_and_prep"
    emp = read(q / "qc_empirical.json")
    design = read(run / "01_download/design_gate.json")
    path = run / "04_results/model_attrition.json"
    if sha256(path) != design["inputs"]["model/model_attrition.json"]["sha256"]:
        raise ValueError("Unbound attrition")
    info = read(path)
    flow = info["flow"]
    for key in ("cells", "donors", "peaks", "genes"):
        row = flow[key]
        if (set(row) != {"input", "removed", "retained"} or
                any(type(n) is not int or n < 0 for n in row.values()) or
                row["input"] != emp[key] or row["input"] != row["removed"] + row["retained"]):
            raise ValueError(f"Inconsistent {key} totals")
    if (flow["cells"]["retained"] != design["cell_count"] or
            flow["donors"]["retained"] != design["biological_units"] or
            emp["source_feature_count"] != emp["peaks"] + emp["genes"] or
            emp["paired_barcodes"] not in (None, emp["cells"]) or
            emp["blacklist_peaks"] > flow["peaks"]["removed"]):
        raise ValueError("Inconsistent donor, feature or pairing counts")
    for fit in info["fits"].values():
        for key, axis in (("atac", "peaks"), ("rna", "genes")):
            if key not in fit:
                continue
            row = fit[key]
            if (row["eligible"] + row["withheld_empty_stratum"] != flow[axis]["retained"]
                    or not 0 <= row["tested"] <= row["eligible"]):
                raise ValueError("Inconsistent fitted feature counts")
    return info


def schematic(flow, fixture):
    parts = ['<!doctype html><html lang="en"><meta charset="utf-8"><title>QC attrition</title>',
             '<style>body{margin:4% auto;max-width:920px;color:#153047;font:18px system-ui}',
             'svg{width:100%;height:auto}text{fill:#153047}.kept{fill:#fff;font-weight:bold}</style>',
             '<h1>QC attrition</h1>', '<p>Synthetic fixture only</p>' if fixture else '',
             '<svg viewBox="0 0 900 410" role="img" aria-labelledby="name">',
             '<title id="name">Counts entering QC, removed and retained on each axis</title>']
    for x, label in [(255, "Input"), (525, "Removed"), (785, "Retained")]:
        parts.append(f'<text x="{x}" y="33" text-anchor="middle">{label}</text>')
    for i, key in enumerate(("cells", "donors", "peaks", "genes")):
        row = flow[key]
        if not row["input"]:
            continue
        y = 90 + 89*i
        parts.append(f'<text x="12" y="{y+6}">{key.title()}</text>'
                     f'<path d="M340 {y}h360m-12 -8 12 8 -12 8" stroke="#516878" stroke-width="3" fill="none"/>')
        for x, col, fill in [(255, "input", "#e7eef4"), (525, "removed", "#fbe4cd"), (785, "retained", TEAL)]:
            parts.append(f'<rect x="{x-88}" y="{y-30}" width="176" height="60" rx="8" fill="{fill}"/>'
                         f'<text class="{("kept" if col == "retained" else "")}" x="{x}" y="{y+7}" '
                         f'text-anchor="middle">{row[col]:,}</text>')
    return "".join(parts) + ("</svg><p>Each row counts a separate unit. Retained features undergo "
                             "additional support checks within each cell type.</p>"
                             "<p>Sources: qc_empirical.json, design_gate.json and model_attrition.json.</p></html>")


def chart(out, path, paired):
    fig, axes = plt.subplots(1, 2, figsize=(10, 4), layout="constrained")
    if paired:
        w = pd.read_csv(out / "wnn_weights.csv")
        axes[0].hist(w["RNA.weight"], range=(0, 1), bins=30, color=TEAL)
        axes[0].set(xlabel="RNA weight", ylabel="Cells")
        for cutoff in (.05, .95):
            axes[0].axvline(cutoff, color=ORANGE, ls="--")
        links = pd.read_csv(out / "cis_peak_gene_links.csv")
        axes[1].hist(links.spearman_rho, bins=25, range=(-1, 1), color=INK)
        axes[1].set(xlabel="Donor Spearman correlation", ylabel="Cis pairs across cell types")
    else:
        audit = pd.read_csv(out / "lsi_depth.csv")
        axes[0].bar(audit.component, audit.depth_r, color=np.where(audit.retained, TEAL, ORANGE))
        axes[0].set(ylim=(-1, 1), xlabel="LSI component", ylabel="Correlation with depth")
        for cutoff in (-.7, .7):
            axes[0].axhline(cutoff, color=INK, ls="--")
        table = pd.read_csv(out / "differential_accessibility.csv")
        axes[1].scatter(table.log2FoldChange, table.voom_log2FoldChange, s=12, alpha=.55, color=TEAL)
        axes[1].axline((0, 0), slope=1, color=INK, ls="--")
        axes[1].set(xlabel="edgeR log2 fold change", ylabel="Voom log2 fold change")
    fig.savefig(path, dpi=150)
    plt.close(fig)


def pdf(run, cfg, info, folder):
    out, q = run / "04_results", run / "02_qc_and_prep"
    flow = info["flow"]
    paired = cfg["modality"] == "multiome"
    c = Canvas(str(folder / "Multiome_Report.pdf"), pagesize=A4, invariant=1)
    c.setTitle("Chromatin accessibility | Donor analysis")
    status = "SYNTHETIC  /  TEST_PASS" if cfg.get("fixture") else "GATE A  /  PASS"

    def label(x, y, msg, size=11, bold=False, color=INK):
        c.setFillColor(color)
        c.setFont("Helvetica-Bold" if bold else "Helvetica", size)
        c.drawString(x, y, str(msg))

    def para(y, msg):
        for line in textwrap.wrap(msg, 88):
            label(42, y, line, 10.5)
            y -= 15
        return y

    def page(number, title):
        label(42, 797, "WAVE 3A    /    " + cfg["modality"].upper(), 10, True, TEAL)
        label(388, 797, status, 10, True, ORANGE)
        label(42, 749, title, 26, True)
        c.setStrokeColor(TEAL)
        c.line(42, 58, 551, 58)
        label(42, 36, "Donor pseudobulk     /     Stage 2 numerical evidence", 9)
        label(510, 36, f"{number}   /   {3 if paired else 2}", 9)

    page(1, "Chromatin quality and retention")
    for i, (key, row) in enumerate(flow.items()):
        if row["input"]:
            x = 42 + i*130
            label(x, 707, key.upper(), 10, True, TEAL)
            label(x, 682, f"{row['retained']:,} of {row['input']:,}", 14, True)
    c.drawImage(str(q / "chromatin_qc.png"), 42, 202, 510, 459)
    label(42, 169, "Before filtering", 14, True)
    para(146, "Peak counts are divided by total fragments for FRiP. Blacklist fraction measures "
         "the share of peak counts in excluded regions. TSS enrichment and nucleosome signal "
         "come from the supplied fragment QC. Cell and feature filters are pooled across labels.")
    c.showPage()
    page(2, "Donor accessibility estimates")
    contrast = read(out / "runtime.json")["contrast"]
    label(42, 715, textwrap.shorten(f"{contrast[0]} versus {contrast[1]}", width=64), 13, True, TEAL)
    para(689, "Each observed donor contributes one count sum per cell type. Robust edgeR QL tests "
         "use a batch term when variable. Features with an empty fitted stratum are withheld.")
    chart(out, folder / "accessibility.png", False)
    c.drawImage(str(folder / "accessibility.png"), 42, 433, 510, 204)
    para(409, "Orange bars mark excluded components. Absolute depth correlations above 0.70 are "
         "excluded before neighborhood analysis. The diagonal marks agreement between the two fits.")
    para(364, info["normalization"])
    label(42, 310, "Highest-ranked accessibility estimates", 14, True)
    claims = pd.read_csv(out / "claims_table.csv", dtype=str, keep_default_na=False)
    for i, title in enumerate(("Cell type", "Peak", "Donors", "log2 change", "BH adjusted P")):
        label([42, 151, 294, 365, 461][i], 282, title, 10, True, TEAL)
    for j, row in enumerate(claims[claims.assay == "atac"].itertuples()):
        for x, value in zip([42, 151, 294, 365, 461], [row.cell_type[:14], row.feature_id[:20], row.n_donors,
                           f"{float(row.log2FoldChange):.2f}", f"{float(row.padj):.3g}"]):
            label(x, 258-21*j, value, 10)
    para(112, "BH adjustment applies within each cell type and assay. These rows are selected "
         "examples. See the result tables for full identifiers, sensitivities and all estimates.")
    c.showPage()
    if paired:
        page(3, "Paired RNA and accessibility")
        w = info["wnn"]
        para(702, f"Seurat WNN combines RNA principal components and depth-screened ATAC LSI "
             f"for {flow['cells']['retained']:,} matched barcodes. The donor tests use supplied cell types.")
        chart(out, folder / "paired.png", True)
        c.drawImage(str(folder / "paired.png"), 42, 441, 510, 204)
        label(42, 406, "Modality weights", 15, True, TEAL)
        para(380, f"Mean RNA weight {w['mean_rna_weight']:.3f}. Mean ATAC weight {w['mean_atac_weight']:.3f}. "
             f"Either weight exceeded 0.95 in {w['collapsed_cells']:,} cells. Dashed lines mark both thresholds.")
        label(42, 303, "Local concordance", 15, True, TEAL)
        para(277, "Within each cell type, the analysis compares normalized peak and RNA sums across "
             "donors. It pairs peak centers with gene transcription start sites on the same chromosome "
             "within 100 kb. Shared batch or condition effects can induce correlation. These associations "
             "do not establish regulation.")
        label(42, 167, "RNA inference", 15, True, TEAL)
        para(141, "PyDESeq2 Wald tests use positive-count size factors and a mean dispersion trend. "
             "See differential_expression.csv for primary estimates and edgeR QL sensitivity results.")
        c.showPage()
    c.save()


def package(run, cfg, gate):
    info = verified_flow(run)
    fixture = cfg.get("fixture", False)
    review = run / "05_review"
    dest = run / "final_handoff"
    if dest.exists():
        raise ValueError("Already packaged")
    with tempfile.TemporaryDirectory(dir=run) as tmp:
        folder = Path(tmp) / "package"
        folder.mkdir()
        pdf(run, cfg, info, folder)
        renders = Path(tmp) / "pages"
        renders.mkdir()
        subprocess.run(["pdftoppm", "-png", "-r", "110", folder / "Multiome_Report.pdf",
                        renders / "page"], check=True)
        if len(list(renders.glob("*.png"))) != (3 if cfg["modality"] == "multiome" else 2):
            raise ValueError("Incomplete PDF rendering")
        html = folder / "multiome_schematic.html"
        html.write_text(schematic(info["flow"], fixture))
        for name in ["claims_table.csv", "differential_accessibility.csv", "model_attrition.json", "runtime.json",
                     "lsi_depth.csv"] + (["differential_expression.csv", "cis_peak_gene_links.csv",
                                          "wnn_weights.csv"] if cfg["modality"] == "multiome" else []):
            shutil.copyfile(run / "04_results" / name, folder / name)
        shutil.copyfile(review / "stage2_proposal.md", folder / "stage2_proposal.md")
        index = {"status": "FIXTURE_ONLY" if fixture else "APPROVED", "gate_a": gate["gate_status"],
                 "bundle_sha256": gate["bundle_sha256"],
                 "artifact_sha256": {p.name: sha256(p) for p in sorted(folder.iterdir())}}
        (folder / "HANDOFF.json").write_text(json.dumps(index, indent=2) + "\n")
        shutil.copyfile(html, review / html.name)
        shutil.copytree(renders, review / "multiome_pages", dirs_exist_ok=True)
        folder.rename(dest)
