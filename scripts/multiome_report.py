"""Wave 3A QC plots and reviewed handoff.

The package keeps scientific and visual approval apart (scripts/visual_gate.py). HANDOFF.json records
scientific_gate, render_status, visual_inspection (PENDING) and release_status (BLOCKED_PENDING_VISUAL_REVIEW);
only `visual_gate.py verify` can release it, after an inspection receipt bound to the rendered page hashes.
"""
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

from validate_design import sha256
import visual_gate

ROOT = Path(__file__).resolve().parents[1]
INK, TEAL, ORANGE = "#153047", "#087970", "#bb501c"
EXPORT_DPI = 300
PAGES_REL = "05_review/multiome_pages"
REPORT = "Multiome_Report.pdf"
# Publication figures and their provenance. Units and uncertainty describe what chart() draws; source tables are
# hashed from the run at packaging time.
FIGURES = {
    "accessibility": {
        "paired_only": False,
        "sources": ("04_results/lsi_depth.csv", "04_results/differential_accessibility.csv"),
        "biological_unit": "Panel A: LSI component of the cell-level embedding. Panel B: peak, estimated from "
                           "donor pseudobulk sums within each cell type.",
        "uncertainty": "None drawn. Panel A shows point correlations with depth; panel B compares point log2 fold "
                       "changes from edgeR and voom. BH adjusted P values are in differential_accessibility.csv.",
    },
    "paired": {
        "paired_only": True,
        "sources": ("04_results/wnn_weights.csv", "04_results/cis_peak_gene_links.csv"),
        "biological_unit": "Panel A: cell (WNN RNA modality weight). Panel B: cis peak-gene pair, Spearman "
                           "correlation across donors within a cell type.",
        "uncertainty": "None drawn. Histograms of point values; dashed lines mark the 0.05 and 0.95 weight "
                       "thresholds.",
    },
}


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


def chart(out, stem, paired):
    """Write stem.png (300 DPI) and stem.pdf. The dense scatter layer is rasterized; axes and labels stay vector."""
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
        axes[1].scatter(table.log2FoldChange, table.voom_log2FoldChange, s=12, alpha=.55, color=TEAL,
                        rasterized=True)
        axes[1].axline((0, 0), slope=1, color=INK, ls="--")
        axes[1].set(xlabel="edgeR log2 fold change", ylabel="Voom log2 fold change")
    paths = [stem.with_suffix(".png"), stem.with_suffix(".pdf")]
    fig.savefig(paths[0], dpi=EXPORT_DPI)
    fig.savefig(paths[1], dpi=EXPORT_DPI, metadata={"CreationDate": None, "ModDate": None})
    plt.close(fig)
    return paths


def figures(run, cfg, info, folder):
    """Export each figure and return figures/figure_manifest.json, filled only from files in the run."""
    folder.mkdir()
    script = run / "04_results/scripts/multiome_report.py"
    if not script.is_file():
        raise ValueError("Missing the hash-locked plotting script 04_results/scripts/multiome_report.py")
    entries = []
    for fid, spec in FIGURES.items():
        if spec["paired_only"] and cfg["modality"] != "multiome":
            continue
        for rel in spec["sources"]:
            if not (run / rel).is_file():
                raise ValueError(f"Missing figure source table {rel}")
        png, vector = chart(run / "04_results", folder / fid, spec["paired_only"])
        dpi = visual_gate.png_dpi(png)
        if dpi != EXPORT_DPI:
            raise ValueError(f"{png.name} exported at {dpi} DPI, expected {EXPORT_DPI}")
        entries.append({
            "figure_id": fid,
            "source_table": list(spec["sources"]),
            "source_sha256": {rel: sha256(run / rel) for rel in spec["sources"]},
            "plot_script": "04_results/scripts/multiome_report.py",
            "plot_script_sha256": sha256(script),
            "output_sha256": {f"figures/{p.name}": sha256(p) for p in (png, vector)},
            "biological_unit": spec["biological_unit"],
            "n_independent_donors": info["flow"]["donors"]["retained"],
            "uncertainty": spec["uncertainty"],
            "synthetic": cfg.get("fixture", False) is True,
            "export_dpi": dpi,
            "visual_inspection": visual_gate.PENDING,
        })
    manifest = {"schema": "figure_manifest/1", "figures": entries}
    (folder / "figure_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    return manifest


def instruction_snapshot(folder):
    """Copy the active agent instructions and policy into the package and record their hashes."""
    folder.mkdir()
    files = sorted((ROOT / ".claude/agents").glob("*.md")) + [ROOT / "CLAUDE.md"]
    for src in files:
        shutil.copyfile(src, folder / src.name)
    return {src.relative_to(ROOT).as_posix(): sha256(src) for src in files}


def pdf(run, cfg, info, folder):
    from reportlab.lib.pagesizes import A4
    from reportlab.pdfgen.canvas import Canvas

    out, q = run / "04_results", run / "02_qc_and_prep"
    flow = info["flow"]
    paired = cfg["modality"] == "multiome"
    c = Canvas(str(folder / REPORT), pagesize=A4, invariant=1)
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
    c.drawImage(str(folder / "figures/accessibility.png"), 42, 433, 510, 204)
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
        c.drawImage(str(folder / "figures/paired.png"), 42, 441, 510, 204)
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
        figure_manifest = figures(run, cfg, info, folder / "figures")
        pdf(run, cfg, info, folder)
        renders = Path(tmp) / "pages"
        renders.mkdir()
        subprocess.run(["pdftoppm", "-png", "-r", "110", folder / REPORT, renders / "page"], check=True)
        if len(list(renders.glob("*.png"))) != (3 if cfg["modality"] == "multiome" else 2):
            raise ValueError("Incomplete PDF rendering")
        if any(p.stat().st_size == 0 for p in renders.glob("*.png")):
            raise ValueError("Empty rendered page")
        html = folder / "multiome_schematic.html"
        html.write_text(schematic(info["flow"], fixture))
        for name in ["claims_table.csv", "differential_accessibility.csv", "model_attrition.json", "runtime.json",
                     "lsi_depth.csv"] + (["differential_expression.csv", "cis_peak_gene_links.csv",
                                          "wnn_weights.csv"] if cfg["modality"] == "multiome" else []):
            shutil.copyfile(run / "04_results" / name, folder / name)
        shutil.copyfile(review / "stage2_proposal.md", folder / "stage2_proposal.md")
        agents = instruction_snapshot(folder / "agent_instructions")
        # A new package needs a new inspection: earlier receipts never carry over, even for identical pages.
        receipt = run / visual_gate.RECEIPT_REL
        if receipt.exists():
            receipt.rename(receipt.with_name(f"visual_inspection_receipt.superseded_{gate['bundle_sha256'][:12]}_"
                                             f"{visual_gate.now_utc().replace(':', '')}.json"))
        pages = run / PAGES_REL
        if pages.exists():
            shutil.rmtree(pages)                       # derived renders of an earlier attempt
        shutil.copytree(renders, pages)
        page_sha = visual_gate.page_hashes(pages)
        index = {"status": "FIXTURE_ONLY" if fixture else visual_gate.BLOCKED,
                 "scientific_gate": gate["gate_status"], "gate_a": gate["gate_status"], "fixture": fixture,
                 "render_status": "COMPLETE", "visual_inspection": visual_gate.PENDING,
                 "release_status": visual_gate.BLOCKED,
                 "visual_receipt": {"status": "ABSENT", "receipt_sha256": None, "path": visual_gate.RECEIPT_REL,
                                    "reasons": []},
                 "rendered_pages": {"dir": PAGES_REL, "report": f"final_handoff/{REPORT}", "sha256": page_sha},
                 "bundle_sha256": gate["bundle_sha256"],
                 "figure_manifest": visual_gate.FIGURE_MANIFEST_REL,
                 "figure_ids": [item["figure_id"] for item in figure_manifest["figures"]],
                 "agent_instructions_sha256": agents,
                 "artifact_sha256": {p.relative_to(folder).as_posix(): sha256(p)
                                     for p in sorted(folder.rglob("*")) if p.is_file()}}
        (folder / "HANDOFF.json").write_text(json.dumps(index, indent=2) + "\n")
        shutil.copyfile(html, review / html.name)
        folder.rename(dest)
    return index
