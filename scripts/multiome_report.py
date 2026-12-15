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
MAX_WIDTH_IN = 7.2          # double-column maximum (templates/viz_theme/README.md)
QC_METRICS = (("fragments_in_peaks", "Fragments in peaks"), ("tss_enrichment", "TSS enrichment"), ("frip", "FRiP"),
              ("nucleosome_signal", "Nucleosome signal"), ("blacklist_fraction", "Blacklist fraction"))
# Publication figures. Units and uncertainty describe what the drawing code shows; source tables, the plotting
# script and the outputs are hashed from the run at packaging time, and donor counts come from model outputs.
FIGURES = {
    "chromatin_qc": {
        "modalities": ("scatac", "multiome"),
        "sources": ("02_qc_and_prep/cell_qc.csv", "02_qc_and_prep/donor_qc.csv"),
        "uncertainty": "None drawn. Panels A-E are histograms of per-cell values before filtering; panel F shows "
                       "cell counts per donor.",
    },
    "accessibility": {
        "modalities": ("scatac", "multiome"),
        "sources": ("04_results/lsi_depth.csv", "04_results/differential_accessibility.csv"),
        "uncertainty": "None drawn. Panel A shows point correlations with depth; panel B compares point log2 fold "
                       "changes from edgeR and voom. BH adjusted P values are in differential_accessibility.csv.",
    },
    "paired": {
        "modalities": ("multiome",),
        "sources": ("04_results/wnn_weights.csv", "04_results/cis_peak_gene_links.csv"),
        "uncertainty": "None drawn. Histograms of point values; dashed lines mark the 0.05 and 0.95 weight "
                       "thresholds.",
    },
}


def save_figure(fig, paths):
    for path in paths:
        if path.suffix == ".pdf":
            fig.savefig(path, dpi=EXPORT_DPI, metadata={"CreationDate": None, "ModDate": None})
        else:
            fig.savefig(path, dpi=EXPORT_DPI)
    plt.close(fig)
    return paths


def qc_chart(cells, donors, paths):
    """Per-cell QC distributions before filtering and cell balance by donor (300 DPI, 7.2 in wide)."""
    with plt.rc_context({"axes.spines.top": False, "axes.spines.right": False,
                         "axes.titlelocation": "left", "text.color": INK}):
        fig, axes = plt.subplots(3, 2, figsize=(MAX_WIDTH_IN, 6.48), layout="constrained")
        for ax, (key, label) in zip(axes.flat, QC_METRICS):
            ax.hist(cells[key], bins=25, color=TEAL)
            ax.set_title(label)
            ax.set_ylabel("Cells")
        ax = axes[-1, -1]
        ax.bar(np.arange(len(donors)), donors.cells, color=INK)
        ax.set_title("Cell balance by donor")
        ax.set_ylabel("Cells")
        ax.set_xlabel("Donor index")
        return save_figure(fig, paths)


def plots(q, cells, donors):
    qc_chart(cells, donors, [q / "chromatin_qc.png"])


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
    fig, axes = plt.subplots(1, 2, figsize=(MAX_WIDTH_IN, 2.88), layout="constrained")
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
    return save_figure(fig, [stem.with_suffix(".png"), stem.with_suffix(".pdf")])


def donor_counts(run, info, fid):
    """Panels with the independent donors behind each, read from model_attrition.json and checked against
    the result tables, so a figure never states more donors than were fitted."""
    flow, fits = info["flow"], info["fits"]
    cohort_in, cohort_kept = flow["donors"]["input"], flow["donors"]["retained"]
    if fid == "chromatin_qc":
        return cohort_in, {}, [
            {"panel": "A-E", "biological_unit": "cell (per-cell QC metric before filtering)",
             "n_independent_donors": cohort_in},
            {"panel": "F", "biological_unit": "donor (cells per donor before filtering)",
             "n_independent_donors": cohort_in}]
    assay, table, unit_b = (("atac", "04_results/differential_accessibility.csv",
                             "peak, estimated from donor pseudobulk sums within each cell type")
                            if fid == "accessibility" else
                            ("rna", "04_results/cis_peak_gene_links.csv",
                             "cis peak-gene pair, Spearman correlation across donors within a cell type"))
    by_type = {}
    for kind, fit in fits.items():
        if assay in fit:
            if type(fit.get("donors")) is not int or fit["donors"] < 1:
                raise ValueError(f"model_attrition.json lacks the fitted donor count for {kind}")
            by_type[kind] = fit["donors"]
    if not by_type:
        raise ValueError(f"No fitted {assay} cell types for {fid}")
    frame = pd.read_csv(run / table, usecols=["cell_type", "n_donors"], dtype={"cell_type": str})
    for kind, n in frame.groupby("cell_type").n_donors.max().items():
        if by_type.get(kind) != int(n):
            raise ValueError(f"{table} reports {n} donors for {kind}; the fit used {by_type.get(kind)}")
    unit_a = ("LSI component of the cell-level embedding" if fid == "accessibility"
              else "cell (WNN RNA modality weight)")
    panels = [{"panel": "A", "biological_unit": f"{unit_a}, cells from retained donors",
               "n_independent_donors": cohort_kept},
              {"panel": "B", "biological_unit": unit_b, "n_independent_donors_by_cell_type": by_type}]
    return min([cohort_kept, *by_type.values()]), by_type, panels


def figures(run, cfg, info, folder):
    """Export each figure and return figures/figure_manifest.json, filled only from files in the run.
    The manifest is immutable provenance: it is written once here and never updated afterwards."""
    folder.mkdir()
    script = run / "04_results/scripts/multiome_report.py"
    if not script.is_file():
        raise ValueError("Missing the hash-locked plotting script 04_results/scripts/multiome_report.py")
    entries = []
    for fid, spec in FIGURES.items():
        if cfg["modality"] not in spec["modalities"]:
            continue
        for rel in spec["sources"]:
            if not (run / rel).is_file():
                raise ValueError(f"Missing figure source table {rel}")
        paths = [folder / f"{fid}.png", folder / f"{fid}.pdf"]
        if fid == "chromatin_qc":
            cells = pd.read_csv(run / spec["sources"][0])
            donors = pd.read_csv(run / spec["sources"][1], index_col=0)
            qc_chart(cells, donors, paths)
        else:
            chart(run / "04_results", folder / fid, fid == "paired")
        dpi, size = visual_gate.png_dpi(paths[0]), visual_gate.png_size(paths[0])
        if dpi != EXPORT_DPI or size is None:
            raise ValueError(f"{paths[0].name} exported at {dpi} DPI, expected {EXPORT_DPI}")
        width, height = round(size[0] / dpi, 2), round(size[1] / dpi, 2)
        if width > MAX_WIDTH_IN + 0.01:
            raise ValueError(f"{paths[0].name} is {width} in wide; the maximum is {MAX_WIDTH_IN} in")
        n_min, by_type, panels = donor_counts(run, info, fid)
        entries.append({
            "figure_id": fid,
            "source_table": list(spec["sources"]),
            "source_sha256": {rel: sha256(run / rel) for rel in spec["sources"]},
            "plot_script": "04_results/scripts/multiome_report.py",
            "plot_script_sha256": sha256(script),
            "output_sha256": {f"figures/{p.name}": sha256(p) for p in paths},
            "biological_unit": " ".join(f"Panel {p['panel']}: {p['biological_unit']}." for p in panels),
            "n_independent_donors": n_min,
            "n_independent_donors_cohort": panels[0]["n_independent_donors"],
            "n_independent_donors_by_cell_type": by_type,
            "panels": panels,
            "uncertainty": spec["uncertainty"],
            "synthetic": cfg.get("fixture", False) is True,
            "export_dpi": dpi,
            "width_in": width,
            "height_in": height,
            "visual_inspection": visual_gate.PENDING,
        })
    manifest = {"schema": "figure_manifest/2", "figures": entries,
                "note": "Immutable packaging provenance. n_independent_donors is the smallest donor count behind "
                        "any panel. visual_inspection records the state at packaging; the live visual and release "
                        "state is in HANDOFF.json (scripts/visual_gate.py)."}
    (folder / "figure_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    return manifest


def instruction_snapshot(run, gate, folder):
    """Copy the agent instructions frozen with the approved review round and verify them against its evidence
    manifest. The live repository copies are never read here."""
    stage, rnd = gate["stage"], gate["round"]
    manifest = read(run / "05_review" / f"evidence_manifest_{stage}_r{rnd}.json")
    frozen = {i["path"]: i["sha256"] for i in manifest["files"]
              if i["path"] in ("CLAUDE.md", "learnings.md") or i["path"].startswith("agents/")}
    needed = {"CLAUDE.md", "agents/multiome-analyst.md", "agents/handoff-compiler.md"}
    if not needed <= set(frozen):
        raise ValueError(f"The approved {stage} round froze no {sorted(needed - set(frozen))}; re-run the review "
                         "with the current run_critic.py so agent instructions are captured")
    snapshot = run / "05_review/policy_snapshot" / f"{stage}_r{rnd}"
    for name, digest in sorted(frozen.items()):
        src, dest = snapshot / name, folder / name
        if src.is_symlink() or not src.is_file() or sha256(src) != digest:
            raise ValueError(f"Frozen instruction {name} is missing or differs from the approved evidence manifest")
        dest.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(src, dest)
        if sha256(dest) != digest:
            raise ValueError(f"Packaged copy of {name} differs from the frozen instruction")
    return dict(sorted(frozen.items()))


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
    c.drawImage(str(folder / "figures/chromatin_qc.png"), 42, 202, 510, 459)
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
        n_pages = 3 if cfg["modality"] == "multiome" else 2
        if len(list(renders.glob("*.png"))) != n_pages:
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
        agents = instruction_snapshot(run, gate, folder / "agent_instructions")
        # A new package needs a new inspection: an earlier receipt belongs to another package generation.
        receipt = run / visual_gate.RECEIPT_REL
        if receipt.exists():
            old = visual_gate.read_json(receipt) or {}
            receipt.rename(receipt.with_name("visual_inspection_receipt.superseded_"
                                             f"{old.get('package_generation_id', 'unknown')}.json"))
        pages = run / PAGES_REL
        if pages.exists():
            shutil.rmtree(pages)                       # derived renders of an earlier attempt
        shutil.copytree(renders, pages)
        record = visual_gate.build_package(
            run, folder, gate_record_rel=f"05_review/critic_gate_{gate['stage']}_r{gate['round']}.json",
            fixture=fixture, agent_instructions=agents,
            reports=[{"report_id": "multiome_report", "file": REPORT, "media_type": "pdf",
                      "expected_pages": n_pages, "pages_dir": PAGES_REL}])
        index = {"status": visual_gate.FIXTURE_ONLY if fixture else visual_gate.BLOCKED,
                 "scientific_gate": gate["gate_status"], "gate_a": gate["gate_status"], "fixture": fixture,
                 "render_status": "COMPLETE", "visual_inspection": visual_gate.PENDING,
                 "release_status": visual_gate.BLOCKED,
                 "visual_receipt": {"status": "ABSENT", "receipt_sha256": None, "path": visual_gate.RECEIPT_REL,
                                    "reasons": []},
                 "bundle_sha256": gate["bundle_sha256"],
                 "figure_ids": [item["figure_id"] for item in figure_manifest["figures"]],
                 "package": record, "package_sha256": visual_gate.canonical_sha256(record)}
        (folder / "HANDOFF.json").write_text(json.dumps(index, indent=2) + "\n")
        shutil.copyfile(html, review / html.name)
        folder.rename(dest)
    return index
