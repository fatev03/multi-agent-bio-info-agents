#!/usr/bin/env python3
"""Cross-modality regression tests: every migrated reporter packages through the shared visual release gate.

For sc_report, proteomics_report, geo_report, airway_report, epigenomics_report and integration_report this builds
a small, internally consistent run (archived scripts, frozen policy snapshot, evidence manifest, gate record,
reviewer transcripts and real matplotlib figures), calls the reporter's real package() and checks:
  a) a live package defaults to BLOCKED_PENDING_VISUAL_REVIEW, with an immutable HANDOFF.json["package"], a valid
     figure_manifest.json (real hashes, measured DPI, donor counts from run files) and no release wording;
  b) a fixture package stays FIXTURE_ONLY: even a valid vision PASS never makes it APPROVED;
  c) integration registers both the PDF and the HTML schematic as inspected reports, fails closed on a live run
     with no HTML renderer, and blocks when an HTML page or the HTML source is tampered with;
  d) one changed byte in any rendered PDF or HTML page, or in figure_manifest.json, invalidates approval and stays
     blocked across repeated verify runs;
  e) .claude/hooks/subagent_contract.py accepts a compact DONE handoff for each sealed package (all seven
     modalities, Multiome via test_visual_gate.build_run) and rejects stale pointers and unverified release claims.

No local environment has reportlab, so each reporter's PDF-drawing function is replaced by a stand-in that writes
a real multi-page PDF from the run's figures; packaging, rendering (pdftoppm), hashing and the gate are the real
code paths. HTML is rendered by a deterministic injected renderer (visual_gate.HTML_RENDERER_HOOK).

Run with an interpreter that has jsonschema, numpy, pandas and matplotlib (the stv env), plus poppler:
    python3 scripts/test_all_reporters_visual_gate.py
"""
from __future__ import annotations

import argparse
import contextlib
import json
import os
import shutil
import struct
import sys
import tempfile
import zlib
from pathlib import Path
from unittest import mock

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT / ".claude" / "hooks"))

import matplotlib  # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.backends.backend_pdf import PdfPages  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import visual_gate as vg  # noqa: E402

FIGURE_FIELDS = ("figure_id", "source_table", "source_sha256", "plot_script_sha256", "output_sha256",
                 "biological_unit", "n_independent_donors", "uncertainty", "synthetic", "export_dpi",
                 "visual_inspection")
RNG = np.random.default_rng(11)
REAL_DATA = {"geo", "airway"}          # deposited public counts: synthetic stays False even with mock reviewers


# ------------------------------------------------------------------------------------------------ helpers
def write(run: Path, rel: str, obj) -> Path:
    path = run / rel
    path.parent.mkdir(parents=True, exist_ok=True)
    if isinstance(obj, pd.DataFrame):
        obj.to_csv(path, index=obj.index.name is not None)
    elif isinstance(obj, (dict, list)):
        path.write_text(json.dumps(obj, indent=2))
    elif isinstance(obj, bytes):
        path.write_bytes(obj)
    else:
        path.write_text(obj)
    return path


def plot(path: Path, title: str) -> None:
    """A real 300 DPI matplotlib export (PNG + vector PDF), 7 in wide."""
    path.parent.mkdir(parents=True, exist_ok=True)
    fig, ax = plt.subplots(figsize=(7.0, 2.8), layout="constrained")
    ax.scatter(RNG.normal(size=60), RNG.normal(size=60), s=8)
    ax.set_title(title)
    fig.savefig(path.with_suffix(".png"), dpi=300)
    fig.savefig(path.with_suffix(".pdf"), metadata={"CreationDate": None, "ModDate": None})
    plt.close(fig)


def stand_in_pdf(path: Path, images, pages: int = 2) -> None:
    """Used in place of the reportlab drawing code: a real PDF of `pages` pages built from run figures."""
    images = [Path(p) for p in images if Path(p).is_file()] or [None]
    with PdfPages(path, metadata={"CreationDate": None, "ModDate": None}) as pdf:
        for i in range(pages):
            fig, ax = plt.subplots(figsize=(8.27, 11.69))
            image = images[i % len(images)]
            if image is not None:
                ax.imshow(plt.imread(image))
            ax.set_title(f"{path.stem} page {i + 1}")
            ax.set_axis_off()
            pdf.savefig(fig)
            plt.close(fig)


def png_bytes(payload: bytes, width: int = 64) -> bytes:
    """A deterministic grayscale PNG whose pixels encode payload (stdlib only)."""
    data = (payload * (width * 8 // max(len(payload), 1) + 1))[:width * 8]
    raw = b"".join(b"\0" + data[r * width:(r + 1) * width] for r in range(8))

    def chunk(kind, body):
        return struct.pack(">I", len(body)) + kind + body + struct.pack(">I", zlib.crc32(kind + body) & 0xFFFFFFFF)
    return (b"\x89PNG\r\n\x1a\n" + chunk(b"IHDR", struct.pack(">IIBBBBB", width, 8, 8, 0, 0, 0, 0))
            + chunk(b"IDAT", zlib.compress(raw, 9)) + chunk(b"IEND", b""))


def html_renderer(html: Path, out_dir: Path, viewport) -> dict:
    """Deterministic injected HTML renderer: one page whose pixels derive from the HTML bytes."""
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "page-1.png").write_bytes(png_bytes(vg.sha256_file(html).encode()))
    return {"tool": "test-stub-renderer", "version": "1"}


def freeze_review(run: Path, stage: str, fixture: bool, reviewers=("gemini", "codex")) -> dict:
    """Policy snapshot, evidence manifest over every run file, gate record and reviewer transcripts."""
    snap = run / f"05_review/policy_snapshot/{stage}_r1"
    files = []
    for src, name in [(ROOT / "CLAUDE.md", "CLAUDE.md")] + [
            (p, f"agents/{p.name}") for p in sorted((ROOT / ".claude/agents").glob("*.md"))]:
        (snap / name).parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(src, snap / name)
        files.append({"path": name, "sha256": vg.sha256_file(snap / name), "bytes": src.stat().st_size, "copied": True})
    for path in sorted(run.rglob("*")):
        rel = path.relative_to(run).as_posix()
        if path.is_file() and not rel.startswith(("05_review/", "final_handoff/")):
            files.append({"path": f"run/{rel}", "sha256": vg.sha256_file(path), "bytes": path.stat().st_size,
                          "copied": True})
    write(run, f"05_review/evidence_manifest_{stage}_r1.json", {"files": files})
    bundle = vg.canonical_sha256(files)
    status = "TEST_PASS" if fixture else "PASS"
    gate = {"stage": stage, "round": 1, "fixture": fixture, "gate_status": status, "bundle_sha256": bundle,
            "reviewers": {}, "script_hashes": {}}
    for name in reviewers:
        raw = f"05_review/raw_{name}_{stage}_r1.json"
        write(run, raw, {"reviewer": name, "bundle_sha256": bundle, "verdict": "PASS", "blocking_findings": [],
                         "non_blocking_caveats": [{"caveat": "Small sample.", "file_path": "run/04_results/x"}]})
        gate["reviewers"][name] = {"raw_file": raw, "adapter": "mock" if fixture else "codex",
                                   "effective_status": status}
    for path in sorted((run / "04_results/scripts").glob("*")) + [run / "01_download/download_subset.sh"]:
        if path.is_file():
            gate["script_hashes"][f"run/{path.relative_to(run).as_posix()}"] = vg.sha256_file(path)
    write(run, f"05_review/critic_gate_{stage}_r1.json", gate)
    return gate


def archive(run: Path, *names: str) -> None:
    for name in names:
        target = run / "04_results/scripts" / name
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(ROOT / "scripts" / name, target)


def common(run: Path, accession: str) -> None:
    write(run, "execution_plan.json", {"assay_id": accession, "runner": "test"})
    write(run, "04_results/differential_expression.csv",
          pd.DataFrame({"feature_id": [f"G{i}" for i in range(30)], "baseMean": RNG.uniform(5, 500, 30),
                        "log2FoldChange": RNG.normal(size=30), "lfcSE": RNG.uniform(.1, .5, 30),
                        "pvalue": RNG.uniform(size=30), "padj": RNG.uniform(size=30)}).set_index("feature_id"))
    de = pd.read_csv(run / "04_results/differential_expression.csv", index_col="feature_id")
    write(run, "04_results/claims_table.csv", de.head(6))


# --------------------------------------------------------------------------------------------- reporters
def build_sc(run: Path, fixture: bool):
    import sc_report
    common(run, "SC_TEST")
    donors = [f"d{i}" for i in range(6)]
    cells = pd.DataFrame({"cell_id": [f"c{i}" for i in range(240)], "donor": RNG.choice(donors, 240),
                          "total_counts": RNG.integers(500, 5000, 240), "n_genes_by_counts": RNG.integers(200, 2000, 240),
                          "pct_counts_mt": RNG.uniform(0, 12, 240), "doublet_score": RNG.uniform(0, .4, 240)})
    write(run, "02_qc_and_prep/cell_qc.csv", cells)
    sc_report.plots(run / "02_qc_and_prep", cells)                     # the real plotting code
    write(run, "02_qc_and_prep/counts_pseudobulk.csv", "feature_id,d0\nG0,1\n")
    write(run, "02_qc_and_prep/matrix_registry.json", {"modality": "scrna", "unit_level": "donor", "matrices": [
        {"path": "02_qc_and_prep/counts_pseudobulk.csv", "canonical": True,
         "sha256": vg.sha256_file(run / "02_qc_and_prep/counts_pseudobulk.csv")}]})
    write(run, "02_qc_and_prep/filter_audit.csv", "donor,kept\nd0,True\n")
    write(run, "02_qc_and_prep/obs.csv", cells[["cell_id", "donor"]])
    write(run, "04_results/analysis_summary.json", {"modality": "scrna", "adt": "No ADT.", "caveat": "Synthetic."})
    archive(run, "sc_report.py")
    gate = freeze_review(run, "stage2", fixture)
    cfg = {"accession": "SC_TEST", "modality": "scrna", "question": "Does treatment shift expression?",
           "contrast": {"numerator": "treated", "denominator": "control"}}
    stub = lambda out, cfg_, gate_: stand_in_pdf(out / "QC_Report.pdf", sorted((out / "02_qc_and_prep").glob("*_qc.png")))  # noqa: E731
    with mock.patch.object(sc_report, "report", stub):
        sc_report.package(run, cfg, gate)
    return {"donors": 6, "figures": {"rna_qc", "donor_qc"}}


def build_proteomics(run: Path, fixture: bool):
    import proteomics_report
    common(run, "PXD_TEST")
    write(run, "01_download/raw_intensities.csv", "protein,s1\nP1,10\n")
    write(run, "01_download/samples.csv", "sample_id,unit,condition\ns1,u1,a\n")
    for name in ("zero_audit.csv", "sample_pearson.csv", "pca_scores.csv"):
        write(run, f"02_qc_and_prep/{name}", "id,value\nx,1\n")
    write(run, "02_qc_and_prep/intensities_qced.csv", "protein,s1\nP1,10\n")
    write(run, "02_qc_and_prep/matrix_registry.json", {"matrices": []})
    write(run, "02_qc_and_prep/qc_empirical.json", {"biological_units": 8})
    for name in ("distributions", "similarity"):
        plot(run / f"02_qc_and_prep/plots/{name}", name)
    write(run, "04_results/analysis_summary.json", {"design": "~ condition", "caveat": "Synthetic.",
                                                   "contrast": ["treated", "control"], "estimand_scope": "single study",
                                                   "acquisition_order": "randomized"})
    archive(run, "proteomics_report.py")
    gate = freeze_review(run, "stage2", fixture)
    stub = lambda out, cfg_, gate_: stand_in_pdf(out / "QC_Report.pdf", sorted((out / "02_qc_and_prep/plots").glob("*.png")))  # noqa: E731
    with mock.patch.object(proteomics_report, "report", stub):
        proteomics_report.package(run, {"accession": "PXD_TEST", "question": "Does treatment shift proteins?"}, gate)
    return {"donors": 8, "figures": {"distributions", "similarity"}}


def build_geo(run: Path, fixture: bool):
    import geo_report
    common(run, "GSE_TEST")
    write(run, "01_download/study_config.json", {"accession": "GSE_TEST", "question": "Does treatment shift genes?"})
    for name in ("dist_stats.csv", "zero_audit.csv", "pca_scores.csv"):
        write(run, f"02_qc_and_prep/{name}", "id,value\nx,1\n")
    for name in ("count_qc", "model_qc"):
        plot(run / f"02_qc_and_prep/plots/{name}", name)
    write(run, "04_results/analysis_summary.json", {"samples": 6,
                                                   "biological_units_per_condition": {"treated": 3, "control": 3}})
    archive(run, "geo_report.py")
    gate = freeze_review(run, "stage2", fixture)
    stub = lambda path, run_, cfg_, summary_, notes_: stand_in_pdf(path, sorted((run_ / "02_qc_and_prep/plots").glob("*.png")))  # noqa: E731
    with mock.patch.object(geo_report, "report", stub):
        geo_report.package(run, ROOT, gate)
    return {"donors": 6, "figures": {"count_qc", "model_qc"}}


AIRWAY_FILES = ("01_download/samples.csv", "01_download/R_session.txt", "01_download/source_gse.rda",
                "01_download/salmon_gene_estimates.csv", "01_download/length_scaled_counts.csv",
                "01_download/salmon_gene_tpm.csv", "01_download/mean_effective_length.csv",
                "02_qc_and_prep/counts_qced.csv", "02_qc_and_prep/dist_stats.csv", "02_qc_and_prep/zero_audit.csv",
                "03_confounders/variance_partition.csv", "03_confounders/pca_scores.csv", "04_results/runtime.json",
                "04_results/airway_audit.json", "04_results/fdr_audit.csv", "02_qc_and_prep/exploratory_vst.csv")


def build_airway(run: Path, fixture: bool):
    import airway_report
    import run_critic
    common(run, "GSE52778")
    for rel in AIRWAY_FILES:
        write(run, rel, "id,value\nx,1\n")
    write(run, "01_download/manifest.json", {"geo_preflight": None})
    write(run, "01_download/download_subset.sh", "#!/bin/sh\necho airway\n")
    write(run, "01_download/design_gate.json", {"status": "PASS", "biological_n_donors": 4})
    write(run, "02_qc_and_prep/threshold_gate.json", {"status": "PASS"})
    write(run, "02_qc_and_prep/matrix_registry.json", {"matrices": [{"path": "02_qc_and_prep/counts_qced.csv"}]})
    write(run, "04_results/analysis_summary.json", {"samples": 8})
    for name in ("qc_overview", "donor_pca", "differential_expression"):
        plot(run / f"02_qc_and_prep/plots/{name}", name)
    archive(run, "airway_report.py", "run_airway.py")
    gate = freeze_review(run, "stage2", fixture)
    stub = lambda dest, figures, *rest: stand_in_pdf(dest, sorted(Path(figures).glob("*.png")), pages=3)  # noqa: E731
    with mock.patch.object(airway_report, "make_pdf", stub), mock.patch.object(run_critic, "verify_gate",
                                                                               lambda *a, **k: gate):
        airway_report.package(run, ROOT, fixture=fixture)
    return {"donors": 4, "figures": {"qc_overview", "donor_pca", "differential_expression"}}


def build_epigenomics(run: Path, fixture: bool):
    import epigenomics_report
    common(run, "ATAC_TEST")
    write(run, "01_download/counts.csv", "peak_id,s1\np1,3\n")
    write(run, "01_download/design_gate.json", {"status": "PASS", "biological_units": 6})
    write(run, "02_qc_and_prep/pca_scores.csv", "sample_id,PC1,PC2\ns1,0,0\n")
    for name in ("qc_decision.json", "qc_empirical.json", "matrix_registry.json"):
        write(run, f"02_qc_and_prep/{name}", {"name": name})
    write(run, "02_qc_and_prep/filter_audit.csv", "peak_id,reason\np1,kept\n")
    for name in ("tss_enrichment", "frip", "fragments", "pca"):
        plot(run / f"02_qc_and_prep/{name}", name)
    for name in ("limma_voom.csv", "normalization.csv"):
        write(run, f"04_results/{name}", "id,value\nx,1\n")
    for name in ("runtime.json", "sensitivity_summary.json", "model_attrition.json"):
        write(run, f"04_results/{name}", {"name": name})
    write(run, "04_results/analysis_summary.json", {"biological_units_per_condition": {"a": 2, "b": 3}})
    write(run, "05_review/stage2_proposal.md", "# proposal\n")
    archive(run, "epigenomics_report.py")
    gate = freeze_review(run, "stage2", fixture)

    def stub(run_, folder, cfg_, record_):
        (folder / "figures").mkdir(exist_ok=True)
        plot(folder / "figures/effect_sizes", "effect sizes")
        (folder / "figures/effect_sizes.pdf").unlink()           # the reporter exports only the PNG
        stand_in_pdf(folder / "QC_Report.pdf", sorted((run_ / "02_qc_and_prep").glob("*.png")))
    cfg = {"accession": "ATAC_TEST", "assay": "bulk_atac", "study_question": "Does treatment open chromatin?"}
    with mock.patch.object(epigenomics_report, "report", stub), tempfile.TemporaryDirectory(dir=run) as tmp:
        folder = Path(tmp) / "handoff"
        folder.mkdir()
        epigenomics_report.package(run, folder, cfg, gate)
    return {"donors": 6, "figures": {"tss_enrichment", "frip", "fragments", "pca", "effect_sizes"},
            "per_figure": {"effect_sizes": 5}}


def build_integration(run: Path, fixture: bool, renderer=html_renderer):
    import integration_report
    write(run, "execution_plan.json", {"assay_id": "INT_TEST", "runner": "test"})
    views = {"rna": {"input": 100, "retained": 80}, "prot": {"input": 60, "retained": 50}}
    write(run, "04_results/integration_audit.json", {"views": {}, "findings": []})
    write(run, "04_results/model_attrition.json", {"regime": "A", "views": views, "common": 40,
                                                  "common_unit": "features"})
    write(run, "04_results/analysis_summary.json", {"BH_hits": 3})
    write(run, "04_results/meta_results.csv", "feature_id,log2FoldChange\nG1,0.5\n")
    write(run, "02_harmonization/model_inputs/effects.csv", "feature_id,study,effect,se\nG1,rna,0.5,0.1\n")
    write(run, "04_results/integration_gate.json", {"status": "PASS"})
    for name in ("variance", "leverage", "model"):
        plot(run / f"04_results/{name}", name)
        (run / f"04_results/{name}.pdf").unlink()                 # Stage 3 exports PNG only
    write(run, "05_review/stage3_proposal.md", "# proposal\n")
    archive(run, "integration_report.py")
    gate = freeze_review(run, "stage3", fixture)
    manifest = {"regime": "A", "integration_id": "INT_TEST", "question": "Are effects consistent?",
                "upstream_runs": [{"assay_id": "rna", "modality": "bulk_rnaseq", "run_dir": "runs/p1",
                                   "stage2_bundle_sha256": "a" * 64},
                                  {"assay_id": "prot", "modality": "proteomics", "run_dir": "runs/p2",
                                   "stage2_bundle_sha256": "b" * 64}]}
    lock = {"manifest": manifest, "fixture": fixture, "counts": views, "common": 40}

    def stub(run_, dest, lock_, record_):
        counts = json.loads((run_ / "04_results/model_attrition.json").read_text())
        (dest / "integration_schematic.html").write_text(integration_report.schematic(lock_, counts))
        stand_in_pdf(dest / "Integration_Report.pdf", sorted((run_ / "04_results").glob("*.png")))
    reviewed = {f"run/04_results/{p.name}" for p in (run / "04_results").iterdir()}
    units = {"rna": (6, "runs/p1/01_download/design_gate.json"), "prot": (5, "runs/p2/01_download/design_gate.json")}
    with mock.patch.object(integration_report, "report", stub), mock.patch.object(vg, "HTML_RENDERER_HOOK", renderer), \
            mock.patch.object(vg, "chrome_binary", lambda: None), \
            mock.patch.object(vg, "_playwright_renderer", lambda: None), tempfile.TemporaryDirectory(dir=run) as tmp:
        dest = Path(tmp) / "handoff"
        dest.mkdir()
        integration_report.package(run, dest, lock, gate, reviewed, units)
    return {"donors": 11, "figures": {"variance", "leverage", "model"}}


BUILDERS = {"sc": build_sc, "proteomics": build_proteomics, "geo": build_geo, "airway": build_airway,
            "epigenomics": build_epigenomics, "integration": build_integration}


# ------------------------------------------------------------------------------------------------- checks
def approve(run: Path) -> dict:
    pages = vg.recorded_pages(vg.load_package(run)[1])
    review = vg.save_review(run, "codex", json.dumps({"verdict": "PASS"}))
    vg.add_inspections(run, [vg.inspection("codex", "codex", "images", pages, "PASS", **review)])
    return vg.apply(run)


def check_live(name: str, run: Path, expect: dict) -> None:
    """a) blocked by default, immutable package, valid figure manifest, no release wording."""
    handoff = json.loads((run / vg.HANDOFF_REL).read_text())
    text = (run / vg.HANDOFF_REL).read_text()
    assert handoff["release_status"] == vg.BLOCKED and handoff["visual_inspection"] == vg.PENDING, (name, handoff)
    assert handoff["status"] == vg.BLOCKED and handoff["scientific_gate"] == "PASS", name
    assert "LIVE_REVIEWED" not in text and '"APPROVED"' not in text, name
    assert not (run / "final_handoff/review.json").exists(), name
    record = handoff["package"]
    assert not vg.package_errors(run, record), (name, vg.package_errors(run, record))
    assert not vg.artifact_drift(run, record) and record["reports"], name
    assert all(r["render"]["source_sha256"] == r["sha256"] for r in record["reports"]), name
    assert set(record["agent_instructions_sha256"]) >= {"CLAUDE.md", "agents/handoff-compiler.md"}, name
    manifest = json.loads((run / "final_handoff" / vg.FIGURE_MANIFEST_REL).read_text())
    figures = {f["figure_id"]: f for f in manifest["figures"]}
    assert set(figures) == expect["figures"], (name, set(figures))
    for fid, fig in figures.items():
        assert set(FIGURE_FIELDS) <= set(fig), (name, fid, set(FIGURE_FIELDS) - set(fig))
        assert all(vg.sha256_file(run / rel) == sha for rel, sha in fig["source_sha256"].items()), (name, fid)
        assert vg.sha256_file(run / fig["plot_script"]) == fig["plot_script_sha256"], (name, fid)
        png = next(rel for rel in fig["output_sha256"] if rel.endswith(".png"))
        assert all(vg.sha256_file(run / "final_handoff" / rel) == sha for rel, sha in fig["output_sha256"].items())
        assert fig["export_dpi"] == vg.png_dpi(run / "final_handoff" / png), (name, fid)
        want = expect.get("per_figure", {}).get(fid, expect["donors"])
        assert fig["n_independent_donors"] == want and fig["donor_count_source"], (name, fid, fig)
        assert fig["synthetic"] is False and fig["visual_inspection"] == vg.PENDING, (name, fid)
    assert vg.evaluate(run)["release_status"] == vg.BLOCKED


def check_tamper(name: str, run: Path) -> None:
    """d) one byte in any page or in figure_manifest.json re-blocks release across repeated verify runs."""
    assert approve(run)["release_status"] == vg.APPROVED, name
    record = vg.load_package(run)[1]
    for report in record["reports"]:
        page = run / report["rendered_pages"]["dir"] / sorted(report["rendered_pages"]["sha256"])[-1]
        original = page.read_bytes()
        page.write_bytes(original[:-1] + bytes([original[-1] ^ 1]))
        for _ in range(2):
            assert vg.apply(run)["release_status"] == vg.BLOCKED, (name, report["report_id"])
        page.write_bytes(original)
        assert vg.apply(run)["release_status"] == vg.APPROVED, name
    manifest = run / "final_handoff" / vg.FIGURE_MANIFEST_REL
    original = manifest.read_bytes()
    manifest.write_bytes(original.replace(b'"n_independent_donors": ', b'"n_independent_donors": 9', 1))
    for _ in range(2):
        state = vg.apply(run)
        assert state["release_status"] == "BLOCKED_ARTIFACT_CHANGED", (name, state)
    manifest.write_bytes(original)
    assert vg.apply(run)["release_status"] == vg.APPROVED, name


def check_fixture(name: str, run: Path) -> None:
    """b) a fixture never becomes a live APPROVED, even with a valid vision PASS."""
    handoff = json.loads((run / vg.HANDOFF_REL).read_text())
    assert handoff["status"] == vg.FIXTURE_ONLY and handoff["scientific_gate"] == "TEST_PASS", (name, handoff)
    assert handoff["release_status"] == vg.BLOCKED and handoff["package"]["fixture"] is True, name
    flags = {f["synthetic"] for f in json.loads((run / "final_handoff" / vg.FIGURE_MANIFEST_REL).read_text())["figures"]}
    assert flags == {name not in REAL_DATA}, (name, flags)
    state = approve(run)
    assert state["release_status"] == vg.FIXTURE_ONLY and state["status"] == vg.FIXTURE_ONLY, (name, state)


def check_mixed_gate(tmp: Path) -> None:
    """b) a gate record that mixes fixture and live status never seals: TEST_PASS cannot pose as a live PASS."""
    import sc_report
    for forged in ({"fixture": False, "gate_status": "TEST_PASS"}, {"fixture": True, "gate_status": "PASS"}):
        run = new_run(tmp, f"MIXED_{forged['gate_status']}")
        build_sc(run, True)
        shutil.rmtree(run / "final_handoff")
        gate = dict(json.loads((run / "05_review/critic_gate_stage2_r1.json").read_text()), **forged)
        stub = lambda out, cfg_, gate_: stand_in_pdf(out / "QC_Report.pdf", [])  # noqa: E731
        try:
            with mock.patch.object(sc_report, "report", stub):
                sc_report.package(run, {"accession": "SC_TEST", "modality": "scrna", "question": "q",
                                        "contrast": {"numerator": "t", "denominator": "c"}}, gate)
        except ValueError as exc:
            assert "mixes fixture and live" in str(exc), exc
        else:
            raise AssertionError(f"sealed a package from a mixed gate {forged}")
        assert not (run / "final_handoff").exists()


def check_integration_html(tmp: Path) -> None:
    """c) PDF and HTML are both inspected reports; missing or tampered HTML rendering blocks."""
    run = new_run(tmp, "INTEGRATION_HTML")
    build_integration(run, False)
    record = vg.load_package(run)[1]
    media = {r["report_id"]: r for r in record["reports"]}
    assert set(media) == {"integration_report", "integration_schematic"}, media
    html = media["integration_schematic"]
    assert html["media_type"] == "html" and html["render"]["viewport"] == list(vg.HTML_VIEWPORT)
    assert html["render"]["tool"] == "test-stub-renderer" and not record["unrendered_reports"]
    assert "APPROVED" not in (run / "final_handoff/integration_schematic.html").read_text()
    assert approve(run)["release_status"] == vg.APPROVED
    source = run / "final_handoff/integration_schematic.html"
    original = source.read_bytes()
    source.write_bytes(original.replace(b"retained", b"Retained", 1))
    assert vg.apply(run)["release_status"] == "BLOCKED_ARTIFACT_CHANGED"
    source.write_bytes(original)
    assert vg.apply(run)["release_status"] == vg.APPROVED
    # A live run with no HTML renderer fails closed: nothing is packaged.
    bare = new_run(tmp, "INTEGRATION_NO_RENDERER")
    try:
        build_integration(bare, False, renderer=None)
    except ValueError as exc:
        assert "cannot be visually inspected" in str(exc), exc
    else:
        raise AssertionError("a live HTML report without a renderer was packaged")
    assert not (bare / "final_handoff").exists()
    # A fixture without a renderer records the HTML as unrendered (it can never be released anyway).
    fixture = new_run(tmp, "INTEGRATION_FIXTURE_NO_RENDERER")
    build_integration(fixture, True, renderer=None)
    record = vg.load_package(fixture)[1]
    assert [r["report_id"] for r in record["unrendered_reports"]] == ["integration_schematic"]
    # A live package record cannot smuggle an unrendered report.
    live = json.loads((run / vg.HANDOFF_REL).read_text())["package"]
    assert vg.package_errors(run, dict(live, unrendered_reports=[{"report_id": "x"}]))


def contract(root: Path, run: Path, message) -> tuple[bool, dict | None]:
    """Run the SubagentStop contract in-process for a handoff-compiler DONE on this run."""
    import subagent_contract
    transcript = root / f"transcript_{run.name}.jsonl"
    lines = [{"type": "user", "message": {"role": "user", "content": f"Package runs/{run.name} now"}},
             {"type": "assistant", "message": {"role": "assistant", "content": [{"type": "text", "text": message}]}}]
    transcript.write_text("".join(json.dumps(x) + "\n" for x in lines))
    with mock.patch.dict(os.environ, {"CLAUDE_PROJECT_DIR": str(root)}):
        out = subagent_contract.evaluate({"agent_type": "handoff-compiler", "agent_id": "t", "cwd": str(root),
                                          "agent_transcript_path": str(transcript),
                                          "last_assistant_message": message})
    return bool(out and out.get("decision") == "block"), out


def compact(run: Path, **override) -> str:
    plan = run / "execution_plan.json"
    fields = {"owner": "handoff-compiler", "stage": "stage5",
              "plan_hash": vg.sha256_file(plan) if plan.is_file() else "NONE",
              "artifact_path": f"final_handoff/HANDOFF.json sha256:{vg.sha256_file(run / vg.HANDOFF_REL)}",
              "unresolved_blockers": "none", "next_permitted_action": "orchestrator runs run_critic.py --visual-pages",
              "stop_reason": "package sealed; release BLOCKED_PENDING_VISUAL_REVIEW"}
    fields.update(override)
    return "STATUS: DONE\n" + "\n".join(f"{k}: {v}" for k, v in fields.items())


def check_contract(root: Path, runs: dict) -> None:
    """e) accept a compact DONE for every modality's sealed package; reject stale or unverified claims."""
    for name, run in runs.items():
        blocked, out = contract(root, run, compact(run))
        assert not blocked, (name, out)
        assert "release deferred" in (out or {}).get("systemMessage", ""), (name, out)
        stale = compact(run, artifact_path="final_handoff/HANDOFF.json sha256:" + "0" * 64)
        blocked, out = contract(root, run, stale)
        assert blocked and "stale artifact pointer" in out["reason"], (name, out)
        path = run / vg.HANDOFF_REL
        original = path.read_text()
        path.write_text(original.replace(f'"release_status": "{vg.BLOCKED}"', '"release_status": "APPROVED"', 1))
        blocked, out = contract(root, run, compact(run))
        assert blocked and "visual_gate.py verify" in out["reason"], (name, out)
        path.write_text(original)


def new_run(tmp: Path, name: str) -> Path:
    run = tmp / "runs" / f"2026-12-16_{name}"
    run.mkdir(parents=True)
    return run


def self_test() -> int:
    if shutil.which("pdftoppm") is None or shutil.which("pdfinfo") is None:
        print("ERROR: poppler (pdftoppm, pdfinfo) is required", file=sys.stderr)
        return 2
    with tempfile.TemporaryDirectory(prefix="all_reporters_") as tmp, contextlib.redirect_stdout(sys.stderr):
        tmp = Path(tmp).resolve()
        live = {}
        for name, build in BUILDERS.items():
            run = new_run(tmp, f"{name.upper()}_LIVE")
            expect = build(run, False)
            check_live(name, run, expect)
            live[name] = run
            fixture = new_run(tmp, f"{name.upper()}_FIXTURE")
            build(fixture, True)
            check_fixture(name, fixture)
        # Multiome (Wave 3A) through its own builder, with the same injected HTML renderer.
        import test_visual_gate
        with mock.patch.object(vg, "HTML_RENDERER_HOOK", html_renderer):
            multiome = new_run(tmp, "MULTIOME_LIVE")
            test_visual_gate.package(multiome)
        assert {r["media_type"] for r in vg.load_package(multiome)[1]["reports"]} == {"pdf", "html"}
        live["multiome"] = multiome
        check_contract(tmp, live)
        for name, run in live.items():
            check_tamper(name, run)
        check_integration_html(tmp)
        check_mixed_gate(tmp)
    print(f"All-reporter visual gate checks passed: a-e across {', '.join(BUILDERS)} and multiome.")
    return 0


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--self-test", action="store_true", help="run the checks (the default)")
    ap.parse_args()
    sys.exit(self_test())
