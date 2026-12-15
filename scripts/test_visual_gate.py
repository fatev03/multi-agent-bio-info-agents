#!/usr/bin/env python3
"""Regression tests for the visual release gate on a packaged Wave 3A multiome report.

Builds a small consistent run tree, packages it with scripts/multiome_report.py (real figures and a real
pdftoppm render) and checks that:
  a) a live rendered report defaults to release_status BLOCKED_PENDING_VISUAL_REVIEW and never says APPROVED;
  b) text-only critic adapters (agy, mock) cannot satisfy visual_inspection PASS, even in a forged receipt;
  c) a vision receipt bound to the exact rendered PNG hashes unlocks APPROVED;
  d) changing one byte of a rendered page invalidates the receipt and re-blocks release.

Needs numpy, pandas, matplotlib and poppler's pdftoppm. reportlab draws the PDF when installed; otherwise a
matplotlib stand-in writes the same number of pages, so the render and hashing path stays real.

    python3 scripts/test_visual_gate.py          # same as --self-test
"""
from __future__ import annotations

import argparse
import json
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import multiome_report  # noqa: E402
import visual_gate as vg  # noqa: E402

FIGURE_FIELDS = ("figure_id", "source_table", "source_sha256", "plot_script_sha256", "output_sha256",
                 "biological_unit", "n_independent_donors", "uncertainty", "synthetic", "export_dpi",
                 "visual_inspection")


def write(path: Path, obj) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    if isinstance(obj, pd.DataFrame):
        obj.to_csv(path, index=False)
    elif isinstance(obj, (dict, list)):
        path.write_text(json.dumps(obj, indent=2))
    else:
        path.write_text(obj)
    return path


def build_run(run: Path) -> tuple[dict, dict]:
    """A consistent paired multiome run at the point where Gate A has passed and Stage 5 may package."""
    rng = np.random.default_rng(7)
    emp = {"cells": 200, "donors": 6, "peaks": 120, "genes": 80, "source_feature_count": 200,
           "paired_barcodes": 200, "blacklist_peaks": 3}
    flow = {"cells": {"input": 200, "removed": 20, "retained": 180},
            "donors": {"input": 6, "removed": 0, "retained": 6},
            "peaks": {"input": 120, "removed": 10, "retained": 110},
            "genes": {"input": 80, "removed": 5, "retained": 75}}
    info = {"flow": flow, "normalization": "TMM on peak counts.", "skipped": {}, "lsi_excluded": [1],
            "fits": {"T_cell": {"atac": {"eligible": 100, "withheld_empty_stratum": 10, "tested": 90},
                                "rna": {"eligible": 70, "withheld_empty_stratum": 5, "tested": 60}}},
            "wnn": {"mean_rna_weight": 0.52, "mean_atac_weight": 0.48, "collapsed_cells": 3}}
    out, q = run / "04_results", run / "02_qc_and_prep"
    write(q / "qc_empirical.json", emp)
    attrition = write(out / "model_attrition.json", info)
    write(run / "01_download/design_gate.json", {"cell_count": 180, "biological_units": 6, "inputs": {
        "model/model_attrition.json": {"sha256": vg.sha256_file(attrition)}}})
    n = 6000                                                   # dense enough to need the rasterized layer
    lfc = rng.normal(0, 1, n)
    write(out / "differential_accessibility.csv",
          pd.DataFrame({"feature_id": [f"chr1-{i}" for i in range(n)], "log2FoldChange": lfc,
                        "voom_log2FoldChange": lfc + rng.normal(0, .2, n), "padj": rng.uniform(0, 1, n)}))
    write(out / "differential_expression.csv", pd.DataFrame({"feature_id": ["G1"], "log2FoldChange": [0.4]}))
    write(out / "lsi_depth.csv", pd.DataFrame({"component": range(1, 11), "depth_r": rng.uniform(-1, 1, 10),
                                               "retained": [False] + [True] * 9}))
    write(out / "wnn_weights.csv", pd.DataFrame({"RNA.weight": rng.uniform(0, 1, 180)}))
    write(out / "cis_peak_gene_links.csv", pd.DataFrame({"spearman_rho": rng.uniform(-1, 1, 300)}))
    write(out / "claims_table.csv", pd.DataFrame({
        "assay": ["atac", "atac"], "cell_type": ["T_cell", "B_cell"], "feature_id": ["chr1-1", "chr1-2"],
        "n_donors": [6, 6], "log2FoldChange": [1.2, -0.8], "padj": [0.01, 0.03]}))
    write(out / "runtime.json", {"contrast": ["treated", "control"]})
    write(run / "05_review/stage2_proposal.md", "# proposal\n")
    (out / "scripts").mkdir(parents=True)
    shutil.copy2(ROOT / "scripts/multiome_report.py", out / "scripts/multiome_report.py")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(4, 3))
    ax.hist(rng.normal(size=200))
    fig.savefig(q / "chromatin_qc.png", dpi=100)
    plt.close(fig)
    return {"modality": "multiome", "fixture": False}, {"gate_status": "PASS", "bundle_sha256": "ab" * 32}


def stand_in_pdf(run, cfg, info, folder):
    """Used only when reportlab is absent: same page count, built from the exported figures."""
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages
    with PdfPages(folder / multiome_report.REPORT, metadata={"CreationDate": None, "ModDate": None}) as pages:
        for name in ("accessibility", "accessibility", "paired"):
            fig, ax = plt.subplots(figsize=(8.27, 11.69))
            ax.imshow(plt.imread(folder / "figures" / f"{name}.png"))
            ax.set_axis_off()
            pages.savefig(fig)
            plt.close(fig)


def package(run: Path) -> tuple[dict, str]:
    cfg, gate = build_run(run)
    try:
        import reportlab  # noqa: F401
        renderer = "reportlab"
    except ImportError:
        multiome_report.pdf, renderer = stand_in_pdf, "matplotlib stand-in (reportlab not installed)"
    multiome_report.package(run, cfg, gate)
    return json.loads((run / vg.HANDOFF_REL).read_text()), renderer


def cli(run: Path, command: str) -> int:
    return subprocess.run([sys.executable, "-W", "error", str(ROOT / "scripts/visual_gate.py"), command,
                           "--run-dir", str(run)], capture_output=True, text=True).returncode


def test_default_blocked(run: Path, handoff: dict) -> None:
    """a) Scientific PASS + complete render, no receipt: blocked, PENDING, and APPROVED appears nowhere."""
    assert handoff["scientific_gate"] == "PASS" and handoff["render_status"] == "COMPLETE", handoff
    assert handoff["visual_inspection"] == vg.PENDING and handoff["release_status"] == vg.BLOCKED, handoff
    assert handoff["status"] == vg.BLOCKED, handoff
    pages = handoff["rendered_pages"]
    assert len(pages["sha256"]) == 3 and pages["sha256"] == vg.page_hashes(run / pages["dir"])
    package = run / "final_handoff"
    assert "APPROVED" not in (package / "HANDOFF.json").read_text()
    assert all(vg.sha256_file(package / rel) == sha for rel, sha in handoff["artifact_sha256"].items())
    agents = handoff["agent_instructions_sha256"]
    assert ".claude/agents/handoff-compiler.md" in agents and "CLAUDE.md" in agents
    assert all(vg.sha256_file(ROOT / rel) == sha for rel, sha in agents.items())
    manifest = json.loads((package / vg.FIGURE_MANIFEST_REL).read_text())
    assert [f["figure_id"] for f in manifest["figures"]] == ["accessibility", "paired"]
    for fig in manifest["figures"]:
        assert set(FIGURE_FIELDS) <= set(fig), set(FIGURE_FIELDS) - set(fig)
        assert all(vg.sha256_file(run / rel) == sha for rel, sha in fig["source_sha256"].items())
        assert fig["plot_script_sha256"] == vg.sha256_file(run / "04_results/scripts/multiome_report.py")
        assert all(vg.sha256_file(package / rel) == sha for rel, sha in fig["output_sha256"].items())
        assert {Path(rel).suffix for rel in fig["output_sha256"]} == {".png", ".pdf"}
        assert fig["export_dpi"] == 300 and fig["n_independent_donors"] == 6 and fig["synthetic"] is False
        assert fig["visual_inspection"] == vg.PENDING
    assert cli(run, "verify") == 3 and vg.evaluate(run)["release_status"] == vg.BLOCKED
    # A stale receipt never carries into a new package, even for bit-identical pages.
    assert not (run / vg.RECEIPT_REL).exists()


def test_text_only(run: Path) -> None:
    """b) agy and mock report PASS but saw no images: recorded, never counted. Forging the flag does not help."""
    pages = vg.page_hashes(run / "05_review/multiome_pages")
    vg.add_inspections(run, [vg.inspection("gemini", "agy", "metadata_only", pages, "PASS"),
                             vg.inspection("codex", "mock", "metadata_only", pages, "PASS")])
    receipt = json.loads((run / vg.RECEIPT_REL).read_text())
    assert all(not i["can_satisfy_visual_inspection"] and i["verdict"] == vg.TEXT_ONLY
               for i in receipt["inspections"])
    state = vg.apply(run)
    assert state["release_status"] == vg.BLOCKED and state["visual_inspection"] == vg.PENDING, state
    assert state["visual_receipt"]["status"] == "NO_QUALIFYING_INSPECTION"
    # A text-only adapter claiming images mode is still not a vision adapter.
    forged = vg.inspection("gemini", "agy", "images", pages, "PASS")
    forged.update(can_satisfy_visual_inspection=True, images_sha256=pages, verdict="PASS")
    body = {k: v for k, v in receipt.items() if k != "receipt_sha256"}
    body["inspections"] = [forged]
    body["receipt_sha256"] = vg.canonical_sha256(body)
    (run / vg.RECEIPT_REL).write_text(json.dumps(body))
    assert vg.apply(run)["release_status"] == vg.BLOCKED
    try:
        vg.attest(run, "agent", "PASS", "", interactive=False)
    except PermissionError:
        pass
    else:
        raise AssertionError("a non-interactive attestation was accepted")


def test_valid_receipt(run: Path) -> None:
    """c) A vision inspection bound to every page hash releases; one bound to a subset does not."""
    pages = vg.page_hashes(run / "05_review/multiome_pages")
    subset = dict(list(pages.items())[:2])
    vg.add_inspections(run, [vg.inspection("codex", "codex", "images", subset, "PASS")])
    assert vg.apply(run)["release_status"] == vg.BLOCKED
    vg.add_inspections(run, [vg.inspection("codex", "codex", "images", pages, "PASS")])
    state = vg.apply(run)
    assert state["release_status"] == vg.APPROVED and state["visual_inspection"] == vg.PASS, state
    handoff = json.loads((run / vg.HANDOFF_REL).read_text())
    assert handoff["status"] == vg.APPROVED and handoff["visual_receipt"]["status"] == "VALID"
    manifest = json.loads((run / "final_handoff" / vg.FIGURE_MANIFEST_REL).read_text())
    assert all(f["visual_inspection"] == vg.PASS for f in manifest["figures"])
    assert not vg.artifact_drift(run, handoff) and cli(run, "verify") == 0
    # A vision inspector that reports FAIL blocks release even next to a PASS.
    vg.add_inspections(run, [vg.inspection("gemini", "gemini-api", "images", pages, "FAIL", ["page-2 clipped"])])
    assert vg.apply(run)["visual_inspection"] == vg.FAIL
    vg.add_inspections(run, [vg.inspection("gemini", "gemini-api", "images", pages, "PASS")])
    assert vg.apply(run)["release_status"] == vg.APPROVED


def test_one_byte(run: Path) -> None:
    """d) One changed byte in a rendered page invalidates the receipt and re-blocks release."""
    page = sorted((run / "05_review/multiome_pages").glob("*.png"))[0]
    original = page.read_bytes()
    page.write_bytes(original[:-1] + bytes([original[-1] ^ 1]))
    state = vg.apply(run)
    assert state["release_status"] == vg.BLOCKED and state["visual_inspection"] == vg.PENDING, state
    assert state["visual_receipt"]["status"] == "INVALIDATED", state
    handoff = json.loads((run / vg.HANDOFF_REL).read_text())
    assert handoff["release_status"] == vg.BLOCKED and handoff["status"] == vg.BLOCKED
    assert cli(run, "verify") == 3
    page.write_bytes(original)                       # the receipt binds bytes, not file names
    assert vg.apply(run)["release_status"] == vg.APPROVED
    report = run / "final_handoff" / multiome_report.REPORT
    report.write_bytes(report.read_bytes() + b"%")
    assert vg.apply(run)["release_status"] != vg.APPROVED


def self_test() -> int:
    if shutil.which("pdftoppm") is None:
        print("ERROR: pdftoppm (poppler) is required to render report pages", file=sys.stderr)
        return 2
    with tempfile.TemporaryDirectory(prefix="visual_gate_test_") as tmp:
        run = Path(tmp) / "runs" / "2026-12-15_MULTIOME_TEST"
        run.mkdir(parents=True)
        handoff, renderer = package(run)
        for test in (lambda: test_default_blocked(run, handoff), lambda: test_text_only(run),
                     lambda: test_valid_receipt(run), lambda: test_one_byte(run)):
            test()
    print(f"Visual gate regression checks passed (a-d; PDF drawn with {renderer}).")
    return 0


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--self-test", action="store_true", help="run the checks (the default)")
    ap.parse_args()
    sys.exit(self_test())
