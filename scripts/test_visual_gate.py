#!/usr/bin/env python3
"""Regression tests for the visual release gate on a packaged Wave 3A multiome report.

Builds small consistent run trees (gate record, evidence manifest and frozen policy snapshot included), packages
them with scripts/multiome_report.py (real figures and a real pdftoppm render) and checks:
  a) a live rendered report defaults to BLOCKED_PENDING_VISUAL_REVIEW, with complete figure provenance;
  b) text-only critic adapters (agy, mock) cannot satisfy visual_inspection PASS, even in a forged receipt;
  c) a vision receipt bound to the exact rendered PNG hashes unlocks APPROVED, without touching the manifest;
  d) changing one byte of a rendered page invalidates the receipt and re-blocks release;
  e) Codex exploit 1: after approval, editing n_independent_donors in figure_manifest.json stays
     BLOCKED_ARTIFACT_CHANGED on two consecutive verify runs (no re-baselining);
  f) Codex exploit 2: human PASS + Gemini vision FAIL, then agy + mock, stays BLOCKED_PENDING_VISUAL_REVIEW;
  g) packaging copies the agent instructions frozen at review and refuses a tampered frozen copy.

Needs numpy, pandas, matplotlib and poppler's pdftoppm. reportlab draws the PDF when installed; otherwise a
matplotlib stand-in writes the same number of pages, so the render and hashing path stays real. The HTML schematic
is a second inspected report; a deterministic stand-in renderer (visual_gate.HTML_RENDERER_HOOK) renders it here
because no local machine has headless Chrome or Playwright.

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
RENDERER = "reportlab"


def write(path: Path, obj) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    if isinstance(obj, pd.DataFrame):
        obj.to_csv(path, index=obj.index.name is not None)
    elif isinstance(obj, (dict, list)):
        path.write_text(json.dumps(obj, indent=2))
    else:
        path.write_text(obj)
    return path


def freeze_review(run: Path) -> dict:
    """Gate record + evidence manifest + policy snapshot, as run_critic.py writes them for a live PASS."""
    snap = run / "05_review/policy_snapshot/stage2_r1"
    files = []
    for src, name in [(ROOT / "CLAUDE.md", "CLAUDE.md")] + [
            (p, f"agents/{p.name}") for p in sorted((ROOT / ".claude/agents").glob("*.md"))]:
        (snap / name).parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(src, snap / name)
        files.append({"path": name, "sha256": vg.sha256_file(snap / name), "bytes": src.stat().st_size,
                      "copied": True})
    proposal = run / "05_review/stage2_proposal.md"
    files.append({"path": "proposal/stage2_proposal.md", "sha256": vg.sha256_file(proposal),
                  "bytes": proposal.stat().st_size, "copied": True})
    write(run / "05_review/evidence_manifest_stage2_r1.json", {"files": files})
    gate = {"stage": "stage2", "round": 1, "fixture": False, "gate_status": "PASS",
            "bundle_sha256": vg.canonical_sha256(files)}
    write(run / "05_review/critic_gate_stage2_r1.json", gate)
    return gate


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
            "fits": {"T_cell": {"donors": 6, "atac": {"eligible": 100, "withheld_empty_stratum": 10, "tested": 90},
                                "rna": {"eligible": 70, "withheld_empty_stratum": 5, "tested": 60}},
                     "B_cell": {"donors": 5, "atac": {"eligible": 104, "withheld_empty_stratum": 6, "tested": 80}}},
            "wnn": {"mean_rna_weight": 0.52, "mean_atac_weight": 0.48, "collapsed_cells": 3}}
    out, q = run / "04_results", run / "02_qc_and_prep"
    write(q / "qc_empirical.json", emp)
    cells = pd.DataFrame({"donor": rng.choice([f"d{i}" for i in range(6)], 200),
                          "fragments_in_peaks": rng.integers(500, 5000, 200),
                          "tss_enrichment": rng.uniform(2, 12, 200), "frip": rng.uniform(.1, .7, 200),
                          "nucleosome_signal": rng.uniform(.3, 2.5, 200), "blacklist_fraction": rng.uniform(0, .05, 200)})
    write(q / "cell_qc.csv", cells)
    write(q / "donor_qc.csv", cells.groupby("donor").size().rename("cells").to_frame())
    attrition = write(out / "model_attrition.json", info)
    write(run / "01_download/design_gate.json", {"cell_count": 180, "biological_units": 6, "inputs": {
        "model/model_attrition.json": {"sha256": vg.sha256_file(attrition)}}})
    n = 6000                                                   # dense enough to need the rasterized layer
    lfc = rng.normal(0, 1, n)
    kinds = np.where(np.arange(n) % 2, "T_cell", "B_cell")
    write(out / "differential_accessibility.csv",
          pd.DataFrame({"feature_id": [f"chr1-{i}" for i in range(n)], "cell_type": kinds,
                        "n_donors": np.where(kinds == "T_cell", 6, 5), "log2FoldChange": lfc,
                        "voom_log2FoldChange": lfc + rng.normal(0, .2, n), "padj": rng.uniform(0, 1, n)}))
    write(out / "differential_expression.csv", pd.DataFrame({"feature_id": ["G1"], "log2FoldChange": [0.4]}))
    write(out / "lsi_depth.csv", pd.DataFrame({"component": range(1, 11), "depth_r": rng.uniform(-1, 1, 10),
                                               "retained": [False] + [True] * 9}))
    write(out / "wnn_weights.csv", pd.DataFrame({"RNA.weight": rng.uniform(0, 1, 180)}))
    write(out / "cis_peak_gene_links.csv", pd.DataFrame({"cell_type": "T_cell", "n_donors": 6,
                                                         "spearman_rho": rng.uniform(-1, 1, 300)}))
    write(out / "claims_table.csv", pd.DataFrame({
        "assay": ["atac", "atac"], "cell_type": ["T_cell", "B_cell"], "feature_id": ["chr1-1", "chr1-2"],
        "n_donors": [6, 5], "log2FoldChange": [1.2, -0.8], "padj": [0.01, 0.03]}))
    write(out / "runtime.json", {"contrast": ["treated", "control"]})
    write(run / "05_review/stage2_proposal.md", "# proposal\n")
    (out / "scripts").mkdir(parents=True)
    shutil.copy2(ROOT / "scripts/multiome_report.py", out / "scripts/multiome_report.py")
    return {"modality": "multiome", "fixture": False}, freeze_review(run)


def stand_in_pdf(run, cfg, info, folder):
    """Used only when reportlab is absent: same page count, built from the exported figures."""
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages
    with PdfPages(folder / multiome_report.REPORT, metadata={"CreationDate": None, "ModDate": None}) as pages:
        for name in ("chromatin_qc", "accessibility", "paired"):
            fig, ax = plt.subplots(figsize=(8.27, 11.69))
            ax.imshow(plt.imread(folder / "figures" / f"{name}.png"))
            ax.set_axis_off()
            pages.savefig(fig)
            plt.close(fig)


def html_stub(html: Path, out_dir: Path, viewport) -> dict:
    """Deterministic HTML renderer for tests: one PNG page whose pixels derive from the HTML bytes."""
    import matplotlib.pyplot as plt
    out_dir.mkdir(parents=True, exist_ok=True)
    digest = vg.sha256_file(html)
    fig = plt.figure(figsize=(viewport[0] / 100, viewport[1] / 100))
    fig.text(0.05, 0.5, f"{html.name}\n{digest}", family="monospace")
    fig.savefig(out_dir / "page-1.png", dpi=100, metadata={"Software": None})
    plt.close(fig)
    return {"tool": "test-html-stub", "version": "1"}


def package(run: Path) -> dict:
    global RENDERER
    cfg, gate = build_run(run)
    if vg.HTML_RENDERER_HOOK is None and vg.chrome_binary() is None:
        vg.HTML_RENDERER_HOOK = html_stub
    try:
        import reportlab  # noqa: F401
    except ImportError:
        multiome_report.pdf, RENDERER = stand_in_pdf, "matplotlib stand-in (reportlab not installed)"
    multiome_report.package(run, cfg, gate)
    return json.loads((run / vg.HANDOFF_REL).read_text())


def new_run(tmp: Path, name: str) -> Path:
    run = tmp / "runs" / f"2026-12-15_{name}"
    run.mkdir(parents=True)
    return run


def cli(run: Path, command: str) -> subprocess.CompletedProcess:
    return subprocess.run([sys.executable, "-W", "error", str(ROOT / "scripts/visual_gate.py"), command,
                           "--run-dir", str(run)], capture_output=True, text=True)


def pages_of(run: Path) -> dict:
    return vg.recorded_pages(vg.load_package(run)[1])


def critic(run: Path, name: str, adapter: str, verdict: str, pages=None, findings=(), resolves=()):
    """An adapter inspection with its transcript saved and bound, as run_critic.py --visual-pages records it."""
    mode = "images" if adapter in vg.VISION_ADAPTERS else "metadata_only"
    return vg.inspection(name, adapter, mode, pages_of(run) if pages is None else pages, verdict, findings,
                         resolves=resolves, **vg.save_review(run, name, json.dumps({"verdict": verdict})))


def test_default_blocked(run: Path, handoff: dict) -> None:
    """a) Scientific PASS + complete render, no receipt: blocked, PENDING, complete provenance."""
    assert handoff["scientific_gate"] == "PASS" and handoff["render_status"] == "COMPLETE", handoff
    assert handoff["visual_inspection"] == vg.PENDING and handoff["release_status"] == vg.BLOCKED, handoff
    assert handoff["status"] == vg.BLOCKED and "APPROVED" not in (run / vg.HANDOFF_REL).read_text()
    record = handoff["package"]
    assert not vg.package_errors(run, record) and record["run_id"] == run.name
    reports = {r["report_id"]: r for r in record["reports"]}
    assert set(reports) == {"multiome_report", "multiome_schematic"} and not record["unrendered_reports"], reports
    assert reports["multiome_report"]["expected_pages"] == 3 and reports["multiome_report"]["media_type"] == "pdf"
    html = reports["multiome_schematic"]
    assert html["media_type"] == "html" and html["render"]["viewport"] == list(vg.HTML_VIEWPORT)
    assert html["render"]["source_sha256"] == vg.sha256_file(run / html["path"])
    assert record["bundle_sha256"] == json.loads((run / "05_review/critic_gate_stage2_r1.json").read_text())[
        "bundle_sha256"]
    package = run / "final_handoff"
    assert not vg.artifact_drift(run, record)
    manifest = json.loads((package / vg.FIGURE_MANIFEST_REL).read_text())
    figures = {f["figure_id"]: f for f in manifest["figures"]}
    assert list(figures) == ["chromatin_qc", "accessibility", "paired"]
    for fig in figures.values():
        assert set(FIGURE_FIELDS) <= set(fig), set(FIGURE_FIELDS) - set(fig)
        assert all(vg.sha256_file(run / rel) == sha for rel, sha in fig["source_sha256"].items())
        assert fig["plot_script_sha256"] == vg.sha256_file(run / "04_results/scripts/multiome_report.py")
        assert all(vg.sha256_file(package / rel) == sha for rel, sha in fig["output_sha256"].items())
        assert fig["export_dpi"] == 300 and fig["width_in"] <= 7.2 and fig["synthetic"] is False
        assert fig["visual_inspection"] == vg.PENDING
    # Donor counts never overstate: B_cell was fitted on 5 of the 6 retained donors.
    assert figures["accessibility"]["n_independent_donors"] == 5
    assert figures["accessibility"]["n_independent_donors_by_cell_type"] == {"T_cell": 6, "B_cell": 5}
    assert figures["paired"]["n_independent_donors"] == 6 and figures["chromatin_qc"]["n_independent_donors"] == 6
    assert cli(run, "verify").returncode == 3 and vg.evaluate(run)["release_status"] == vg.BLOCKED


def test_text_only(run: Path) -> None:
    """b) agy and mock report PASS but saw no images: recorded, never counted. Forging does not help."""
    vg.add_inspections(run, [critic(run, "gemini", "agy", "PASS"), critic(run, "codex", "mock", "PASS")])
    receipt_path = run / vg.RECEIPT_REL
    original = receipt_path.read_bytes()
    receipt = json.loads(original)
    assert all(not i["can_satisfy_visual_inspection"] and i["verdict"] == vg.TEXT_ONLY
               for i in receipt["inspections"])
    state = vg.apply(run)
    assert state["release_status"] == vg.BLOCKED and state["visual_receipt"]["status"] == "NO_QUALIFYING_INSPECTION"
    # A text-only adapter claiming images mode is still not a vision adapter, and a back-dated receipt is stale.
    for change in ({"adapter": "agy", "visual_mode": "images", "images_sha256": pages_of(run), "verdict": "PASS",
                    "can_satisfy_visual_inspection": True}, None):
        body = {k: v for k, v in receipt.items() if k != "receipt_sha256"}
        if change:
            body["inspections"] = [dict(body["inspections"][0], **change)]
        else:
            body["inspections"] = [dict(critic(run, "codex", "codex", "PASS"), seq=1, inspection_id="x-1")]
            body["created_utc"] = "2000-01-01T00:00:00+00:00"
        body["receipt_sha256"] = vg.canonical_sha256(body)
        receipt_path.write_text(json.dumps(body))
        state = vg.evaluate(run)
        assert state["release_status"] == vg.BLOCKED, (change, state)
    assert state["visual_receipt"]["status"] == "INVALIDATED" and "stale" in str(state["visual_receipt"]["reasons"])
    receipt_path.write_bytes(original)
    try:
        vg.attest(run, "agent", "PASS", "", interactive=False)
    except PermissionError:
        pass
    else:
        raise AssertionError("a non-interactive attestation was accepted")


def test_valid_receipt(run: Path) -> None:
    """c) A vision inspection bound to every page releases; a subset does not; FAILs need an explicit resolution."""
    manifest_bytes = (run / "final_handoff" / vg.FIGURE_MANIFEST_REL).read_bytes()
    pages = pages_of(run)
    vg.add_inspections(run, [critic(run, "codex", "codex", "PASS", dict(list(pages.items())[:2]))])
    assert vg.apply(run)["release_status"] == vg.BLOCKED
    vg.add_inspections(run, [critic(run, "codex", "codex", "PASS")])
    state = vg.apply(run)
    assert state["release_status"] == vg.APPROVED and state["visual_inspection"] == vg.PASS, state
    handoff = json.loads((run / vg.HANDOFF_REL).read_text())
    assert handoff["status"] == vg.APPROVED and handoff["visual_receipt"]["status"] == "VALID"
    assert (run / "final_handoff" / vg.FIGURE_MANIFEST_REL).read_bytes() == manifest_bytes, "manifest rewritten"
    assert cli(run, "verify").returncode == 0 and cli(run, "status").returncode == 0
    vg.add_inspections(run, [critic(run, "gemini", "gemini-api", "FAIL", findings=["page 2 legend clipped"])])
    assert vg.apply(run)["visual_inspection"] == vg.FAIL
    vg.add_inspections(run, [critic(run, "codex", "codex", "PASS")])           # does not name the failure
    assert vg.apply(run)["release_status"] == vg.BLOCKED
    fail_id = next(e["inspection_id"] for e in json.loads((run / vg.RECEIPT_REL).read_text())["inspections"]
                   if e["verdict"] == "FAIL")
    vg.add_inspections(run, [critic(run, "gemini", "gemini-api", "PASS", resolves=[fail_id])])
    assert vg.apply(run)["release_status"] == vg.APPROVED
    history = json.loads((run / vg.RECEIPT_REL).read_text())["inspections"]
    assert [e["seq"] for e in history] == list(range(1, 8)), "inspection history was not append-only"


def test_one_byte(run: Path) -> None:
    """d) One changed byte in a rendered page invalidates the receipt and re-blocks release."""
    page = sorted((run / multiome_report.PAGES_REL).glob("*.png"))[0]
    original = page.read_bytes()
    page.write_bytes(original[:-1] + bytes([original[-1] ^ 1]))
    state = vg.apply(run)
    assert state["release_status"] == vg.BLOCKED and state["visual_receipt"]["status"] == "INVALIDATED", state
    assert json.loads((run / vg.HANDOFF_REL).read_text())["status"] == vg.BLOCKED
    assert cli(run, "verify").returncode == 3
    page.write_bytes(original)                       # the receipt binds bytes, not file names
    assert vg.apply(run)["release_status"] == vg.APPROVED
    report = run / "final_handoff" / multiome_report.REPORT
    saved = report.read_bytes()
    report.write_bytes(saved + b"%")
    assert vg.apply(run)["release_status"] == "BLOCKED_ARTIFACT_CHANGED"
    report.write_bytes(saved)
    assert vg.apply(run)["release_status"] == vg.APPROVED


def test_manifest_rebaseline(run: Path) -> None:
    """e) Codex exploit 1: edit the approved figure manifest, then verify twice with nothing else changed."""
    path = run / "final_handoff" / vg.FIGURE_MANIFEST_REL
    manifest = json.loads(path.read_text())
    manifest["figures"][1]["n_independent_donors"] = 60
    path.write_text(json.dumps(manifest, indent=2) + "\n")
    edited = path.read_bytes()
    status = cli(run, "status")
    assert status.returncode == 3 and "STALE" in status.stdout, status.stdout
    for attempt in (1, 2):
        result = cli(run, "verify")
        state = json.loads((run / vg.HANDOFF_REL).read_text())
        assert result.returncode == 3 and state["release_status"] == "BLOCKED_ARTIFACT_CHANGED", (attempt, state)
        assert path.read_bytes() == edited, "verify rewrote the figure manifest"
    assert vg.load_package(run)[1]["figure_manifest_sha256"] != vg.sha256_file(path)


def test_fail_not_masked(run: Path) -> None:
    """f) Codex exploit 2: human PASS + Gemini vision FAIL, then a text-only agy + mock run."""
    pages = pages_of(run)
    digest = vg.canonical_sha256(pages)
    vg.attest(run, "Dr Reviewer", "PASS", "all pages legible", ask=lambda _: digest[:8], interactive=True)
    vg.add_inspections(run, [critic(run, "gemini", "gemini-api", "FAIL", findings=["page 3 axis label clipped"])])
    vg.add_inspections(run, [critic(run, "gemini", "agy", "PASS"), critic(run, "codex", "mock", "PASS")])
    state = vg.apply(run)
    assert state["release_status"] == vg.BLOCKED and state["visual_inspection"] == vg.FAIL, state
    assert cli(run, "verify").returncode == 3
    # A later interactive human attestation sees the failure and resolves it explicitly.
    vg.attest(run, "Dr Reviewer", "PASS", "label fits after recheck", ask=lambda _: digest[:8], interactive=True)
    assert vg.apply(run)["release_status"] == vg.APPROVED
    assert len(json.loads((run / vg.RECEIPT_REL).read_text())["inspections"]) == 5


def test_frozen_instructions(tmp: Path) -> None:
    """g) Packaged agent instructions are the review-frozen copies, verified against the evidence manifest."""
    run = new_run(tmp, "TAMPERED_SNAPSHOT")
    cfg, gate = build_run(run)
    frozen = run / "05_review/policy_snapshot/stage2_r1/agents/handoff-compiler.md"
    frozen.write_text(frozen.read_text() + "\nedited after review\n")
    try:
        multiome_report.package(run, cfg, gate)
    except ValueError as exc:
        assert "Frozen instruction" in str(exc), exc
    else:
        raise AssertionError("packaging accepted a tampered frozen instruction")
    assert not (run / "final_handoff").exists()


def self_test() -> int:
    if shutil.which("pdftoppm") is None:
        print("ERROR: pdftoppm (poppler) is required to render report pages", file=sys.stderr)
        return 2
    with tempfile.TemporaryDirectory(prefix="visual_gate_test_") as tmp:
        tmp = Path(tmp)
        run = new_run(tmp, "MULTIOME_TEST")
        handoff = package(run)
        frozen = {f"agents/{p.name}" for p in (ROOT / ".claude/agents").glob("*.md")} | {"CLAUDE.md"}
        assert set(handoff["package"]["agent_instructions_sha256"]) == frozen
        test_default_blocked(run, handoff)
        test_text_only(run)
        test_valid_receipt(run)
        test_one_byte(run)
        test_manifest_rebaseline(run)
        second = new_run(tmp, "MULTIOME_FAIL")
        package(second)
        test_fail_not_masked(second)
        test_frozen_instructions(tmp)
    print(f"Visual gate regression checks passed (a-g; PDF drawn with {RENDERER}).")
    return 0


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--self-test", action="store_true", help="run the checks (the default)")
    ap.parse_args()
    sys.exit(self_test())
