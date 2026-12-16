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
  g) packaging copies the agent instructions frozen at review and refuses a tampered frozen copy;
  h) Codex P0-1: approve, then change the figure manifest AND the package record while keeping
     package_generation_id: agy, mock, vision and human inspections all stay blocked, permanently;
  i) Codex P0-2: truncated or malformed history blocks and can never be extended, a shortened history is
     detected, and concurrent PASS + FAIL writers never lose the FAIL, in every ordering;
  j) Codex P0-3: receipt entries are re-derived from their transcripts or attestation records; {} or a bare
     {"verdict": "PASS"} transcript, a forged revision or an attestation without its terminal record never counts;
  k) Codex P0-4: deleting or editing reviewed scientific evidence after visual approval blocks release;
  l) Codex P1-1: a PDF edited while it is rasterized, or a page that does not decode, fails rendering.

Needs numpy, pandas, matplotlib and poppler's pdftoppm. reportlab draws the PDF when installed; otherwise a
matplotlib stand-in writes the same number of pages, so the render and hashing path stays real. The HTML schematic
is a second inspected report, rendered through the real headless-Chrome path against a stub browser binary
(install_stub_chrome, via VISUAL_GATE_CHROME), because a live package never accepts the in-process test hook.

    python3 scripts/test_visual_gate.py          # same as --self-test
"""
from __future__ import annotations

import argparse
import json
import os
import shutil
import subprocess
import sys
import tempfile
import time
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
    """Gate record + evidence manifest + policy snapshot, as run_critic.py writes them for a live PASS. The record
    passes gate_verify.verify_gate: two passing reviewers, Tier A reports and evidence bound by bytes."""
    snap = run / "05_review/policy_snapshot/stage2_r1"
    files = []
    for rel in ("01_download/design_gate.json", "02_qc_and_prep/threshold_gate.json",
                "04_results/model_attrition.json", "04_results/claims_table.csv"):
        files.append({"path": f"run/{rel}", "sha256": vg.sha256_file(run / rel), "bytes": 1, "copied": True})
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
            "bundle_sha256": vg.canonical_sha256(files),
            "reviewers": {n: {"adapter": "codex", "effective_status": "PASS"} for n in ("gemini", "codex")}}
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
    write(out / "model_attrition.json", info)
    write(run / "01_download/counts.h5ad", "counts placeholder\n")
    write(run / "01_download/obs.csv", "cell_id,donor\nc1,d0\n")
    write(q / "qc_thresholds.json", {"min_fragments": 500})
    vg.tier_a_report(run, "01_download/design_gate.json", "design",
                     {"counts": "01_download/counts.h5ad", "metadata": "01_download/obs.csv",
                      "model/model_attrition.json": "04_results/model_attrition.json"},
                     contrast_estimable=True, cell_count=180, biological_units=6)
    vg.tier_a_report(run, "02_qc_and_prep/threshold_gate.json", "thresholds",
                     {"thresholds": "02_qc_and_prep/qc_thresholds.json"})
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


STUB_CHROME = r'''#!{python}
"""Test double for headless Chrome (standard library only): --version, or --print-to-pdf=<file> <file URI>.
Writes a one-page PDF whose text is the SHA-256 of the HTML, so the real chrome renderer path, pdftoppm
rasterization and every hash check run unchanged."""
import hashlib, sys, urllib.parse
args = sys.argv[1:]
if "--version" in args:
    print("StubChromium 120.0 (test double)")
    sys.exit(0)
target = next(a.split("=", 1)[1] for a in args if a.startswith("--print-to-pdf="))
source = urllib.parse.unquote(urllib.parse.urlparse(args[-1]).path)
text = hashlib.sha256(open(source, "rb").read()).hexdigest()
stream = f"BT /F1 9 Tf 10 100 Td ({{text}}) Tj ET".encode()
objs = [b"<< /Type /Catalog /Pages 2 0 R >>", b"<< /Type /Pages /Kids [3 0 R] /Count 1 >>",
        b"<< /Type /Page /Parent 2 0 R /MediaBox [0 0 420 200] /Contents 4 0 R "
        b"/Resources << /Font << /F1 5 0 R >> >> >>",
        b"<< /Length %d >>\nstream\n" % len(stream) + stream + b"\nendstream",
        b"<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica >>"]
out, offsets = b"%PDF-1.4\n", []
for i, obj in enumerate(objs, 1):
    offsets.append(len(out))
    out += b"%d 0 obj\n" % i + obj + b"\nendobj\n"
xref = len(out)
out += b"xref\n0 %d\n0000000000 65535 f \n" % (len(objs) + 1) + b"".join(b"%010d 00000 n \n" % o for o in offsets)
out += b"trailer\n<< /Size %d /Root 1 0 R >>\nstartxref\n%d\n%%%%EOF\n" % (len(objs) + 1, xref)
open(target, "wb").write(out)
'''


def install_stub_chrome(folder: Path) -> Path:
    """Point VISUAL_GATE_CHROME at the stub browser: live packages need a real renderer binary (the in-process
    HTML_RENDERER_HOOK is fixture-only), and tests must not depend on a browser being installed."""
    path = folder / "stub-chrome"
    path.write_text(STUB_CHROME.format(python=sys.executable))
    path.chmod(0o755)
    os.environ["VISUAL_GATE_CHROME"] = str(path)
    return path


def package(run: Path) -> dict:
    global RENDERER
    cfg, gate = build_run(run)
    if not os.environ.get("VISUAL_GATE_CHROME"):
        install_stub_chrome(run.parent)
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


def critic(run: Path, name: str, adapter: str, verdict: str, pages=None, findings=(), resolve_open=True):
    """An adapter inspection from a structured transcript, built exactly as run_critic.py --visual-pages records
    it. resolve_open=False models a reviewer that ignores (does not address) the open failures."""
    pages = pages_of(run) if pages is None else pages
    if adapter not in vg.VISION_ADAPTERS:
        return vg.adapter_inspection(run, name, adapter, "metadata_only", {}, json.dumps({"verdict": verdict}))
    entries, errors = vg.receipt_entries(run)
    assert not errors, errors
    open_ids = [f["inspection_id"] for f in vg.unresolved_failures(entries, pages)[1]] if resolve_open else []
    first = sorted(pages)[0]
    raw = vg.review_text(pages, verdict, open_ids, {first: list(findings)} if findings else None)
    return vg.adapter_inspection(run, name, adapter, "images", pages, raw, open_ids)


def entries_of(run: Path) -> list[dict]:
    entries, errors = vg.receipt_entries(run)
    assert not errors, errors
    return entries


def forge_revision(run: Path, entry: dict) -> Path:
    """Append a revision with correct hashes and bindings, as an attacker with file access could: verify must
    still refuse it by re-deriving the entry from its transcript."""
    package = vg.load_package(run)[1]
    folder = run / vg.receipt_dir_rel(package)
    seq = len(sorted(folder.glob("rev_*.json")))
    head = json.loads((folder / f"rev_{seq - 1:04d}.json").read_text())["revision_sha256"]
    entry = dict(entry, seq=seq, inspection_id=f"{package['package_generation_id'][:12]}-{seq}")
    body = {"schema": vg.REVISION_SCHEMA, "kind": "inspection", "seq": seq, "previous_revision_sha256": head,
            "binding": vg.package_bindings(package), "inspection": entry, "written_utc": vg.now_utc()}
    body["revision_sha256"] = vg.canonical_sha256(body)
    path = folder / f"rev_{seq:04d}.json"
    path.write_text(json.dumps(body))
    return path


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
    entries = entries_of(run)
    assert all(not i["can_satisfy_visual_inspection"] and i["verdict"] == vg.TEXT_ONLY for i in entries)
    state = vg.apply(run)
    assert state["release_status"] == vg.BLOCKED and state["visual_receipt"]["status"] == "NO_QUALIFYING_INSPECTION"
    # A text-only adapter claiming images mode, or a back-dated vision entry, in a correctly hashed revision.
    pages = pages_of(run)
    claimed = dict(entries[0], adapter="agy", visual_mode="images", images_sha256=pages, verdict="PASS",
                   can_satisfy_visual_inspection=True, **vg.save_review(run, "gemini", vg.review_text(pages)))
    backdated = dict(critic(run, "codex", "codex", "PASS"), inspected_at_utc="2000-01-01T00:00:00+00:00")
    for forged, why in ((claimed, "can_satisfy"), (backdated, "stale")):
        path = forge_revision(run, forged)
        state = vg.evaluate(run)
        assert state["release_status"] == vg.BLOCKED and state["visual_receipt"]["status"] == "TAMPERED", state
        assert why in str(state["visual_receipt"]["reasons"]), (why, state["visual_receipt"]["reasons"])
        path.unlink()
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
    vg.add_inspections(run, [critic(run, "codex", "codex", "PASS", resolve_open=False)])   # ignores the failure
    assert vg.apply(run)["release_status"] == vg.BLOCKED
    vg.add_inspections(run, [critic(run, "gemini", "gemini-api", "PASS")])               # resolves it explicitly
    assert vg.apply(run)["release_status"] == vg.APPROVED
    history = entries_of(run)
    assert [e["seq"] for e in history] == list(range(1, 8)), "inspection history was not append-only"
    fail_id = next(e["inspection_id"] for e in history if e["verdict"] == "FAIL")
    assert history[-1]["resolves"] == [fail_id] and history[-2]["resolves"] == []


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
    assert len(entries_of(run)) == 5
    # The attestation is a structured record re-verified at every check; a forged one never counts.
    human = next(e for e in entries_of(run) if e["adapter"] == vg.HUMAN)
    record = json.loads((run / human["source_review"]).read_text())
    assert record["schema"] == vg.ATTESTATION_SCHEMA and record["reviewed_pages"] == pages
    assert record["tty"]["interactive"] is True and record["package_sha256"] == vg.canonical_sha256(
        vg.load_package(run)[1])
    forged = dict(record, tty={"stdin_isatty": False})
    saved = vg._save_transcript(run, "human_attestation", "mallory", json.dumps(forged))
    path = forge_revision(run, dict(human, inspector="mallory", resolves=[], open_failures_at_review=[], **saved))
    state = vg.evaluate(run)
    assert state["visual_receipt"]["status"] == "TAMPERED" and "terminal record" in str(
        state["visual_receipt"]["reasons"]), state
    path.unlink()
    assert vg.apply(run)["release_status"] == vg.APPROVED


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


def approved_run(tmp: Path, name: str) -> Path:
    run = new_run(tmp, name)
    package(run)
    vg.add_inspections(run, [critic(run, "codex", "codex", "PASS")])
    assert vg.apply(run)["release_status"] == vg.APPROVED
    return run


def test_same_generation_drift(tmp: Path) -> None:
    """h) Codex P0-1 exploit: after approval, edit the figure manifest and rewrite the package record to match it,
    keeping package_generation_id. Every later inspection is refused and release stays blocked, permanently."""
    run = approved_run(tmp, "DRIFT")
    handoff_path, manifest_path = run / vg.HANDOFF_REL, run / "final_handoff" / vg.FIGURE_MANIFEST_REL
    originals = handoff_path.read_bytes(), manifest_path.read_bytes()
    manifest = json.loads(originals[1])
    manifest["figures"][0]["n_independent_donors"] = 60
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n")
    handoff = json.loads(originals[0])
    record = handoff["package"]
    digest = vg.sha256_file(manifest_path)
    record["figure_manifest_sha256"] = digest
    record["artifact_sha256"][vg.FIGURE_MANIFEST_REL] = digest
    handoff["package_sha256"] = vg.canonical_sha256(record)
    handoff_path.write_text(json.dumps(handoff, indent=2) + "\n")
    assert not vg.package_errors(run, record) and not vg.artifact_drift(run, record), "exploit setup is inconsistent"
    assert vg.evaluate(run)["release_status"] == vg.BLOCKED
    pages = pages_of(run)
    for attempt in ("agy", "mock", "codex", "gemini-api"):
        mode = "images" if attempt in vg.VISION_ADAPTERS else "metadata_only"
        raw = vg.review_text(pages) if mode == "images" else "{}"
        entry = vg.adapter_inspection(run, attempt.split("-")[0], attempt, mode, pages if mode == "images" else {},
                                      raw, [])
        try:
            vg.add_inspections(run, [entry])
        except ValueError as exc:
            assert "drift" in str(exc) or "cannot be extended" in str(exc), exc
        else:
            raise AssertionError(f"{attempt} inspection was appended to a drifted package")
        assert vg.apply(run)["release_status"] != vg.APPROVED
        assert cli(run, "verify").returncode == 3
    try:
        vg.attest(run, "Dr Reviewer", "PASS", "", ask=lambda _: vg.canonical_sha256(pages)[:8], interactive=True)
    except ValueError:
        pass
    else:
        raise AssertionError("a human attestation was appended to a drifted package")
    assert (run / vg.receipt_dir_rel(record) / vg.DRIFT_MARKER).is_file()
    # Putting the original bytes back does not reopen the generation: re-package and inspect again.
    handoff_path.write_bytes(originals[0])
    manifest_path.write_bytes(originals[1])
    state = vg.apply(run)
    assert state["release_status"] == vg.BLOCKED and "drift" in str(state["visual_receipt"]["reasons"]), state


def concurrent_add(run: Path, entries: list[dict], start_at: float) -> list[subprocess.Popen]:
    """Start one process per entry; each waits for start_at, then appends its entry under the receipts lock."""
    code = ("import json, sys, time; sys.path.insert(0, %r); import visual_gate as vg; "
            "run, entry, start = sys.argv[1], json.load(open(sys.argv[2])), float(sys.argv[3]); "
            "time.sleep(max(0.0, start - time.time())); vg.add_inspections(vg.Path(run), [entry])"
            % str(ROOT / "scripts"))
    procs = []
    for i, entry in enumerate(entries):
        path = run.parent / f"{run.name}_entry_{i}_{time.time_ns()}.json"
        path.write_text(json.dumps(entry))
        procs.append(subprocess.Popen([sys.executable, "-W", "error", "-c", code, str(run), str(path),
                                       str(start_at)]))
    return procs


def test_history_integrity(tmp: Path) -> None:
    """i) Codex P0-2: corrupt or shortened history blocks; concurrent writers never lose an open FAIL."""
    run = approved_run(tmp, "MALFORMED")
    package_record = vg.load_package(run)[1]
    head = run / vg.receipt_dir_rel(package_record) / "rev_0001.json"
    good = head.read_bytes()
    late_pass = critic(run, "codex", "codex", "PASS")
    for broken in (good[: len(good) // 2], b"{not json", good.replace(b'"seq": 1', b'"seq": 1, "seq": 1', 1)):
        head.write_bytes(broken)
        state = vg.evaluate(run)
        assert state["release_status"] == vg.BLOCKED and state["visual_receipt"]["status"] == "TAMPERED", state
        try:
            vg.add_inspections(run, [late_pass])
        except ValueError as exc:
            assert "cannot be extended" in str(exc), exc
        else:
            raise AssertionError("a new PASS was appended after malformed history")
        assert vg.evaluate(run)["release_status"] == vg.BLOCKED
    head.write_bytes(good)
    assert vg.apply(run)["release_status"] == vg.APPROVED
    # A FAIL recorded after approval cannot be hidden by deleting the newest revision.
    vg.add_inspections(run, [critic(run, "gemini", "gemini-api", "FAIL", findings=["legend clipped"])])
    assert vg.apply(run)["visual_inspection"] == vg.FAIL
    newest = run / vg.receipt_dir_rel(package_record) / "rev_0002.json"
    saved = newest.read_bytes()
    newest.unlink()
    state = vg.evaluate(run)
    assert state["release_status"] == vg.BLOCKED and "shortened" in str(state["visual_receipt"]["reasons"]), state
    newest.write_bytes(saved)
    # Reordered revisions (each individually well-formed) break the chain.
    first = run / vg.receipt_dir_rel(package_record) / "rev_0001.json"
    one, two = first.read_bytes(), newest.read_bytes()
    first.write_bytes(two)
    newest.write_bytes(one)
    state = vg.evaluate(run)
    assert state["release_status"] == vg.BLOCKED and state["visual_receipt"]["status"] == "TAMPERED", state
    first.write_bytes(one)
    newest.write_bytes(two)
    assert vg.apply(run)["visual_inspection"] == vg.FAIL
    # A well-formed, correctly bound revision whose previous_revision_sha256 does not link to the head.
    spliced = forge_revision(run, critic(run, "codex", "codex", "PASS"))
    body = json.loads(spliced.read_text())
    body["previous_revision_sha256"] = "0" * 64
    body["revision_sha256"] = vg.canonical_sha256({k: v for k, v in body.items() if k != "revision_sha256"})
    spliced.write_text(json.dumps(body))
    state = vg.evaluate(run)
    assert state["release_status"] == vg.BLOCKED and "hash chain" in str(state["visual_receipt"]["reasons"]), state
    spliced.unlink()
    assert vg.apply(run)["visual_inspection"] == vg.FAIL
    # Concurrent writers: a PASS prepared before a concurrent FAIL never clears it, whatever the ordering.
    for ordering in ("race", "race", "race", "pass_first", "fail_first"):
        race = approved_run(tmp, f"RACE_{ordering.upper()}_{time.time_ns()}")
        pass_entry = critic(race, "codex", "codex", "PASS")
        fail_entry = critic(race, "gemini", "gemini-api", "FAIL", findings=["axis label clipped"])
        if ordering == "race":
            procs = concurrent_add(race, [pass_entry, fail_entry], time.time() + 0.5)
            assert all(p.wait(timeout=120) == 0 for p in procs)
        else:
            first, second = (pass_entry, fail_entry) if ordering == "pass_first" else (fail_entry, pass_entry)
            vg.add_inspections(race, [first])
            vg.add_inspections(race, [second])
        history = entries_of(race)
        assert len(history) == 3 and {e["verdict"] for e in history[1:]} == {vg.PASS, vg.FAIL}, history
        state = vg.apply(race)
        assert state["visual_inspection"] == vg.FAIL and state["release_status"] == vg.BLOCKED, (ordering, state)
    # A PASS that resolves an earlier FAIL, racing a new FAIL: the new FAIL stays open.
    race = approved_run(tmp, "RACE_RESOLVE")
    vg.add_inspections(race, [critic(race, "gemini", "gemini-api", "FAIL", findings=["first issue"])])
    resolving = critic(race, "codex", "codex", "PASS")
    second_fail = critic(race, "gemini", "gemini-api", "FAIL", findings=["second issue"])
    procs = concurrent_add(race, [resolving, second_fail], time.time() + 0.5)
    assert all(p.wait(timeout=120) == 0 for p in procs)
    history = entries_of(race)
    second_id = next(e["inspection_id"] for e in history if e["findings"] and "second issue" in e["findings"][0])
    state = vg.apply(race)
    assert state["visual_inspection"] == vg.FAIL and state["release_status"] == vg.BLOCKED, state
    assert second_id in str(state["visual_receipt"]["reasons"]) and len(history) == 4, state


def test_transcripts_reparsed(tmp: Path) -> None:
    """j) Entries must be re-derivable from their transcripts: bare or empty transcripts never count."""
    run = new_run(tmp, "TRANSCRIPTS")
    package(run)
    pages = pages_of(run)
    for text in ("{}", json.dumps({"verdict": "PASS"})):
        forged = vg.inspection("codex", "codex", "images", pages, "PASS", **vg.save_review(run, "codex", text))
        try:
            vg.add_inspections(run, [forged])
        except ValueError as exc:
            assert "re-parsed transcript" in str(exc), exc
        else:
            raise AssertionError(f"transcript {text} was accepted")
        path = forge_revision(run, forged)
        state = vg.evaluate(run)
        assert state["release_status"] == vg.BLOCKED and state["visual_receipt"]["status"] == "TAMPERED", state
        path.unlink()
    # A transcript reused by two entries, or stored outside the canonical folder, is refused.
    good = critic(run, "codex", "codex", "PASS")
    vg.add_inspections(run, [good])
    reused = dict(good)
    path = forge_revision(run, reused)
    assert "reused" in str(vg.evaluate(run)["visual_receipt"]["reasons"])
    path.unlink()
    outside = dict(good, source_review="05_review/raw_visual_codex.json")
    path = forge_revision(run, outside)
    assert "canonical" in str(vg.evaluate(run)["visual_receipt"]["reasons"])
    path.unlink()
    assert vg.apply(run)["release_status"] == vg.APPROVED
    # The verdict matches but resolves or findings were edited: a PASS that did not address a FAIL cannot be
    # rewritten to resolve it, and a FAIL's findings cannot be dropped.
    vg.add_inspections(run, [critic(run, "gemini", "gemini-api", "FAIL", findings=["legend clipped"])])
    fail = entries_of(run)[-1]
    ignoring = critic(run, "codex", "codex", "PASS", resolve_open=False)
    for forged in (dict(ignoring, resolves=[fail["inspection_id"]]),
                   dict(critic(run, "gemini", "gemini-api", "FAIL", findings=["axis clipped"]), findings=[])):
        try:
            vg.add_inspections(run, [forged])
        except ValueError as exc:
            assert "re-parsed transcript" in str(exc), exc
        else:
            raise AssertionError("an entry that differs from its transcript was appended")
        path = forge_revision(run, forged)
        state = vg.evaluate(run)
        assert state["visual_receipt"]["status"] == "TAMPERED" and "re-parsed transcript" in str(
            state["visual_receipt"]["reasons"]), state
        path.unlink()
    assert vg.apply(run)["visual_inspection"] == vg.FAIL


def test_scientific_reverified(tmp: Path) -> None:
    """k) Codex P0-4: reviewed scientific evidence is re-verified at visual release."""
    run = approved_run(tmp, "SCIENCE")
    for rel, action in (("05_review/stage2_proposal.md", "delete"), ("04_results/claims_table.csv", "edit"),
                        ("02_qc_and_prep/threshold_gate.json", "edit")):
        path = run / rel
        saved = path.read_bytes()
        path.unlink() if action == "delete" else path.write_bytes(saved + b"\n")
        state = vg.apply(run)
        assert state["release_status"] == "BLOCKED_SCIENTIFIC_GATE", (rel, state)
        assert cli(run, "verify").returncode == 3
        path.write_bytes(saved)
        assert vg.apply(run)["release_status"] == vg.APPROVED, rel
    # A later review round supersedes the one the package was sealed against.
    gate = run / "05_review/critic_gate_stage2_r1.json"
    shutil.copyfile(gate, run / "05_review/critic_gate_stage2_r2.json")
    shutil.copyfile(run / "05_review/evidence_manifest_stage2_r1.json", run / "05_review/evidence_manifest_stage2_r2.json")
    record = json.loads(gate.read_text())
    (run / "05_review/critic_gate_stage2_r2.json").write_text(json.dumps(dict(record, round=2)))
    shutil.copytree(run / "05_review/policy_snapshot/stage2_r1", run / "05_review/policy_snapshot/stage2_r2")
    state = vg.apply(run)
    assert state["release_status"] == "BLOCKED_SCIENTIFIC_GATE" and "latest gate record" in str(state), state


def test_render_locks(tmp: Path) -> None:
    """l) Codex P1-1: the PDF is hashed before and after rasterizing, and every page pdftoppm writes must decode."""
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages
    pdf = tmp / "lock.pdf"
    with PdfPages(pdf) as pages:
        for i in range(2):
            fig = plt.figure(figsize=(4, 3))
            fig.text(0.3, 0.5, f"page {i + 1}")
            pages.savefig(fig)
            plt.close(fig)
    meta = vg.render_pdf(pdf, tmp / "lock_ok")
    assert meta["pages"] == 2 and meta["source_sha256"] == vg.sha256_file(pdf) and meta["version"]
    real_run, real_check = vg.subprocess.run, vg.check_pages

    def edits_pdf(source, out_dir):
        with open(pdf, "ab") as fh:
            fh.write(b"\n% edited during rendering\n")
        return real_check(source, out_dir)

    def corrupts_png(cmd, *args, **kwargs):
        result = real_run(cmd, *args, **kwargs)
        if "-png" in cmd:
            page = sorted(Path(cmd[-1]).parent.glob("*.png"))[0]
            page.write_bytes(page.read_bytes()[:-20])
        return result
    for name, target, replacement, message in (("edit", "check_pages", edits_pdf, "changed while"),
                                               ("png", "subprocess", None, "PNG")):
        from unittest import mock
        patch = (mock.patch.object(vg, "check_pages", replacement) if target == "check_pages"
                 else mock.patch.object(vg.subprocess, "run", corrupts_png))
        with patch:
            try:
                vg.render_pdf(pdf, tmp / f"lock_{name}")
            except ValueError as exc:
                assert message in str(exc), (name, exc)
            else:
                raise AssertionError(f"render_pdf accepted a {name} during rendering")


def self_test() -> int:
    if shutil.which("pdftoppm") is None:
        print("ERROR: pdftoppm (poppler) is required to render report pages", file=sys.stderr)
        return 2
    with tempfile.TemporaryDirectory(prefix="visual_gate_test_") as tmp:
        tmp = Path(tmp).resolve()
        install_stub_chrome(tmp)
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
        test_same_generation_drift(tmp)
        test_history_integrity(tmp)
        test_transcripts_reparsed(tmp)
        test_scientific_reverified(tmp)
        test_render_locks(tmp)
    print(f"Visual gate regression checks passed (a-l; PDF drawn with {RENDERER}).")
    return 0


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--self-test", action="store_true", help="run the checks (the default)")
    ap.parse_args()
    sys.exit(self_test())
