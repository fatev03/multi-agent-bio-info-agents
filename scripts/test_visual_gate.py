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
     human attestations run on a real pseudo-terminal, and a record with stdin_isatty/stdout_isatty False or no
     tty_name (or the in-process test override) never authorises a live package;
  g) packaging copies the agent instructions frozen at review and refuses a tampered frozen copy;
  h) Codex P0-1: same-generation drift (valid rewrite, mutated run_id, mutated package digest, malformed record)
     is persisted as DRIFT_DETECTED.json by whichever entry point sees it first (verify, attest,
     run_visual_inspection, receipt_entries) and stays blocked after the original bytes are restored; attest() and
     run_visual_inspection() read HANDOFF.json only under the lock, and a run_id or generation id mutated after
     that locked snapshot is persisted as drift by the locked append;
  i) Codex P0-2: the HISTORY_HEAD.json checkpoint is checked on every read and before every append: corrupt,
     shortened (the deleted-FAIL exploit, with agy, mock, vision and human, with and without verify), rolled-back,
     reordered or spliced history writes HISTORY_TAMPERED.json and stays blocked; a forked replacement chain longer
     than the head HANDOFF.json recorded (that head no longer an exact ancestor) and interior corruption of a
     non-head revision are persisted the same way; concurrent PASS + FAIL writers
     never lose the FAIL, in every ordering;
  j) Codex P0-3: entries are re-derived from invocation records bound to run_id, generation, package digest and
     exact page hashes; {} / bare-verdict transcripts, reuse, and a generation 1 transcript replayed against
     generation 2 (same page names, different bytes) never count;
  k) Codex P0-4: deleting or editing reviewed scientific evidence after visual approval blocks release;
  l) Codex P1-1: a PDF edited while it is rasterized, a page that does not decode, or a structurally valid PNG
     with scanline filter byte 5 fails rendering and verification, with and without Pillow.

Needs numpy, pandas, matplotlib and poppler's pdftoppm. reportlab draws the PDF when installed; otherwise a
matplotlib stand-in writes the same number of pages, so the render and hashing path stays real. The HTML schematic
is a second inspected report, rendered through the real headless-Chrome path against a stub browser binary
(install_stub_chrome, via VISUAL_GATE_CHROME), because a live package never accepts the in-process test hook.

    python3 scripts/test_visual_gate.py          # same as --self-test
"""
from __future__ import annotations

import argparse
import contextlib
import io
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
from test_anchors import isolated_anchors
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
    from test_numeric_support import freeze_numeric
    numeric = freeze_numeric(run, files)
    write(run / "05_review/evidence_manifest_stage2_r1.json", {"files": files})
    gate = {"numeric_integrity": numeric, "stage": "stage2", "round": 1, "fixture": False, "gate_status": "PASS",
            "bundle_sha256": vg.canonical_sha256(files),
            "reviewers": {n: {"adapter": "codex", "effective_status": "PASS"} for n in ("gemini", "codex")}}
    write(run / "05_review/critic_gate_stage2_r1.json", gate)
    return gate


def build_run(run: Path) -> tuple[dict, dict]:
    """A consistent paired multiome run at the point where Gate A has passed and Stage 5 may package."""
    rng = np.random.default_rng(7)
    import data_forensics as df
    df.preregister(run,"bulk",{"min_count":10,"min_samples":2})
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

    write(out / "lsi_depth.csv", pd.DataFrame({"component": range(1, 11), "depth_r": rng.uniform(-1, 1, 10),
                                               "retained": [False] + [True] * 9}))
    write(out / "wnn_weights.csv", pd.DataFrame({"RNA.weight": rng.uniform(0, 1, 180)}))
    write(out / "cis_peak_gene_links.csv", pd.DataFrame({"cell_type": "T_cell", "n_donors": 6,
                                                         "spearman_rho": rng.uniform(-1, 1, 300)}))
    # Project two T-cell rows for the six-donor primary fixture. The dense
    # plot still exercises both the six- and five-donor strata independently.
    access = pd.read_csv(out/"differential_accessibility.csv")
    access["assay"] = "atac"
    access.loc[[1,3],"log2FoldChange"] = [1.2,-.8]
    access.loc[[1,3],"padj"] = [.01,.03]
    write(out/"differential_accessibility.csv",access)
    claims = access.loc[[1,3],["assay","cell_type","feature_id","n_donors","log2FoldChange","padj"]]
    write(out/"claims_table.csv",claims)
    write(out/"differential_expression.csv",claims.assign(pvalue=[.005,.03]))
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


def forge_revision(run: Path, entry: dict, mutate=None):
    """Append a revision with correct hashes and bindings and advance the checkpoint, as an attacker with file
    access could: verify must still refuse it by re-deriving the entry from its transcript. mutate(body) edits the
    revision before it is hashed. Returns undo(), which removes the revision and restores the checkpoint."""
    package = vg.load_package(run)[1]
    folder = run / vg.receipt_dir_rel(package)
    checkpoint = (folder / vg.HEAD_NAME).read_bytes()
    seq = len(sorted(folder.glob("rev_*.json")))
    head = json.loads((folder / f"rev_{seq - 1:04d}.json").read_text())["revision_sha256"]
    entry = dict(entry, seq=seq, inspection_id=f"{package['package_generation_id'][:12]}-{seq}")
    body = {"schema": vg.REVISION_SCHEMA, "kind": "inspection", "seq": seq, "previous_revision_sha256": head,
            "binding": vg.package_bindings(package), "inspection": entry, "written_utc": vg.now_utc()}
    if mutate:
        mutate(body)
    body["revision_sha256"] = vg.canonical_sha256(body)
    path = folder / f"rev_{seq:04d}.json"
    path.write_text(json.dumps(body))
    vg.write_checkpoint(folder, package["package_generation_id"], seq + 1, body["revision_sha256"], package["attempt_ledger"])

    def undo() -> None:
        path.unlink()
        (folder / vg.HEAD_NAME).write_bytes(checkpoint)
    return undo


def clone(run: Path, tmp: Path, tag: str) -> Path:
    """A byte copy of a run under the same folder name (run_id), for checks that close a generation for good."""
    return vg.clone_run(run, tmp, f"{tag}_{time.time_ns()}")


def attest_in_pty(run: Path, inspector: str, verdict: str, notes: str = "") -> tuple[int, str]:
    """Run `visual_gate.py attest` on a real pseudo-terminal (stdin and stdout on a named tty) and type the
    confirmation it asks for. This is the only way a test produces a live human attestation."""
    import pty
    import re
    import select
    master, slave = pty.openpty()
    proc = subprocess.Popen([sys.executable, "-W", "error", str(ROOT / "scripts/visual_gate.py"), "attest",
                             "--run-dir", str(run), "--inspector", inspector, "--verdict", verdict, "--notes", notes],
                            stdin=slave, stdout=slave, stderr=slave, close_fds=True)
    os.close(slave)
    out, sent, deadline = b"", False, time.time() + 120
    while time.time() < deadline:
        ready, _, _ = select.select([master], [], [], 0.2)
        if ready:
            try:
                chunk = os.read(master, 65536)
            except OSError:                              # EIO once the child closes the terminal (Linux)
                break
            if not chunk:
                break
            out += chunk
            match = re.search(rb"first 8 characters of ([0-9a-f]{64})", out)
            if match and not sent:
                os.write(master, match.group(1)[:8] + b"\n")
                sent = True
        elif proc.poll() is not None:
            break
    rc = proc.wait(timeout=60)
    os.close(master)
    return rc, out.decode(errors="replace")


def raw_attempt(run: Path, kind: str) -> dict:
    """An inspection built without reading the receipt history (which a tampered generation refuses)."""
    if kind in ("agy", "mock"):
        return vg.adapter_inspection(run, "gemini" if kind == "agy" else "codex", kind, "metadata_only", {}, "{}")
    pages = pages_of(run)
    return vg.adapter_inspection(run, "codex", "codex", "images", pages, vg.review_text(pages), [])


def test_default_blocked(run: Path, handoff: dict) -> None:
    """a) Scientific PASS + complete render, no receipt: blocked, PENDING, complete provenance."""
    assert handoff["scientific_gate"] == "PASS" and handoff["render_status"] == "COMPLETE", handoff
    assert handoff["visual_inspection"] == vg.PENDING and handoff["release_status"] == vg.BLOCKED, handoff
    assert handoff["status"] == vg.BLOCKED and "APPROVED" not in (run / vg.HANDOFF_REL).read_text()
    record = handoff["package"]
    assert not vg.package_errors(run, record) and record["run_id"] == run.name
    reports = {r["report_id"]: r for r in record["reports"]}
    assert set(reports) == {"multiome_report", "multiome_schematic"} and not record["unrendered_reports"], reports
    assert reports["multiome_report"]["expected_pages"] == (4 if RENDERER == "reportlab" else 3) and reports["multiome_report"]["media_type"] == "pdf"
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
        undo = forge_revision(run, forged)
        state = vg.evaluate(run)
        assert state["release_status"] == vg.BLOCKED and state["visual_receipt"]["status"] == "TAMPERED", state
        assert why in str(state["visual_receipt"]["reasons"]), (why, state["visual_receipt"]["reasons"])
        undo()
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
    page.write_bytes(original[:-1] + bytes([original[-1] ^ 1]))   # breaks the IEND CRC: also undecodable
    state = vg.apply(run)
    assert state["release_status"] == "BLOCKED_RENDER_FAILED" and state["visual_receipt"]["status"] == \
        "INVALIDATED", state
    page.write_bytes(vg.png_bytes(width=64, height=8, seed=b"other page"))    # decodes, different bytes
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
    """f) Codex exploit 2: human PASS + Gemini vision FAIL, then a text-only agy + mock run. Human attestations
    come from a real pseudo-terminal; contradictory terminal evidence never authorises a live package."""
    pages = pages_of(run)
    rc, out = attest_in_pty(run, "Dr Reviewer", "PASS", "all pages legible")
    assert rc == 0 and vg.evaluate(run)["release_status"] == vg.APPROVED, (rc, out)
    vg.add_inspections(run, [critic(run, "gemini", "gemini-api", "FAIL", findings=["page 3 axis label clipped"])])
    vg.add_inspections(run, [critic(run, "gemini", "agy", "PASS"), critic(run, "codex", "mock", "PASS")])
    state = vg.apply(run)
    assert state["release_status"] == vg.BLOCKED and state["visual_inspection"] == vg.FAIL, state
    assert cli(run, "verify").returncode == 3
    # A later interactive human attestation sees the failure and resolves it explicitly.
    rc, out = attest_in_pty(run, "Dr Reviewer", "PASS", "label fits after recheck")
    assert rc == 0 and "UNRESOLVED FAIL" in out, (rc, out)
    assert vg.apply(run)["release_status"] == vg.APPROVED
    assert len(entries_of(run)) == 5
    # The attestation is a structured record re-verified at every check; a forged one never counts.
    human = next(e for e in entries_of(run) if e["adapter"] == vg.HUMAN)
    record = json.loads((run / human["source_review"]).read_text())
    assert record["schema"] == vg.ATTESTATION_SCHEMA and record["reviewed_pages"] == pages
    assert record["run_id"] == run.name and record["attested_utc"] == human["inspected_at_utc"]
    assert record["tty"]["interactive"] is True and record["tty"]["stdin_isatty"] is True and \
        record["tty"]["stdout_isatty"] is True and str(record["tty"]["tty_name"]).startswith("/dev/"), record["tty"]
    assert record["package_sha256"] == vg.canonical_sha256(vg.load_package(run)[1])
    real_tty = record["tty"]
    forgeries = [({"stdin_isatty": False}, "terminal record"),
                 (dict(real_tty, stdin_isatty=False, stdout_isatty=False, tty_name=None), "contradictory"),
                 (dict(real_tty, stdin_isatty=False), "contradictory"),
                 (dict(real_tty, stdout_isatty=False), "contradictory"),
                 (dict(real_tty, tty_name=None), "contradictory"),
                 (dict(real_tty, tty_name=""), "contradictory")]
    for tty, why in forgeries:
        forged = dict(record, tty=tty)
        saved = vg._save_transcript(run, "human_attestation", "Dr_Reviewer", json.dumps(forged))
        entry = dict(human, resolves=[], open_failures_at_review=[], **saved)
        for key in ("seq", "inspection_id"):
            entry.pop(key)
        try:
            vg.add_inspections(run, [entry])
        except ValueError as exc:
            assert why in str(exc), (tty, exc)
        else:
            raise AssertionError(f"a live attestation with terminal record {tty} was appended")
        undo = forge_revision(run, entry)
        state = vg.evaluate(run)
        assert state["visual_receipt"]["status"] == "TAMPERED" and why in str(
            state["visual_receipt"]["reasons"]), (tty, state)
        undo()
    # The record must also name the inspector and time of its receipt entry.
    saved = vg._save_transcript(run, "human_attestation", "mallory", json.dumps(record))
    undo = forge_revision(run, dict(human, inspector="mallory", resolves=[], open_failures_at_review=[], **saved))
    assert "inspector or attested_utc" in str(vg.evaluate(run)["visual_receipt"]["reasons"])
    undo()
    # In-process, the interactive=True test override cannot authorise this live package.
    try:
        vg.attest(run, "agent", "PASS", "", ask=lambda _: vg.canonical_sha256(pages)[:8], interactive=True)
    except PermissionError:
        pass
    else:
        raise AssertionError("the test TTY override attested a live package")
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


def valid_drift(run: Path) -> tuple[bytes, bytes]:
    """Codex P0-1 exploit: edit the figure manifest and rewrite the package record to match it, keeping
    package_generation_id, so package_errors() and artifact_drift() both pass. Returns the original bytes."""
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
    return originals


def restore(run: Path, originals: tuple[bytes, bytes]) -> None:
    (run / vg.HANDOFF_REL).write_bytes(originals[0])
    (run / "final_handoff" / vg.FIGURE_MANIFEST_REL).write_bytes(originals[1])


def edit_handoff(run: Path, change) -> bytes:
    path = run / vg.HANDOFF_REL
    original = path.read_bytes()
    handoff = json.loads(original)
    change(handoff)
    path.write_text(json.dumps(handoff, indent=2) + "\n")
    return original


def assert_closed_by_drift(run: Path, what: str) -> None:
    package = vg.load_package(run)[1]
    assert (run / vg.receipt_dir_rel(package) / vg.DRIFT_MARKER).is_file(), f"{what}: drift was not persisted"
    state = vg.apply(run)
    assert state["release_status"] != vg.APPROVED and "drift" in str(state["visual_receipt"]["reasons"]), (what,
                                                                                                         state)
    assert cli(run, "verify").returncode == 3, what
    try:
        vg.add_inspections(run, [raw_attempt(run, "vision")])
    except ValueError as exc:
        assert "drift" in str(exc), exc
    else:
        raise AssertionError(f"{what}: a vision PASS was appended after drift")


def test_same_generation_drift(tmp: Path) -> None:
    """h) Codex P0-1: same-generation drift is persisted the first time ANY entry point sees it, before
    package_errors() and before inspection prechecks, and survives restoring the original bytes."""
    import argparse as _argparse
    import run_critic
    base = approved_run(tmp, "DRIFT")
    run = clone(base, tmp, "drift_all")
    originals = valid_drift(run)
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
            assert "drift" in str(exc), exc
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
    restore(run, originals)
    assert_closed_by_drift(run, "after restoring the bytes")
    # Isolated first calls, each on a fresh copy, without any earlier verify():
    # (a) run_id mutated (package_errors fails too) -> verify -> restore -> still blocked.
    run = clone(base, tmp, "drift_run_id")
    original = edit_handoff(run, lambda h: h["package"].__setitem__("run_id", "2026-12-15_SOMEONE_ELSE"))
    result = cli(run, "verify")
    assert result.returncode == 3 and "BLOCKED_PACKAGE_INVALID" in result.stdout, result.stdout
    (run / vg.HANDOFF_REL).write_bytes(original)
    assert_closed_by_drift(run, "(a) mutated run_id")
    # (b) valid drift hit first by attest() (refused before any terminal check) -> restore -> still blocked.
    run = clone(base, tmp, "drift_attest")
    originals = valid_drift(run)
    try:
        vg.attest(run, "Dr Reviewer", "PASS", "", ask=lambda _: "x", interactive=False)
    except ValueError as exc:
        assert "drift" in str(exc), exc
    else:
        raise AssertionError("(b) attest did not refuse a drifted package")
    restore(run, originals)
    assert_closed_by_drift(run, "(b) attest first")
    # (c) valid drift hit first by run_critic.py --visual-pages -> restore -> still blocked.
    run = clone(base, tmp, "drift_critic")
    originals = valid_drift(run)
    args = _argparse.Namespace(gemini_adapter="agy", gemini_model="m", gemini_effort="high", codex_adapter="mock",
                               codex_model="m", codex_effort="high", reviewer_timeout=30)
    try:
        run_critic.run_visual_inspection(run, args)
    except ValueError as exc:
        assert "drift" in str(exc), exc
    else:
        raise AssertionError("(c) run_visual_inspection did not refuse a drifted package")
    restore(run, originals)
    assert_closed_by_drift(run, "(c) run_visual_inspection first")
    # (c2, e) a mutated run_id hit first by run_visual_inspection or by add_inspections, whose package checks
    # would otherwise refuse before any receipt read: the drift is still persisted.
    for tag in ("critic", "add"):
        run = clone(base, tmp, f"drift_run_id_{tag}")
        prepared = raw_attempt(run, "agy")
        original = edit_handoff(run, lambda h: h["package"].__setitem__("run_id", "2026-12-15_SOMEONE_ELSE"))
        try:
            if tag == "critic":
                run_critic.run_visual_inspection(run, args)
            else:
                vg.add_inspections(run, [prepared])
        except ValueError as exc:
            assert "drift" in str(exc), (tag, exc)
        else:
            raise AssertionError(f"{tag}: accepted a package whose run_id was mutated")
        (run / vg.HANDOFF_REL).write_bytes(original)
        assert_closed_by_drift(run, f"mutated run_id hit first by {tag}")
    # (d) HANDOFF.json package digest mutated, hit first by receipt_entries() -> restore -> still blocked.
    run = clone(base, tmp, "drift_digest")
    original = edit_handoff(run, lambda h: h.__setitem__("package_sha256", "f" * 64))
    entries, errors = vg.receipt_entries(run)
    assert not entries and "drift" in str(errors), errors
    (run / vg.HANDOFF_REL).write_bytes(original)
    assert_closed_by_drift(run, "(d) mutated package digest")
    # A malformed package record (no reports) under the same generation is drift as well, not just invalid.
    run = clone(base, tmp, "drift_malformed")
    original = edit_handoff(run, lambda h: h["package"].pop("reports"))
    assert vg.evaluate(run)["release_status"] == "BLOCKED_PACKAGE_INVALID"
    (run / vg.HANDOFF_REL).write_bytes(original)
    assert_closed_by_drift(run, "malformed package record")
    assert vg.evaluate(base)["release_status"] == vg.APPROVED, "the untouched original was affected"


@contextlib.contextmanager
def patched(owner, name: str, value):
    original = getattr(owner, name)
    setattr(owner, name, value)
    try:
        yield
    finally:
        setattr(owner, name, original)


@contextlib.contextmanager
def lock_audit():
    """Record, for every load_package() call, whether the receipts lock is held at that moment."""
    depth, reads = [0], []
    real_lock, real_load = vg.receipts_lock, vg.load_package

    @contextlib.contextmanager
    def counting_lock(run, exclusive=True):
        with real_lock(run, exclusive):
            depth[0] += 1
            try:
                yield
            finally:
                depth[0] -= 1

    def audited_load(run):
        reads.append(depth[0] > 0)
        return real_load(run)
    with patched(vg, "receipts_lock", counting_lock), patched(vg, "load_package", audited_load):
        yield reads


def mutate_after_snapshot(run: Path, change):
    """Wrap locked_snapshot so the HANDOFF.json package is mutated the moment the lock is released, i.e. between
    the initial check and any later package read. Returns (wrapper, originals) where originals collects the bytes."""
    real, originals = vg.locked_snapshot, []

    def wrapper(*args, **kwargs):
        snap = real(*args, **kwargs)
        originals.append(edit_handoff(run, change))
        return snap
    return wrapper, originals


FAKE_TTY = {"interactive": True, "stdin_isatty": True, "stdout_isatty": True, "tty_name": "/dev/ttys042"}
OTHER_RUN_ID = "2026-12-15_SOMEONE_ELSE"
OTHER_GENERATION = "e" * 32


def test_no_unlocked_reload(tmp: Path) -> None:
    """h, Codex P0-1 (Commit 6): attest() and run_visual_inspection() read HANDOFF.json only under the exclusive
    lock, from one locked_snapshot(). A run_id mutated right after that snapshot, or the generation id swapped
    while the page prompt / adapter call is running, is persisted as DRIFT_DETECTED.json by add_inspections() under
    the lock, and restoring the original bytes stays blocked."""
    import argparse as _argparse
    import run_critic
    base = approved_run(tmp, "RELOAD")
    pages = pages_of(base)
    digest = vg.canonical_sha256(pages)[:8]
    set_run_id = lambda h: h["package"].__setitem__("run_id", OTHER_RUN_ID)          # noqa: E731
    set_generation = lambda h: h["package"].__setitem__("package_generation_id", OTHER_GENERATION)  # noqa: E731

    def attest_with(run, ask=lambda _: digest):
        with contextlib.redirect_stdout(io.StringIO()), patched(vg, "terminal_record", lambda: dict(FAKE_TTY)):
            return vg.attest(run, "Dr Reviewer", "PASS", "", ask=ask)

    # Baseline on an untouched copy: a simulated terminal attests, and every package read happens under the lock.
    run = clone(base, tmp, "reload_ok")
    with lock_audit() as reads:
        attest_with(run)
    assert reads and all(reads), f"attest() read HANDOFF.json without the lock: {reads}"
    assert vg.apply(run)["release_status"] == vg.APPROVED

    # attest(): run_id mutated between the initial check and the package read.
    run = clone(base, tmp, "reload_attest_run_id")
    wrapper, originals = mutate_after_snapshot(run, set_run_id)
    with lock_audit() as reads, patched(vg, "locked_snapshot", wrapper):
        try:
            attest_with(run)
        except ValueError as exc:
            assert "drift" in str(exc), exc
        else:
            raise AssertionError("attest() appended to a package whose run_id changed after the check")
    assert reads and all(reads), f"attest() read HANDOFF.json without the lock: {reads}"
    (run / vg.HANDOFF_REL).write_bytes(originals[0])
    assert_closed_by_drift(run, "attest: run_id mutated after the check")

    # attest(): generation id swapped while the human looks at the pages (the guard of the new id sees no
    # history; only the snapshot comparison catches it, and it closes the snapshot's generation).
    run = clone(base, tmp, "reload_attest_generation")
    held = []

    def swap_during_prompt(_):
        held.append(edit_handoff(run, set_generation))
        return digest
    try:
        attest_with(run, ask=swap_during_prompt)
    except ValueError as exc:
        assert "drift" in str(exc), exc
    else:
        raise AssertionError("attest() appended after the package generation was swapped")
    (run / vg.HANDOFF_REL).write_bytes(held[0])
    assert_closed_by_drift(run, "attest: generation swapped during the prompt")

    # run_visual_inspection(): the same two mutations, with a stub vision adapter.
    args = _argparse.Namespace(gemini_adapter="agy", gemini_model="m", gemini_effort="high", codex_adapter="codex",
                               codex_model="m", codex_effort="high", reviewer_timeout=30)
    for tag in ("run_id_after_check", "generation_during_adapter"):
        run = clone(base, tmp, f"reload_critic_{tag}")
        held = []

        def stub_adapter(*a, images=(), **k):
            if tag == "generation_during_adapter":
                held.append(edit_handoff(run, set_generation))
            return 0, vg.review_text(pages), ""
        wrapper, originals = mutate_after_snapshot(run, set_run_id)
        snapshot_hook = wrapper if tag == "run_id_after_check" else vg.locked_snapshot
        with lock_audit() as reads, patched(vg, "locked_snapshot", snapshot_hook), \
                patched(run_critic, "invoke_adapter", stub_adapter):
            try:
                run_critic.run_visual_inspection(run, args)
            except ValueError as exc:
                assert "drift" in str(exc), (tag, exc)
            else:
                raise AssertionError(f"run_visual_inspection appended after {tag}")
        assert reads and all(reads), f"run_visual_inspection read HANDOFF.json without the lock: {reads}"
        (run / vg.HANDOFF_REL).write_bytes((originals or held)[0])
        assert_closed_by_drift(run, f"run_visual_inspection: {tag}")

    # Commit 7, Codex P0-1: the id is swapped to an EXISTING earlier generation. The guard of gen1 reports drift of
    # its own, and the inspected generation gen2 must be closed as well.
    two = clone(base, tmp, "reload_two_generations")
    gen1 = vg.load_package(two)[1]
    repackage(two)
    vg.add_inspections(two, [critic(two, "codex", "codex", "PASS")])
    assert vg.apply(two)["release_status"] == vg.APPROVED
    gen2, gen2_pages = vg.load_package(two)[1], pages_of(two)
    assert gen1["package_generation_id"] != gen2["package_generation_id"]
    swap_to_gen1 = lambda h: h["package"].__setitem__("package_generation_id",           # noqa: E731
                                                      gen1["package_generation_id"])
    for caller in ("attest", "run_visual_inspection"):
        run = clone(two, tmp, f"reload_existing_generation_{caller}")
        folders = [run / vg.receipt_dir_rel(p) for p in (gen1, gen2)]
        assert all(f.is_dir() and not (f / vg.DRIFT_MARKER).exists() for f in folders), folders
        held = []

        def swap_then_answer(*a, **k):
            held.append(edit_handoff(run, swap_to_gen1))
            return vg.canonical_sha256(gen2_pages)[:8] if caller == "attest" else (0, vg.review_text(gen2_pages), "")
        try:
            if caller == "attest":
                attest_with(run, ask=swap_then_answer)
            else:
                with patched(run_critic, "invoke_adapter", swap_then_answer):
                    run_critic.run_visual_inspection(run, args)
        except ValueError as exc:
            assert "drift" in str(exc), (caller, exc)
        else:
            raise AssertionError(f"{caller} appended after a swap to an existing generation")
        for name, folder in zip(("gen1", "gen2"), folders):
            assert (folder / vg.DRIFT_MARKER).is_file(), f"{caller}: drift was not persisted for {name}"
            assert len(list(folder.glob("rev_*.json"))) == 2, f"{caller}: a revision was appended to {name}"
        (run / vg.HANDOFF_REL).write_bytes(held[0])
        assert_closed_by_drift(run, f"{caller}: generation swapped to an existing one")
    assert vg.evaluate(two)["release_status"] == vg.APPROVED, "the two-generation original was affected"
    assert vg.evaluate(base)["release_status"] == vg.APPROVED, "the untouched original was affected"


def concurrent_add(run: Path, entries: list[dict], start_at: float) -> list[subprocess.Popen]:
    """Start one process per entry; each waits for start_at, then appends its entry under the receipts lock."""
    code = ("import json, sys, time; sys.path.insert(0, %r); import visual_gate as vg; "
            "run, entry, start = sys.argv[1], json.loads(vg.Path(sys.argv[2]).read_text()), float(sys.argv[3]); "
            "time.sleep(max(0.0, start - time.time())); vg.add_inspections(vg.Path(run), [entry])"
            % str(ROOT / "scripts"))
    procs = []
    for i, entry in enumerate(entries):
        path = run.parent / f"{run.name}_entry_{i}_{time.time_ns()}.json"
        path.write_text(json.dumps(entry))
        procs.append(subprocess.Popen([sys.executable, "-W", "error", "-c", code, str(run), str(path),
                                       str(start_at)]))
    return procs


def assert_closed_by_tampering(run: Path, what: str) -> None:
    package = vg.load_package(run)[1]
    assert (run / vg.receipt_dir_rel(package) / vg.TAMPER_MARKER).is_file(), f"{what}: tampering not persisted"
    state = vg.apply(run)
    assert state["release_status"] != vg.APPROVED and state["visual_inspection"] != vg.PASS, (what, state)
    assert state["visual_receipt"]["status"] == "TAMPERED", (what, state)
    assert cli(run, "verify").returncode == 3, what


def test_history_integrity(tmp: Path) -> None:
    """i) Codex P0-2: the checkpoint (HISTORY_HEAD.json) is checked on every read and before every append; a
    corrupt, shortened, reordered, spliced or rolled-back history closes the generation for good."""
    base = approved_run(tmp, "MALFORMED")
    package_record = vg.load_package(base)[1]
    rel = vg.receipt_dir_rel(package_record)
    checkpoint = json.loads((base / rel / vg.HEAD_NAME).read_text())
    assert checkpoint["revision_count"] == 2 and checkpoint["head_sha256"] == json.loads(
        (base / rel / "rev_0001.json").read_text())["revision_sha256"], checkpoint
    good = (base / rel / "rev_0001.json").read_bytes()
    for n, broken in enumerate((good[: len(good) // 2], b"{not json",
                                good.replace(b'"seq": 1', b'"seq": 1, "seq": 1', 1))):
        run = clone(base, tmp, f"malformed_{n}")
        head = run / rel / "rev_0001.json"
        late_pass = critic(run, "codex", "codex", "PASS")
        head.write_bytes(broken)
        state = vg.evaluate(run)
        assert state["release_status"] == vg.BLOCKED and state["visual_receipt"]["status"] == "TAMPERED", state
        try:
            vg.add_inspections(run, [late_pass])
        except ValueError as exc:
            assert "cannot be extended" in str(exc), exc
        else:
            raise AssertionError("a new PASS was appended after malformed history")
        head.write_bytes(good)                       # restoring the bytes does not reopen the generation
        assert_closed_by_tampering(run, f"malformed variant {n}")
    # Codex exploit: vision PASS -> vision FAIL -> delete the FAIL revision -> agy, mock, a fresh vision PASS or a
    # human attestation, with and without an intervening verify(): all refused, permanently.
    failed = clone(base, tmp, "failed")
    vg.add_inspections(failed, [critic(failed, "gemini", "gemini-api", "FAIL", findings=["legend clipped"])])
    assert vg.apply(failed)["visual_inspection"] == vg.FAIL
    fail_rev = failed / rel / "rev_0002.json"
    fail_bytes = fail_rev.read_bytes()
    for attempt in ("agy", "mock", "vision", "human"):
        for verify_first in (False, True):
            run = clone(failed, tmp, f"rollback_{attempt}_{verify_first}")
            (run / rel / "rev_0002.json").unlink()
            if verify_first:
                result = cli(run, "verify")
                assert result.returncode == 3 and "shortened" in result.stdout, result.stdout
            if attempt == "human":
                rc, out = attest_in_pty(run, "Dr Reviewer", "PASS", "looks fine")
                assert rc == 2 and "cannot be extended" in out, (rc, out)
            else:
                entry = raw_attempt(run, attempt)
                try:
                    vg.add_inspections(run, [entry])
                except ValueError as exc:
                    assert "cannot be extended" in str(exc), exc
                else:
                    raise AssertionError(f"{attempt} was appended after the FAIL revision was deleted")
            assert_closed_by_tampering(run, f"{attempt} verify_first={verify_first}")
            (run / rel / "rev_0002.json").write_bytes(fail_bytes)
            assert_closed_by_tampering(run, f"{attempt} verify_first={verify_first} after restoring the FAIL")
            try:
                vg.add_inspections(run, [raw_attempt(run, "vision")])
            except ValueError as exc:
                assert "tampering" in str(exc), exc
            else:
                raise AssertionError("a vision PASS was appended to a generation closed for tampering")
    # Deleting the FAIL AND rolling the checkpoint back: HANDOFF.json still records the longer history.
    run = clone(failed, tmp, "rollback_checkpoint")
    (run / rel / "rev_0002.json").unlink()
    vg.write_checkpoint(run / rel, package_record["package_generation_id"], 2, json.loads(good)["revision_sha256"], package_record["attempt_ledger"])
    entries, errors = vg.receipt_entries(run)
    assert not entries and "rolled back" in str(errors), errors
    assert_closed_by_tampering(run, "checkpoint rolled back")
    # The checkpoint itself deleted, or a revision appended without advancing it.
    run = clone(failed, tmp, "no_checkpoint")
    (run / rel / vg.HEAD_NAME).unlink()
    assert "checkpoint" in str(vg.evaluate(run)["visual_receipt"]["reasons"])
    assert_closed_by_tampering(run, "checkpoint deleted")
    run = clone(failed, tmp, "unrecorded_append")
    shutil.copyfile(run / rel / "rev_0002.json", run / rel / "rev_0003.json")
    assert "checkpoint records" in str(vg.evaluate(run)["visual_receipt"]["reasons"])
    assert_closed_by_tampering(run, "revision appended without the checkpoint")
    # Reordered revisions (each individually well-formed) break the chain.
    run = clone(failed, tmp, "reordered")
    first, newest = run / rel / "rev_0001.json", run / rel / "rev_0002.json"
    one, two = first.read_bytes(), newest.read_bytes()
    first.write_bytes(two)
    newest.write_bytes(one)
    state = vg.evaluate(run)
    assert state["release_status"] == vg.BLOCKED and state["visual_receipt"]["status"] == "TAMPERED", state
    # A well-formed, correctly bound revision (checkpoint advanced too) whose previous_revision_sha256 does not link.
    run = clone(failed, tmp, "spliced")
    forge_revision(run, critic(run, "codex", "codex", "PASS"),
                   mutate=lambda body: body.__setitem__("previous_revision_sha256", "0" * 64))
    state = vg.evaluate(run)
    assert state["release_status"] == vg.BLOCKED and "hash chain" in str(state["visual_receipt"]["reasons"]), state
    assert vg.apply(failed)["visual_inspection"] == vg.FAIL, "the untouched original was affected"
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


def test_forked_and_interior(tmp: Path) -> None:
    """i, Codex P0-2 (Commit 6): the head HANDOFF.json recorded must be an exact ancestor of a longer chain, and
    interior corruption found by any read is persisted as HISTORY_TAMPERED.json."""
    base = approved_run(tmp, "FORK")
    rel = vg.receipt_dir_rel(vg.load_package(base)[1])
    generation = vg.load_package(base)[1]["package_generation_id"]
    # (a) Codex's forked-chain exploit: vision PASS -> vision FAIL -> replace the FAIL revision with TWO valid
    # text-only revisions and advance HISTORY_HEAD.json, leaving HANDOFF.json with the FAIL head (count 3).
    failed = clone(base, tmp, "fork_failed")
    vg.add_inspections(failed, [critic(failed, "gemini", "gemini-api", "FAIL", findings=["legend clipped"])])
    assert vg.apply(failed)["visual_inspection"] == vg.FAIL
    receipt = json.loads((failed / vg.HANDOFF_REL).read_text())["visual_receipt"]
    fail_sha = json.loads((failed / rel / "rev_0002.json").read_text())["revision_sha256"]
    assert receipt["revisions"] == 3 and receipt["head_revision_sha256"] == fail_sha, receipt
    # A genuine append-only extension past what HANDOFF.json recorded (an append that stopped before HANDOFF.json
    # was updated) still contains the recorded head at seq 2, and is accepted.
    extended = clone(failed, tmp, "fork_genuine_extension")
    vg.add_inspections(extended, [raw_attempt(extended, "agy")])
    edit_handoff(extended, lambda h: h.__setitem__("visual_receipt", receipt))
    state = vg.evaluate(extended)
    assert state["visual_receipt"]["status"] == "FAILED" and state["visual_receipt"]["revisions"] == 4, state
    assert not (extended / rel / vg.TAMPER_MARKER).is_file(), "a genuine extension was reported as tampering"
    for verify_with in ("cli", "receipt_entries", "add_inspections"):
        run = clone(failed, tmp, f"fork_{verify_with}")
        fail_bytes = (run / rel / "rev_0002.json").read_bytes()
        (run / rel / "rev_0002.json").unlink()
        forge_revision(run, raw_attempt(run, "agy"))
        forge_revision(run, raw_attempt(run, "mock"))
        head = json.loads((run / rel / vg.HEAD_NAME).read_text())
        assert head["revision_count"] == 4 and head["head_sha256"] != fail_sha, head
        checkpoint = (run / rel / vg.HEAD_NAME).read_bytes()
        if verify_with == "cli":
            result = cli(run, "verify")
            assert result.returncode == 3 and "ancestor" in result.stdout, result.stdout
        elif verify_with == "receipt_entries":
            entries, errors = vg.receipt_entries(run)
            assert not entries and "ancestor" in str(errors), errors
        else:
            try:
                vg.add_inspections(run, [raw_attempt(run, "vision")])
            except ValueError as exc:
                assert "ancestor" in str(exc), exc
            else:
                raise AssertionError("a vision PASS was appended to a forked chain")
        assert (run / rel / vg.HEAD_NAME).read_bytes() == checkpoint, "the checkpoint was rewritten"
        assert_closed_by_tampering(run, f"forked chain ({verify_with})")
        for name in ("rev_0002.json", "rev_0003.json"):
            (run / rel / name).unlink()
        (run / rel / "rev_0002.json").write_bytes(fail_bytes)
        vg.write_checkpoint(run / rel, generation, 3, fail_sha, vg.load_package(run)[1]["attempt_ledger"])
        assert_closed_by_tampering(run, f"forked chain ({verify_with}) after restoring the original history")
    # (b) Interior corruption: rev_0001 broken while rev_0002 (the head) is intact, so the checkpoint matches.
    # Each variant is seen first by a verification read or by an inspection read, then restored: still blocked.
    passed = clone(base, tmp, "interior_base")
    vg.add_inspections(passed, [critic(passed, "codex", "codex", "PASS")])
    assert vg.apply(passed)["release_status"] == vg.APPROVED
    good = (passed / rel / "rev_0001.json").read_bytes()

    def rehashed(change):
        body = json.loads(good)
        change(body)
        body.pop("revision_sha256")
        body["revision_sha256"] = vg.canonical_sha256(body)
        return json.dumps(body).encode()
    variants = {"truncated": good[: len(good) // 2],
                "duplicate_keys": good.replace(b'"seq": 1', b'"seq": 1, "seq": 1', 1),
                "hash_mismatch": good.replace(b'"kind": "inspection"', b'"kind": "inspection "', 1),
                "schema": rehashed(lambda b: b.__setitem__("schema", "visual_receipt_revision/3")),
                "predecessor": rehashed(lambda b: b.__setitem__("previous_revision_sha256", "0" * 64))}
    for n, (variant, broken) in enumerate(variants.items()):
        run = clone(passed, tmp, f"interior_{variant}")
        (run / rel / "rev_0001.json").write_bytes(broken)
        if n % 2 == 0:
            result = cli(run, "verify")
            assert result.returncode == 3 and "receipt=TAMPERED" in result.stdout, (variant, result.stdout)
        else:
            entries, errors = vg.receipt_entries(run)
            assert not entries and errors, (variant, errors)
        assert (run / rel / vg.TAMPER_MARKER).is_file(), f"{variant}: interior corruption was not persisted"
        (run / rel / "rev_0001.json").write_bytes(good)
        assert_closed_by_tampering(run, f"interior {variant} after restoring rev_0001")
    # (c) Commit 7, Codex P0-2: a revision or checkpoint that is not a readable regular file. A symlink to the very
    # same valid bytes is refused too. Every read persists the marker instead of crashing or following the link.
    def replace_with(path: Path, kind: str) -> None:
        content = path.read_bytes()
        path.unlink()
        if kind == "directory":
            path.mkdir()
            return
        target = path.parents[3] / f"moved_{path.name}"
        if kind == "valid_symlink":
            target.write_bytes(content)
        path.symlink_to(target)

    def seen_by(run: Path, reader: str) -> None:
        if reader == "verify":
            result = cli(run, "verify")
            assert result.returncode == 3 and "receipt=TAMPERED" in result.stdout, (result.stdout, result.stderr)
        elif reader == "receipt_entries":
            entries, errors = vg.receipt_entries(run)
            assert not entries and errors, errors
        else:
            try:
                vg.add_inspections(run, [late])
            except ValueError as exc:
                assert "cannot be extended" in str(exc), exc
            else:
                raise AssertionError("a vision PASS was appended to an unreadable history")
    cases = [("rev_0001.json", "dangling_symlink", r) for r in ("verify", "receipt_entries", "add_inspections")]
    cases += [(name, kind, "receipt_entries") for name in ("rev_0001.json", vg.HEAD_NAME)
              for kind in ("dangling_symlink", "valid_symlink", "directory")
              if (name, kind) != ("rev_0001.json", "dangling_symlink")]
    for name, kind, reader in cases:
        what = f"{name} replaced by a {kind}, read by {reader}"
        run = clone(passed, tmp, f"irregular_{name[:-5]}_{kind}_{reader}")
        late, path = raw_attempt(run, "vision"), run / rel / name
        original = path.read_bytes()
        replace_with(path, kind)
        seen_by(run, reader)
        assert (run / rel / vg.TAMPER_MARKER).is_file(), f"{what}: not persisted"
        path.rmdir() if kind == "directory" else path.unlink()
        path.write_bytes(original)
        assert_closed_by_tampering(run, f"{what}, after restoring it")
    # A regular file that cannot be read (OSError from the open itself), also without relying on file modes.
    run = clone(passed, tmp, "interior_unreadable")
    real_load = vg.load_json_strict

    def failing_load(path):
        if path.name == "rev_0001.json":
            raise PermissionError(13, "Permission denied", str(path))
        return real_load(path)
    with patched(vg, "load_json_strict", failing_load):
        entries, errors = vg.receipt_entries(run)
    assert not entries and "unreadable" in str(errors), errors
    assert_closed_by_tampering(run, "an unreadable interior revision, after it became readable again")
    assert vg.apply(passed)["release_status"] == vg.APPROVED, "the untouched original was affected"


def test_effect_change(tmp):
    run = approved_run(tmp, "EFFECT_CHANGE")
    table = run/"04_results/differential_accessibility.csv"
    frame = pd.read_csv(table)
    frame["log2FoldChange"] = frame["log2FoldChange"] * 1.5 + .5
    frame.to_csv(table, index=False)
    assert vg.evaluate(run)["release_status"] == "BLOCKED_SCIENTIFIC_GATE"


def repackage(run: Path) -> None:
    """A second package generation of the same run with the same report and page file names but different page
    bytes (the report palette changes), as a re-package after a fix would produce."""
    gate = json.loads((run / "05_review/critic_gate_stage2_r1.json").read_text())
    shutil.rmtree(run / "final_handoff")
    from unittest.mock import patch
    with patch.object(multiome_report, "TEAL", "#384f86"):
        multiome_report.package(run, {"modality": "multiome", "fixture": False}, gate)


def test_transcripts_reparsed(tmp: Path) -> None:
    """j) Entries must be re-derivable from transcripts bound to the sealed package and its exact page bytes."""
    run = new_run(tmp, "TRANSCRIPTS")
    package(run)
    pages = pages_of(run)
    for text in ("{}", json.dumps({"verdict": "PASS"})):
        unbound = vg.inspection("codex", "codex", "images", pages, "PASS", **vg.save_review(run, "codex", text))
        enveloped = vg.bound_transcript(run, pages, text)
        for forged, why in ((unbound, "binding does not verify"), (enveloped, "re-parsed transcript")):
            try:
                vg.add_inspections(run, [forged])
            except ValueError as exc:
                assert why in str(exc), exc
            else:
                raise AssertionError(f"transcript {text} was accepted")
            undo = forge_revision(run, forged)
            state = vg.evaluate(run)
            assert state["release_status"] == vg.BLOCKED and state["visual_receipt"]["status"] == "TAMPERED", state
            assert why in str(state["visual_receipt"]["reasons"]), state
            undo()
    # A transcript reused by two entries, or stored outside the canonical folder, is refused.
    good = critic(run, "codex", "codex", "PASS")
    vg.add_inspections(run, [good])
    reused = dict(good)
    undo = forge_revision(run, reused)
    assert "reused" in str(vg.evaluate(run)["visual_receipt"]["reasons"])
    undo()
    outside = dict(good, source_review="05_review/raw_visual_codex.json")
    undo = forge_revision(run, outside)
    assert "canonical" in str(vg.evaluate(run)["visual_receipt"]["reasons"])
    undo()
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
        undo = forge_revision(run, forged)
        state = vg.evaluate(run)
        assert state["visual_receipt"]["status"] == "TAMPERED" and "re-parsed transcript" in str(
            state["visual_receipt"]["reasons"]), state
        undo()
    assert vg.apply(run)["visual_inspection"] == vg.FAIL
    # Codex P0-3 (a): a valid structured transcript from generation 1, reused against generation 2 (same report
    # and page file names, different PNG bytes), is rejected however the entry is dressed up.
    gen1_entry = entries_of(run)[0]
    gen1_pages = pages_of(run)
    gen1_record = json.loads((run / gen1_entry["source_review"]).read_text())
    repackage(run)
    gen2 = vg.load_package(run)[1]
    gen2_pages = pages_of(run)
    assert sorted(gen2_pages) == sorted(gen1_pages) and gen2_pages != gen1_pages, "generation 2 pages are not new"
    assert gen1_record["package_generation_id"] != gen2["package_generation_id"]
    reuse = dict(gen1_entry, images_sha256=gen2_pages)
    for key in ("seq", "inspection_id"):
        reuse.pop(key)
    try:
        vg.add_inspections(run, [reuse])
    except ValueError as exc:
        assert "binding does not verify" in str(exc) and "package_generation_id" in str(exc), exc
    else:
        raise AssertionError("a generation 1 transcript was accepted for generation 2")
    undo = forge_revision(run, reuse)
    state = vg.evaluate(run)
    assert state["visual_receipt"]["status"] == "TAMPERED" and "package_sha256" in str(state), state
    undo()
    # Even re-bound to generation 2's run, generation and digest, generation 1's page hashes are refused: the
    # binding is to page bytes, not page names.
    rebound = dict(gen1_record, package_generation_id=gen2["package_generation_id"],
                   package_sha256=vg.canonical_sha256(gen2), recorded_utc=vg.now_utc())
    saved = vg._save_transcript(run, "raw_visual", "codex", json.dumps(rebound))
    entry = vg.inspection("codex", "codex", "images", gen2_pages, "PASS", **saved,
                          inspected_at_utc=rebound["recorded_utc"])
    try:
        vg.add_inspections(run, [entry])
    except ValueError as exc:
        assert "exact rendered page hashes" in str(exc), exc
    else:
        raise AssertionError("generation 1 page hashes were accepted for generation 2 pages")
    stale_pages = vg.inspection("codex", "codex", "images", gen1_pages, "PASS", **saved,
                                inspected_at_utc=rebound["recorded_utc"])
    undo = forge_revision(run, stale_pages)
    assert "exact rendered page hashes" in str(vg.evaluate(run)["visual_receipt"]["reasons"])
    undo()
    # A transcript of two pages behind an entry that claims every page, or an entry renamed to another inspector.
    some = dict(sorted(gen2_pages.items())[:2])
    partial = vg.adapter_inspection(run, "codex", "codex", "images", some, vg.review_text(some), [])
    claims_all = dict(partial, images_sha256=gen2_pages)
    renamed = dict(critic(run, "codex", "codex", "PASS"), inspector="mallory")
    for forged, why in ((claims_all, "differ from the receipt entry"), (renamed, "inspector differs")):
        try:
            vg.add_inspections(run, [forged])
        except ValueError as exc:
            assert why in str(exc), (why, exc)
        else:
            raise AssertionError(f"accepted an entry whose transcript says otherwise ({why})")
    vg.add_inspections(run, [critic(run, "codex", "codex", "PASS")])
    assert vg.apply(run)["release_status"] == vg.APPROVED, "a fresh generation 2 inspection did not release"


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

    bad_filter = vg.png_bytes(width=64, height=8, seed=b"filter", filter_byte=5)

    def filter_five(cmd, *args, **kwargs):
        result = real_run(cmd, *args, **kwargs)
        if "-png" in cmd:
            sorted(Path(cmd[-1]).parent.glob("*.png"))[0].write_bytes(bad_filter)
        return result
    from unittest import mock
    no_pillow = mock.patch.dict(sys.modules, {"PIL": None, "PIL.Image": None})
    for name, target, replacement, message, hide_pillow in (
            ("edit", "check_pages", edits_pdf, "changed while", False),
            ("png", "subprocess", corrupts_png, "PNG", False),
            ("filter5", "subprocess", filter_five, "filter", False),
            ("filter5_stdlib", "subprocess", filter_five, "filter", True)):
        patch = (mock.patch.object(vg, "check_pages", replacement) if target == "check_pages"
                 else mock.patch.object(vg.subprocess, "run", replacement))
        with patch, (no_pillow if hide_pillow else contextlib.nullcontext()):
            try:
                vg.render_pdf(pdf, tmp / f"lock_{name}")
            except ValueError as exc:
                assert message in str(exc), (name, exc)
            else:
                raise AssertionError(f"render_pdf accepted a {name} during rendering")
    # Codex P1-1: a structurally valid PNG (signature, chunk lengths, CRCs, zlib stream and decompressed length all
    # correct) whose scanline filter byte is 5 never decodes, with or without Pillow.
    path = tmp / "filter5.png"
    path.write_bytes(bad_filter)
    assert "filter" in str(vg.png_structure_errors(bad_filter)), "stdlib check accepted filter byte 5"
    assert vg.png_errors(path), "png_errors accepted filter byte 5"
    with no_pillow:
        assert "filter" in str(vg.png_errors(path)), "the no-Pillow fallback accepted filter byte 5"
    # ... and verification blocks on it: verify decodes every current page, independently of the hash check.
    run = approved_run(tmp, "FILTER5")
    page = sorted((run / multiome_report.PAGES_REL).glob("*.png"))[0]
    page.write_bytes(bad_filter)
    for mode in ("pillow", "stdlib"):
        with (no_pillow if mode == "stdlib" else contextlib.nullcontext()):
            state = vg.evaluate(run)
        assert state["render_status"] == "FAILED" and state["release_status"] != vg.APPROVED, (mode, state)
        assert "do not decode" in str(state["visual_receipt"]["reasons"]), (mode, state)


@isolated_anchors()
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
        test_effect_change(tmp)
        test_text_only(run)
        test_valid_receipt(run)
        test_one_byte(run)
        test_manifest_rebaseline(run)
        second = new_run(tmp, "MULTIOME_FAIL")
        package(second)
        test_fail_not_masked(second)
        test_frozen_instructions(tmp)
        test_same_generation_drift(tmp)
        test_no_unlocked_reload(tmp)
        test_history_integrity(tmp)
        test_forked_and_interior(tmp)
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
