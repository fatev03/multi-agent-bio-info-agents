#!/usr/bin/env python3
"""Visual release gate: keep scientific approval and visual approval of rendered report pages apart.

Two kinds of record, never mixed:

* Immutable package provenance - HANDOFF.json["package"], written once by build_package() at packaging:
  run_id, a unique package_generation_id, created_utc, the upstream scientific gate record (path + SHA-256,
  re-verified against its evidence manifest), bundle_sha256, a non-empty artifact_sha256 map,
  figure_manifest_sha256, a non-empty `reports` inventory (report_id, path, media_type pdf|html, sha256,
  expected_pages, rendered_pages) and the frozen agent instruction hashes. final_handoff/figures/
  figure_manifest.json is one of the hashed artifacts. Nothing here is ever rewritten: apply() and verify
  touch only the mutable keys below, so a changed artifact stays BLOCKED_ARTIFACT_CHANGED on every check.

* Mutable release state - the HANDOFF.json keys in STATE_KEYS, recomputed from files by evaluate():
    scientific_gate    PASS | TEST_PASS, read from the gate record (never from HANDOFF.json)
    render_status      COMPLETE | FAILED
    visual_inspection  PENDING | PASS | FAIL
    release_status     APPROVED | FIXTURE_ONLY | BLOCKED_PENDING_VISUAL_REVIEW | BLOCKED_ARTIFACT_CHANGED |
                       BLOCKED_RENDER_FAILED | BLOCKED_PACKAGE_INVALID | BLOCKED_SCIENTIFIC_GATE

The receipt (05_review/visual_inspection_receipt.json) is bound to the canonical hash of the package record and
holds an append-only list of inspections. Only an inspection that saw every rendered page of every report counts:
a vision adapter in images mode (run_critic.py --visual-pages) or a human at an interactive terminal. Text-only
adapters and invalid reviews are recorded but never count, and never clear anything. A qualifying FAIL blocks
release until a later qualifying PASS names it in `resolves`. Each adapter verdict is bound to its saved
transcript (source_review_sha256), re-hashed on every check. Every path must stay inside the run directory
without symlinks.

Packaging: every modality reporter (sc, proteomics, geo, airway, epigenomics, integration, multiome) calls
seal_handoff(). It writes figure_manifest.json from run files only (figure_entry: real source/script/output
hashes, DPI read from the PNG, donor counts from run files), copies the review-frozen agent instructions, renders
each report into 05_review/visual_pages/<report_id>/ and writes HANDOFF.json with release blocked. PDFs render
with poppler (pdftoppm, page count checked by pdfinfo). HTML renders with headless Chrome/Chromium
(VISUAL_GATE_CHROME, else PATH) or Playwright, at a fixed viewport; the render record stores the tool, version,
viewport and the HTML source SHA-256. A live HTML report with no renderer blocks packaging; a fixture records it
in `unrendered_reports`, which a live package may never carry. Tests inject HTML_RENDERER_HOOK.

    python3 scripts/visual_gate.py status --run-dir runs/<run>    # derived state, flags a stale HANDOFF.json
    python3 scripts/visual_gate.py verify --run-dir runs/<run>    # write state; exit 0 only when released
    python3 scripts/visual_gate.py attest --run-dir runs/<run> --inspector "<name>" --verdict PASS   # humans only
    python3 scripts/visual_gate.py --self-test

Exit codes: 0 released (APPROVED or FIXTURE_ONLY) and consistent, 3 blocked or stale, 2 error. Standard library
only (poppler and a browser are external tools).
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import re
import shutil
import struct
import subprocess
import sys
import tempfile
import uuid
from datetime import datetime, timezone
from pathlib import Path, PurePosixPath

PACKAGE_SCHEMA = "visual_package/2"
RECEIPT_SCHEMA = "visual_inspection_receipt/2"
RECEIPT_REL = "05_review/visual_inspection_receipt.json"
HANDOFF_REL = "final_handoff/HANDOFF.json"
FIGURE_MANIFEST_REL = "figures/figure_manifest.json"          # relative to final_handoff/
STATE_KEYS = ("status", "scientific_gate", "render_status", "visual_inspection", "release_status",
              "visual_receipt", "release_checked_at_utc")
# Adapters that receive the image files (shared with run_critic.py). agy and mock are text-only.
VISION_ADAPTERS = frozenset({"codex", "gemini-api", "gemini-cli"})
HUMAN = "human"
PENDING, PASS, FAIL = "PENDING", "PASS", "FAIL"
TEXT_ONLY = "NOT_APPLICABLE_TEXT_ONLY"
VERDICTS = {PASS, FAIL, "INVALID"}
MEDIA_TYPES = {"pdf", "html"}
BLOCKED = "BLOCKED_PENDING_VISUAL_REVIEW"
APPROVED = "APPROVED"
FIXTURE_ONLY = "FIXTURE_ONLY"
RELEASED = (APPROVED, FIXTURE_ONLY)
HEX64 = re.compile(r"[0-9a-f]{64}")


class LegacyPackage(ValueError):
    """HANDOFF.json predates the visual gate: it can never be released by it."""


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def canonical_sha256(obj) -> str:
    return hashlib.sha256(json.dumps(obj, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def now_utc() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="microseconds")


def parse_utc(value) -> datetime | None:
    try:
        stamp = datetime.fromisoformat(str(value).replace("Z", "+00:00"))
    except ValueError:
        return None
    return stamp if stamp.tzinfo else None


def write_json(path: Path, obj) -> None:
    """Atomic write, so a reader never sees half a record."""
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp = tempfile.mkstemp(dir=path.parent, prefix=f".{path.name}.")
    with os.fdopen(fd, "w", encoding="utf-8") as fh:
        fh.write(json.dumps(obj, indent=2) + "\n")
    os.replace(tmp, path)


def read_json(path: Path):
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return None


def safe_path(run: Path, rel, under: str | None = None) -> Path:
    """run/rel, refusing absolute paths, '..', backslashes and symlinks at any level below the run directory."""
    if not isinstance(rel, str) or not rel or rel.startswith("/") or "\\" in rel:
        raise ValueError(f"unsafe path {rel!r}")
    parts = PurePosixPath(rel).parts
    if any(p in ("", ".", "..") for p in parts) or (under and parts[0] != under):
        raise ValueError(f"unsafe path {rel!r}" + (f" (must be under {under}/)" if under else ""))
    root = run.resolve()
    current = root
    for part in parts:
        current = current / part
        if current.is_symlink():
            raise ValueError(f"symlink in path {rel!r}")
    if not current.resolve().is_relative_to(root):
        raise ValueError(f"path {rel!r} leaves the run directory")
    return current


def page_hashes(pages_dir: Path) -> dict[str, str]:
    """{file name: sha256} for every rendered PNG page in the folder (empty when absent)."""
    if not pages_dir.is_dir():
        return {}
    return {p.name: sha256_file(p) for p in sorted(pages_dir.glob("*.png")) if not p.is_symlink()}


def _png_chunks(data: bytes):
    if data[:8] != b"\x89PNG\r\n\x1a\n":
        return
    pos = 8
    while pos + 8 <= len(data):
        length, kind = struct.unpack(">I4s", data[pos:pos + 8])
        yield kind, data[pos + 8:pos + 8 + length]
        if kind in (b"IDAT", b"IEND"):
            return
        pos += 12 + length


def png_dpi(path: Path) -> float | None:
    """Export resolution from the PNG pHYs chunk, or None when the file does not declare one."""
    for kind, body in _png_chunks(path.read_bytes()):
        if kind == b"pHYs" and len(body) == 9:
            x, y, unit = struct.unpack(">IIB", body)
            return round(x * 0.0254, 1) if unit == 1 and x == y else None
    return None


def png_size(path: Path) -> tuple[int, int] | None:
    for kind, body in _png_chunks(path.read_bytes()):
        if kind == b"IHDR" and len(body) >= 8:
            return struct.unpack(">II", body[:8])
    return None


# ---------------------------------------------------------------------------------------------- package record
def build_package(run: Path, folder: Path, *, gate_record_rel: str, fixture: bool, reports: list[dict],
                  agent_instructions: dict, unrendered=()) -> dict:
    """The immutable package record. folder holds the final_handoff/ contents (it may still be a temp folder).

    reports: [{report_id, file (name inside folder), media_type, expected_pages, pages_dir (run-relative),
    render (tool, version, ...; source_sha256 binds the pages to the report bytes)}]. Reporters call
    seal_handoff(), which renders the reports and fills these in."""
    run = run.resolve()
    gate_path = safe_path(run, gate_record_rel, under="05_review")
    gate = read_json(gate_path) or {}
    artifacts = {p.relative_to(folder).as_posix(): sha256_file(p)
                 for p in sorted(folder.rglob("*")) if p.is_file() and p.name != "HANDOFF.json"}
    inventory = []
    for spec in reports:
        pages = page_hashes(safe_path(run, spec["pages_dir"], under="05_review"))
        inventory.append({"report_id": spec["report_id"], "path": f"final_handoff/{spec['file']}",
                          "media_type": spec["media_type"], "sha256": artifacts.get(spec["file"], ""),
                          "expected_pages": spec["expected_pages"], "render": dict(spec.get("render") or {}),
                          "rendered_pages": {"dir": spec["pages_dir"], "sha256": pages}})
    package = {"schema": PACKAGE_SCHEMA, "run_id": run.name, "package_generation_id": uuid.uuid4().hex,
               "created_utc": now_utc(), "fixture": fixture is True,
               "scientific_gate_record": {"path": gate_record_rel, "sha256": sha256_file(gate_path),
                                          "stage": gate.get("stage"), "round": gate.get("round")},
               "bundle_sha256": gate.get("bundle_sha256"),
               "figure_manifest": FIGURE_MANIFEST_REL,
               "figure_manifest_sha256": artifacts.get(FIGURE_MANIFEST_REL, ""),
               "artifact_sha256": artifacts, "reports": inventory, "unrendered_reports": list(unrendered),
               "agent_instructions_sha256": dict(agent_instructions)}
    problems = package_errors(run, package)
    if problems:
        raise ValueError(f"Invalid package record: {problems}")
    return package


def gate_errors(run: Path, package: dict) -> tuple[list[str], str | None]:
    """Re-verify the upstream scientific gate record and its evidence manifest. Returns (errors, gate_status)."""
    errors, record = [], package.get("scientific_gate_record")
    bundle = package.get("bundle_sha256")
    if not isinstance(bundle, str) or not HEX64.fullmatch(bundle):
        return ["bundle_sha256 is missing or malformed"], None
    if not isinstance(record, dict):
        return ["scientific_gate_record is missing"], None
    try:
        gate_path = safe_path(run, record.get("path"), under="05_review")
    except ValueError as exc:
        return [f"scientific gate record: {exc}"], None
    if not gate_path.is_file() or sha256_file(gate_path) != record.get("sha256"):
        return ["the scientific gate record is missing or changed since packaging"], None
    gate = read_json(gate_path) or {}
    status = gate.get("gate_status")
    if gate.get("bundle_sha256") != bundle:
        errors.append("bundle_sha256 differs from the scientific gate record")
    if status not in ("PASS", "TEST_PASS") or (status == "TEST_PASS") != (gate.get("fixture") is True):
        errors.append(f"scientific gate record does not authorise packaging (gate_status {status!r})")
    if (gate.get("fixture") is True) != (package.get("fixture") is True):
        errors.append("package fixture flag differs from the scientific gate record")
    try:
        manifest_path = safe_path(run, f"05_review/evidence_manifest_{gate.get('stage')}_r{gate.get('round')}.json",
                                  under="05_review")
        files = (read_json(manifest_path) or {}).get("files")
        if not isinstance(files, list) or canonical_sha256(files) != bundle:
            errors.append("the evidence manifest no longer hashes to bundle_sha256")
    except ValueError as exc:
        errors.append(f"evidence manifest: {exc}")
    return errors, status


def package_errors(run: Path, package) -> list[str]:
    """Structural and binding checks on the package record (not on current file bytes)."""
    if not isinstance(package, dict) or package.get("schema") != PACKAGE_SCHEMA:
        return [f"package record missing or not {PACKAGE_SCHEMA}"]
    errors = []
    if package.get("run_id") != run.resolve().name:
        errors.append(f"run_id {package.get('run_id')!r} is not this run ({run.resolve().name})")
    if not isinstance(package.get("package_generation_id"), str) or len(package["package_generation_id"]) < 16:
        errors.append("package_generation_id is missing")
    if parse_utc(package.get("created_utc")) is None:
        errors.append("created_utc is missing or not an ISO timestamp with a zone")
    errors += gate_errors(run, package)[0]
    artifacts = package.get("artifact_sha256")
    if not isinstance(artifacts, dict) or not artifacts or not all(
            isinstance(v, str) and HEX64.fullmatch(v) for v in artifacts.values()):
        errors.append("artifact_sha256 is empty or malformed")
        artifacts = {}
    for rel in artifacts:
        try:
            safe_path(run, f"final_handoff/{rel}", under="final_handoff")
        except ValueError as exc:
            errors.append(f"artifact {exc}")
    if package.get("figure_manifest") != FIGURE_MANIFEST_REL or \
            artifacts.get(FIGURE_MANIFEST_REL) != package.get("figure_manifest_sha256") or \
            not package.get("figure_manifest_sha256"):
        errors.append("figure_manifest_sha256 is missing or differs from artifact_sha256")
    if not package.get("agent_instructions_sha256"):
        errors.append("agent_instructions_sha256 is empty")
    reports = package.get("reports")
    if not isinstance(reports, list) or not reports:
        return errors + ["reports inventory is empty"]
    seen = set()
    for item in reports:
        if not isinstance(item, dict):
            errors.append("malformed report entry")
            continue
        rid = item.get("report_id")
        if not isinstance(rid, str) or not rid or rid in seen or "/" in rid:
            errors.append(f"report_id {rid!r} is missing, duplicated or contains '/'")
        seen.add(rid)
        if item.get("media_type") not in MEDIA_TYPES:
            errors.append(f"{rid}: media_type must be one of {sorted(MEDIA_TYPES)}")
        sha, path = item.get("sha256"), item.get("path")
        if not isinstance(sha, str) or not HEX64.fullmatch(sha):
            errors.append(f"{rid}: report sha256 is empty or malformed")
        try:
            safe_path(run, path, under="final_handoff")
            if artifacts.get(path.removeprefix("final_handoff/")) != sha:
                errors.append(f"{rid}: report sha256 differs from artifact_sha256")
        except (ValueError, AttributeError) as exc:
            errors.append(f"{rid}: {exc}")
        expected, rendered = item.get("expected_pages"), item.get("rendered_pages") or {}
        pages = rendered.get("sha256")
        if type(expected) is not int or expected < 1:
            errors.append(f"{rid}: expected_pages must be a positive integer")
        if not isinstance(pages, dict) or len(pages) != expected or not all(
                n.endswith(".png") and "/" not in n and isinstance(s, str) and HEX64.fullmatch(s)
                for n, s in pages.items()):
            errors.append(f"{rid}: rendered_pages must list exactly expected_pages PNG hashes")
        try:
            safe_path(run, rendered.get("dir"), under="05_review")
        except ValueError as exc:
            errors.append(f"{rid}: rendered pages {exc}")
        render = item.get("render")
        if not isinstance(render, dict) or not render.get("tool") or render.get("source_sha256") != sha:
            errors.append(f"{rid}: render metadata must name the tool and bind source_sha256 to the report sha256")
        elif item.get("media_type") == "html" and not (isinstance(render.get("viewport"), list)
                                                       and len(render["viewport"]) == 2):
            errors.append(f"{rid}: HTML render metadata must record the viewport")
    if package.get("unrendered_reports") and package.get("fixture") is not True:
        errors.append("a live package may not carry unrendered reports")
    return errors


def recorded_pages(package: dict) -> dict[str, str]:
    """{report_id/page name: sha256} for every rendered page the package records."""
    return {f"{r['report_id']}/{name}": sha for r in package["reports"]
            for name, sha in r["rendered_pages"]["sha256"].items()}


def current_pages(run: Path, package: dict) -> dict[str, str]:
    out = {}
    for r in package["reports"]:
        for name, sha in page_hashes(safe_path(run, r["rendered_pages"]["dir"], under="05_review")).items():
            out[f"{r['report_id']}/{name}"] = sha
    return out


def artifact_drift(run: Path, package: dict) -> list[str]:
    """Packaged files whose bytes no longer match the immutable package record."""
    drift = []
    for rel, digest in package["artifact_sha256"].items():
        path = safe_path(run, f"final_handoff/{rel}", under="final_handoff")
        if not path.is_file() or sha256_file(path) != digest:
            drift.append(rel)
    return sorted(drift)


def load_package(run: Path) -> tuple[dict, dict]:
    handoff = read_json(safe_path(run, HANDOFF_REL, under="final_handoff"))
    if not isinstance(handoff, dict):
        raise ValueError(f"Missing or unreadable {HANDOFF_REL}")
    if "package" not in handoff:
        raise LegacyPackage("HANDOFF.json has no visual-gate package record (legacy reporter): it cannot be "
                            "released through the visual gate until its reporter is migrated")
    return handoff, handoff["package"]


# --------------------------------------------------------------------------------------------- inspections
def sees_images(adapter, visual_mode, images_sha256) -> bool:
    return (visual_mode == "images" and isinstance(images_sha256, dict) and bool(images_sha256)
            and (adapter in VISION_ADAPTERS or adapter == HUMAN))


def save_review(run: Path, inspector: str, text: str) -> dict:
    """Write a reviewer transcript once (never overwritten) and return its binding fields."""
    run = run.resolve()
    name = f"raw_visual_{datetime.now(timezone.utc):%Y%m%dT%H%M%S%f}_{uuid.uuid4().hex[:8]}_{inspector}.json"
    rel = f"05_review/{name}"
    path = safe_path(run, rel, under="05_review")
    with open(path, "x", encoding="utf-8") as fh:
        fh.write(text)
    return {"source_review": rel, "source_review_sha256": sha256_file(path)}


def inspection(inspector: str, adapter: str, visual_mode: str, images_sha256: dict, verdict: str,
               findings=(), *, resolves=(), **detail) -> dict:
    """One inspector's entry. A text-only adapter is recorded but can never satisfy visual inspection."""
    if verdict not in VERDICTS:
        raise ValueError(f"verdict must be one of {sorted(VERDICTS)}, not {verdict!r}")
    can = sees_images(adapter, visual_mode, images_sha256)
    return {"inspector": inspector, "adapter": adapter, "visual_mode": visual_mode,
            "can_satisfy_visual_inspection": can,
            "images_sha256": dict(sorted(images_sha256.items())) if can else {},
            "verdict": verdict if can else TEXT_ONLY, "reported_verdict": verdict,
            "findings": [str(f) for f in findings], "resolves": list(resolves) if can and verdict == PASS else [],
            "inspected_at_utc": now_utc(), **detail}


def receipt_intact(receipt) -> bool:
    if not isinstance(receipt, dict) or receipt.get("schema") != RECEIPT_SCHEMA:
        return False
    body = {k: v for k, v in receipt.items() if k != "receipt_sha256"}
    return canonical_sha256(body) == receipt.get("receipt_sha256")


def transcript_errors(run: Path, entry: dict) -> list[str]:
    if entry.get("adapter") == HUMAN:
        return []
    try:
        path = safe_path(run, entry.get("source_review"), under="05_review")
    except ValueError as exc:
        return [f"{entry.get('inspection_id')}: transcript {exc}"]
    if not path.is_file() or sha256_file(path) != entry.get("source_review_sha256"):
        return [f"{entry.get('inspection_id')}: saved transcript is missing or changed"]
    return []


def unresolved_failures(entries: list[dict], pages: dict) -> tuple[list[dict], list[dict]]:
    """(qualifying entries, qualifying FAILs not named by a later qualifying PASS) for these exact pages."""
    qualifying = [e for e in sorted(entries, key=lambda e: e["seq"])
                  if sees_images(e.get("adapter"), e.get("visual_mode"), e.get("images_sha256"))
                  and e.get("images_sha256") == pages and e.get("verdict") in (PASS, FAIL)]
    open_fails = []
    for entry in qualifying:
        if entry["verdict"] == FAIL:
            open_fails.append(entry)
        else:
            named = set(entry.get("resolves") or [])
            open_fails = [f for f in open_fails if f["inspection_id"] not in named]
    return qualifying, open_fails


def add_inspections(run: Path, new: list[dict]) -> dict:
    """Append inspections to the receipt for the current package generation. Never deletes an earlier entry;
    a receipt for an earlier generation is kept aside; a tampered receipt is refused, not overwritten."""
    run = run.resolve()
    handoff, package = load_package(run)
    problems = package_errors(run, package)
    if problems:
        raise ValueError(f"Package record is invalid: {problems}")
    if current_pages(run, package) != recorded_pages(package):
        raise ValueError("Rendered pages differ from the packaged page hashes; re-package before inspecting")
    path = safe_path(run, RECEIPT_REL, under="05_review")
    old = read_json(path) if path.exists() else None
    entries, previous, created = [], None, now_utc()
    if old is not None:
        if not receipt_intact(old):
            raise ValueError("The existing visual receipt fails its hash check; refusing to overwrite its history")
        if old.get("package_generation_id") == package["package_generation_id"]:
            entries, previous, created = list(old["inspections"]), old["receipt_sha256"], old["created_utc"]
        else:
            path.rename(path.with_name(f"visual_inspection_receipt.superseded_{old.get('package_generation_id')}.json"))
    for item in new:
        entry = dict(item)
        if entry.get("adapter") != HUMAN and (not entry.get("source_review") or transcript_errors(run, entry)):
            raise ValueError(f"{entry.get('inspector')}: adapter inspections need a saved transcript (save_review)")
        entry["seq"] = len(entries) + 1
        entry["inspection_id"] = f"{package['package_generation_id'][:12]}-{entry['seq']}"
        entries.append(entry)
    body = {"schema": RECEIPT_SCHEMA, "run_id": package["run_id"],
            "package_generation_id": package["package_generation_id"],
            "package_sha256": canonical_sha256(package), "bundle_sha256": package["bundle_sha256"],
            "figure_manifest_sha256": package["figure_manifest_sha256"],
            "report_sha256": {r["report_id"]: r["sha256"] for r in package["reports"]},
            "rendered_pages_sha256": recorded_pages(package),
            "created_utc": created, "updated_utc": now_utc(), "previous_receipt_sha256": previous,
            "inspections": entries}
    body["receipt_sha256"] = canonical_sha256(body)
    write_json(path, body)
    return body


# ----------------------------------------------------------------------------------------------- evaluation
def evaluate(run: Path) -> dict:
    """Derive the release state from the files on disk. Never trusts a status stored in HANDOFF.json."""
    run = run.resolve()
    handoff, package = load_package(run)
    reasons, stored = [], {k: handoff.get(k) for k in ("release_status", "visual_inspection", "status")}
    problems = package_errors(run, package)
    gate_status = gate_errors(run, package)[1] if not problems else None
    visual, receipt_status, receipt_sha = PENDING, "ABSENT", None
    render, drift = "FAILED", []
    if problems:
        reasons += problems
    else:
        recorded, current = recorded_pages(package), current_pages(run, package)
        render = "COMPLETE" if set(current) == set(recorded) else "FAILED"
        if render == "FAILED":
            reasons.append(f"rendered pages missing or added: {sorted(set(current) ^ set(recorded))}")
        changed = sorted(k for k in recorded if current.get(k) != recorded[k])
        if changed:
            reasons.append(f"rendered pages changed since packaging: {changed}")
        drift = artifact_drift(run, package)
        if drift:
            reasons.append(f"packaged artifacts changed since packaging: {drift}")
        receipt_path = safe_path(run, RECEIPT_REL, under="05_review")
        receipt = read_json(receipt_path) if receipt_path.exists() else None
        if receipt_path.exists():
            receipt_sha = receipt.get("receipt_sha256") if isinstance(receipt, dict) else None
            created = parse_utc(receipt.get("created_utc")) if isinstance(receipt, dict) else None
            bad_transcripts = [] if not receipt_intact(receipt) else \
                [e for item in receipt["inspections"] for e in transcript_errors(run, item)]
            if not receipt_intact(receipt) or bad_transcripts:
                receipt_status = "TAMPERED"
                reasons += bad_transcripts or ["visual receipt hash does not match its contents"]
            elif (receipt.get("package_generation_id") != package["package_generation_id"]
                  or receipt.get("run_id") != package["run_id"]
                  or receipt.get("package_sha256") != canonical_sha256(package)):
                receipt_status = "INVALIDATED"
                reasons.append("visual receipt belongs to a different package generation or package record")
            elif created is None or created < parse_utc(package["created_utc"]) or any(
                    (parse_utc(e.get("inspected_at_utc")) or created) < parse_utc(package["created_utc"])
                    for e in receipt["inspections"]):
                receipt_status = "INVALIDATED"
                reasons.append("visual receipt predates the package (stale)")
            elif changed or receipt.get("rendered_pages_sha256") != current:
                receipt_status = "INVALIDATED"
                reasons.append("visual receipt is bound to different page hashes than the rendered pages")
            else:
                qualifying, open_fails = unresolved_failures(receipt["inspections"], current)
                if open_fails:
                    visual, receipt_status = FAIL, "FAILED"
                    reasons.append("unresolved visual FAIL from " + ", ".join(
                        f"{f['inspector']} ({f['inspection_id']})" for f in open_fails))
                elif any(e["verdict"] == PASS for e in qualifying):
                    visual, receipt_status = PASS, "VALID"
                else:
                    receipt_status = "NO_QUALIFYING_INSPECTION"
                    reasons.append("no inspector that saw every rendered page reported PASS (text-only adapters "
                                   "cannot satisfy visual inspection)")
    fixture = package.get("fixture") is True if isinstance(package, dict) else False
    if problems:
        release = "BLOCKED_PACKAGE_INVALID"
    elif render != "COMPLETE":
        release = "BLOCKED_RENDER_FAILED"
    elif drift:
        release = "BLOCKED_ARTIFACT_CHANGED"
    elif visual != PASS:
        release = BLOCKED
    elif fixture:
        release = FIXTURE_ONLY
    elif gate_status != "PASS":
        release = "BLOCKED_SCIENTIFIC_GATE"
    else:
        release = APPROVED
    state = {"scientific_gate": gate_status, "render_status": render, "visual_inspection": visual,
             "release_status": release, "fixture": fixture,
             "visual_receipt": {"status": receipt_status, "receipt_sha256": receipt_sha, "path": RECEIPT_REL,
                                "reasons": reasons}}
    state["status"] = FIXTURE_ONLY if fixture else release
    state["stale_handoff"] = any(stored[k] is not None and stored[k] != state[k] for k in stored)
    return state


def apply(run: Path) -> dict:
    """Write the derived state into the mutable HANDOFF.json keys. Never touches the package record or any
    packaged artifact, so a drifted artifact can never be re-baselined here."""
    run = run.resolve()
    state = evaluate(run)
    path = safe_path(run, HANDOFF_REL, under="final_handoff")
    handoff = read_json(path)
    handoff.update({k: state[k] for k in STATE_KEYS if k in state})
    handoff["release_checked_at_utc"] = now_utc()
    write_json(path, handoff)
    state["stale_handoff"] = False
    return state


def attest(run: Path, inspector: str, verdict: str, notes: str, ask=input, interactive: bool | None = None) -> dict:
    """Record a human visual inspection. Requires an interactive terminal: agents cannot attest."""
    if interactive is None:
        interactive = sys.stdin.isatty() and sys.stdout.isatty()
    if not interactive:
        raise PermissionError("Human attestation needs an interactive terminal. Agents and scripts cannot attest; "
                              "the orchestrator uses run_critic.py --visual-pages for an adapter inspection.")
    run = run.resolve()
    _, package = load_package(run)
    pages = recorded_pages(package)
    receipt = read_json(run / RECEIPT_REL)
    entries = receipt["inspections"] if receipt_intact(receipt) and \
        receipt.get("package_generation_id") == package["package_generation_id"] else []
    open_fails = unresolved_failures(entries, pages)[1]
    digest = canonical_sha256(pages)
    print(f"Package {package['package_generation_id']} ({package['run_id']}), rendered pages:")
    for name, sha in pages.items():
        print(f"  {name}  sha256 {sha}")
    for fail in open_fails:
        print(f"  UNRESOLVED FAIL {fail['inspection_id']} by {fail['inspector']}: {'; '.join(fail['findings'])}")
    typed = ask(f"Inspect every page above{' and each failure' if open_fails else ''}. To confirm, type the first "
                f"8 characters of {digest}: ")
    if typed.strip() != digest[:8]:
        raise PermissionError("Confirmation did not match; nothing recorded")
    resolves = [f["inspection_id"] for f in open_fails] if verdict == PASS else []
    item = inspection(inspector, HUMAN, "images", pages, verdict, [notes] if notes else [], resolves=resolves,
                      inspector_kind="human")
    return add_inspections(run, [item])


# ------------------------------------------------------------------------------- shared reporter packaging
PAGES_ROOT = "05_review/visual_pages"            # rendered pages, one folder per report_id
HTML_VIEWPORT = (1280, 1600)                     # CSS px; recorded with every HTML render
PDF_RENDER_DPI = 100
# Tests (or a site wrapper) may inject a deterministic renderer: callable(html_path, out_dir, viewport) -> metadata
# dict with at least "tool" and "version". It must write page-<n>.png files into out_dir.
HTML_RENDERER_HOOK = None
CHROME_CANDIDATES = ("/Applications/Google Chrome.app/Contents/MacOS/Google Chrome",
                     "/Applications/Chromium.app/Contents/MacOS/Chromium",
                     "google-chrome", "google-chrome-stable", "chromium", "chromium-browser", "chrome")


def _tool_version(cmd: list) -> str:
    try:
        proc = subprocess.run(cmd, capture_output=True, text=True, timeout=30)
    except (OSError, subprocess.TimeoutExpired):
        return "unknown"
    return ((proc.stdout or proc.stderr).strip().splitlines() or ["unknown"])[0][:120]


def pdf_page_count(pdf: Path) -> int:
    tool = shutil.which("pdfinfo")
    if tool is None:
        raise ValueError("pdfinfo (poppler) is required to count report pages")
    out = subprocess.run([tool, str(pdf)], capture_output=True, text=True, check=True).stdout
    match = re.search(r"^Pages:\s+(\d+)$", out, re.M)
    if not match or int(match.group(1)) < 1:
        raise ValueError(f"{pdf.name}: pdfinfo reports no pages")
    return int(match.group(1))


def render_pdf(pdf: Path, out_dir: Path, dpi: int = PDF_RENDER_DPI) -> dict:
    """Rasterize every page with pdftoppm and check the page count against pdfinfo."""
    tool = shutil.which("pdftoppm")
    if tool is None:
        raise ValueError("pdftoppm (poppler) is required to render report pages")
    out_dir.mkdir(parents=True, exist_ok=True)
    subprocess.run([tool, "-png", "-r", str(dpi), str(pdf), str(out_dir / "page")], check=True,
                   capture_output=True)
    pages = sorted(out_dir.glob("*.png"))
    expected = pdf_page_count(pdf)
    if len(pages) != expected or any(p.stat().st_size == 0 for p in pages):
        raise ValueError(f"{pdf.name}: rendered {len(pages)} of {expected} pages")
    return {"tool": "pdftoppm", "version": _tool_version([tool, "-v"]), "dpi": dpi, "pages": expected}


def chrome_binary() -> str | None:
    for name in ([os.environ["VISUAL_GATE_CHROME"]] if os.environ.get("VISUAL_GATE_CHROME") else []) + \
            list(CHROME_CANDIDATES):
        found = name if os.path.isabs(name) and os.access(name, os.X_OK) else shutil.which(name)
        if found:
            return found
    return None


def _chrome_renderer(binary: str):
    def render(html: Path, out_dir: Path, viewport) -> dict:
        with tempfile.TemporaryDirectory(prefix="visual_gate_chrome_") as tmp:
            pdf = Path(tmp) / "page.pdf"
            subprocess.run([binary, "--headless=new", "--disable-gpu", "--no-first-run", "--no-default-browser-check",
                            "--hide-scrollbars", "--force-device-scale-factor=1", f"--user-data-dir={tmp}/profile",
                            f"--window-size={viewport[0]},{viewport[1]}", "--no-pdf-header-footer",
                            "--run-all-compositor-stages-before-draw", "--virtual-time-budget=5000",
                            f"--print-to-pdf={pdf}", html.resolve().as_uri()],
                           check=True, capture_output=True, timeout=120)
            raster = render_pdf(pdf, out_dir)
        return {"tool": "chrome-headless-print-to-pdf", "version": _tool_version([binary, "--version"]),
                "rasterizer": raster}
    return render


def _playwright_renderer():
    try:
        from playwright.sync_api import sync_playwright  # noqa: F401
    except ImportError:
        return None

    def render(html: Path, out_dir: Path, viewport) -> dict:
        from playwright.sync_api import sync_playwright
        out_dir.mkdir(parents=True, exist_ok=True)
        with sync_playwright() as pw:
            browser = pw.chromium.launch()
            page = browser.new_page(viewport={"width": viewport[0], "height": viewport[1]}, device_scale_factor=1)
            page.goto(html.resolve().as_uri(), wait_until="load")
            page.screenshot(path=str(out_dir / "page-1.png"), full_page=True, animations="disabled")
            version = browser.version
            browser.close()
        return {"tool": "playwright-chromium-full-page", "version": version}
    return render


def html_renderer():
    """The injected hook, else local headless Chrome/Chromium, else Playwright; None when nothing is installed."""
    if HTML_RENDERER_HOOK is not None:
        return HTML_RENDERER_HOOK
    binary = chrome_binary()
    return _chrome_renderer(binary) if binary else _playwright_renderer()


def render_html(html: Path, out_dir: Path, renderer=None, viewport=HTML_VIEWPORT) -> dict:
    renderer = renderer or html_renderer()
    if renderer is None:
        raise ValueError("No deterministic HTML renderer (headless Chrome/Chromium or Playwright) is installed")
    source = sha256_file(html)
    meta = dict(renderer(html, out_dir, tuple(viewport)) or {})
    pages = sorted(out_dir.glob("*.png"))
    if not pages or any(p.stat().st_size == 0 for p in pages) or not meta.get("tool"):
        raise ValueError(f"{html.name}: the HTML renderer produced no pages or no metadata")
    if sha256_file(html) != source:
        raise ValueError(f"{html.name} changed while it was rendered")
    return {**meta, "viewport": list(viewport), "pages": len(pages)}


def figure_entry(run: Path, folder: Path, *, figure_id: str, sources, plot_script: str, outputs,
                 biological_unit: str, n_independent_donors: int, donor_count_source: str, uncertainty: str,
                 synthetic: bool, **extra) -> dict:
    """One figure_manifest.json entry, computed only from files: hashes of sources, plotting script and outputs,
    and the export DPI and size read from the PNG header. Raises rather than fill a default."""
    run = run.resolve()
    if type(n_independent_donors) is not int or n_independent_donors < 1:
        raise ValueError(f"{figure_id}: n_independent_donors must be a positive integer from run files")
    if not biological_unit or not uncertainty or not donor_count_source:
        raise ValueError(f"{figure_id}: biological_unit, uncertainty and donor_count_source are required")
    source_sha = {}
    for rel in sources:
        path = safe_path(run, rel)
        if not path.is_file():
            raise ValueError(f"{figure_id}: missing source table {rel}")
        source_sha[rel] = sha256_file(path)
    script = safe_path(run, plot_script)
    if not script.is_file():
        raise ValueError(f"{figure_id}: missing archived plotting script {plot_script}")
    output_sha, png = {}, None
    for rel in outputs:
        path = folder / rel
        if not path.is_file() or path.is_symlink():
            raise ValueError(f"{figure_id}: missing figure output {rel}")
        output_sha[rel] = sha256_file(path)
        png = png or (path if path.suffix == ".png" else None)
    if png is None:
        raise ValueError(f"{figure_id}: no PNG output to measure")
    dpi, size = png_dpi(png), png_size(png)
    if dpi is None or size is None:
        raise ValueError(f"{figure_id}: {png.name} declares no export resolution")
    return {"figure_id": figure_id, "source_table": list(sources), "source_sha256": source_sha,
            "plot_script": plot_script, "plot_script_sha256": sha256_file(script), "output_sha256": output_sha,
            "biological_unit": biological_unit, "n_independent_donors": n_independent_donors,
            "donor_count_source": donor_count_source, "uncertainty": uncertainty, "synthetic": synthetic is True,
            "export_dpi": dpi, "width_in": round(size[0] / dpi, 2), "height_in": round(size[1] / dpi, 2),
            "visual_inspection": PENDING, **extra}


def figures_from_specs(run: Path, folder: Path, specs: dict, *, n_independent_donors: int,
                       donor_count_source: str, synthetic: bool, figures_dir: str = "figures") -> list[dict]:
    """Manifest entries for every PNG under folder/figures_dir. Each PNG stem must have a spec (sources,
    plot_script, biological_unit, uncertainty; optional per-figure donor count): an unlisted figure is an error,
    never a default. A matching vector PDF is hashed as a second output."""
    pngs = sorted((folder / figures_dir).glob("*.png"))
    unknown = sorted(p.name for p in pngs if p.stem not in specs)
    if unknown:
        raise ValueError(f"No provenance spec for figures {unknown}")
    if not pngs:
        raise ValueError(f"No figures under {figures_dir}/")
    entries = []
    for png in pngs:
        spec = specs[png.stem]
        outputs = [f"{figures_dir}/{png.name}"]
        if png.with_suffix(".pdf").is_file():
            outputs.append(f"{figures_dir}/{png.stem}.pdf")
        entries.append(figure_entry(
            run, folder, figure_id=png.stem, sources=spec["sources"], plot_script=spec["plot_script"],
            outputs=outputs, biological_unit=spec["biological_unit"],
            n_independent_donors=spec.get("n_independent_donors", n_independent_donors),
            donor_count_source=spec.get("donor_count_source", donor_count_source),
            uncertainty=spec["uncertainty"], synthetic=synthetic))
    return entries


def freeze_instructions(run: Path, gate: dict, dest: Path,
                        required=("CLAUDE.md", "agents/handoff-compiler.md")) -> dict:
    """Copy the agent instructions frozen with the approved review round (05_review/policy_snapshot/) into dest,
    verified against that round's evidence manifest. The live repository copies are never read."""
    run = run.resolve()
    stage, rnd = gate["stage"], gate["round"]
    manifest = read_json(safe_path(run, f"05_review/evidence_manifest_{stage}_r{rnd}.json", under="05_review"))
    files = manifest.get("files") if isinstance(manifest, dict) else None
    if not isinstance(files, list):
        raise ValueError(f"Missing evidence manifest for {stage} round {rnd}")
    frozen = {i["path"]: i["sha256"] for i in files
              if i["path"] in ("CLAUDE.md", "learnings.md") or i["path"].startswith("agents/")}
    missing = sorted(set(required) - set(frozen))
    if missing:
        raise ValueError(f"The approved {stage} round froze no {missing}; re-run the review with the current "
                         "run_critic.py so agent instructions are captured")
    for name, digest in sorted(frozen.items()):
        src = safe_path(run, f"05_review/policy_snapshot/{stage}_r{rnd}/{name}", under="05_review")
        if not src.is_file() or sha256_file(src) != digest:
            raise ValueError(f"Frozen instruction {name} is missing or differs from the approved evidence manifest")
        target = dest / name
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(src, target)
        if sha256_file(target) != digest:
            raise ValueError(f"Packaged copy of {name} differs from the frozen instruction")
    return dict(sorted(frozen.items()))


def seal_handoff(run: Path, folder: Path, *, gate: dict, reports: list[dict], figures: list[dict],
                 handoff_fields: dict, required_instructions=("CLAUDE.md", "agents/handoff-compiler.md"),
                 html_renderer_fn=None) -> dict:
    """Finish a reporter's package: figure manifest, frozen agent instructions, rendered pages of every report,
    the immutable package record and HANDOFF.json (visual_inspection PENDING, release BLOCKED). folder becomes
    run/final_handoff. reports: [{report_id, file, media_type}] with files already inside folder.

    A live run fails closed when a declared HTML report cannot be rendered. A fixture (which can never be
    released) records an unrenderable HTML report in package["unrendered_reports"] instead."""
    run = run.resolve()
    dest = run / "final_handoff"
    if dest.exists():
        raise ValueError("Already packaged")
    fixture = gate.get("fixture") is True
    if fixture != (gate.get("gate_status") == "TEST_PASS"):
        raise ValueError("Gate record mixes fixture and live status")
    if not figures:
        raise ValueError("A package needs at least one figure in figure_manifest.json")
    if not reports:
        raise ValueError("A package needs at least one report")
    (folder / "figures").mkdir(exist_ok=True)
    manifest = {"schema": "figure_manifest/2", "figures": figures,
                "note": "Immutable packaging provenance, read from run files. visual_inspection records the state at "
                        "packaging; the live visual and release state is in HANDOFF.json (scripts/visual_gate.py)."}
    (folder / FIGURE_MANIFEST_REL).write_text(json.dumps(manifest, indent=2) + "\n")
    agents = freeze_instructions(run, gate, folder / "agent_instructions", required_instructions)
    specs, unrendered = [], []
    with tempfile.TemporaryDirectory(prefix="visual_gate_render_") as tmp:
        renders = {}
        for spec in reports:
            rid, path = spec["report_id"], folder / spec["file"]
            if not path.is_file() or path.is_symlink():
                raise ValueError(f"Missing report {spec['file']}")
            out = Path(tmp) / rid
            if spec["media_type"] == "pdf":
                meta = render_pdf(path, out)
            elif spec["media_type"] == "html":
                try:
                    meta = render_html(path, out, html_renderer_fn)
                except ValueError as exc:
                    if not fixture:
                        raise ValueError(f"Live package blocked: HTML report {spec['file']} cannot be visually "
                                         f"inspected ({exc})") from exc
                    unrendered.append({"report_id": rid, "path": f"final_handoff/{spec['file']}",
                                       "media_type": "html", "sha256": sha256_file(path),
                                       "reason": f"fixture only: {exc}"})
                    continue
            else:
                raise ValueError(f"Unsupported media_type {spec['media_type']!r}")
            renders[rid] = (out, meta)
        receipt = run / RECEIPT_REL
        if receipt.exists():
            old = read_json(receipt) or {}
            receipt.rename(receipt.with_name("visual_inspection_receipt.superseded_"
                                             f"{old.get('package_generation_id', 'unknown')}.json"))
        pages_root = safe_path(run, PAGES_ROOT, under="05_review")
        if pages_root.exists():
            shutil.rmtree(pages_root)                    # derived renders of an earlier attempt
        for spec in reports:
            if spec["report_id"] not in renders:
                continue
            out, meta = renders[spec["report_id"]]
            target = pages_root / spec["report_id"]
            shutil.copytree(out, target)
            specs.append({**spec, "expected_pages": meta["pages"], "pages_dir": f"{PAGES_ROOT}/{spec['report_id']}",
                          "render": {**meta, "source_sha256": sha256_file(folder / spec["file"])}})
    record = build_package(run, folder, gate_record_rel=f"05_review/critic_gate_{gate['stage']}_r{gate['round']}.json",
                           fixture=fixture, reports=specs, agent_instructions=agents, unrendered=unrendered)
    index = {**handoff_fields,
             "status": FIXTURE_ONLY if fixture else BLOCKED, "fixture": fixture,
             "live_review_performed": not fixture,
             "scientific_gate": gate["gate_status"], "render_status": "COMPLETE", "visual_inspection": PENDING,
             "release_status": BLOCKED,
             "visual_receipt": {"status": "ABSENT", "receipt_sha256": None, "path": RECEIPT_REL, "reasons": []},
             "bundle_sha256": gate["bundle_sha256"],
             "figure_ids": [f["figure_id"] for f in figures],
             "package": record, "package_sha256": canonical_sha256(record)}
    (folder / "HANDOFF.json").write_text(json.dumps(index, indent=2) + "\n")
    folder.rename(dest)
    return index


# ---------------------------------------------------------------------------------------- test-only fixture
def make_demo_package(run: Path, *, fixture: bool = False, reports=(("report", "pdf", 2),)) -> dict:
    """Write a minimal but fully hashed package (gate record, evidence manifest, figure manifest, reports and
    rendered pages) under run. For tests only: every value is synthetic."""
    run.mkdir(parents=True, exist_ok=True)
    review, out = run / "05_review", run / "final_handoff"
    review.mkdir(exist_ok=True)
    (out / "figures").mkdir(parents=True, exist_ok=True)
    files = [{"path": "proposal/stage2_proposal.md", "sha256": "1" * 64, "bytes": 1, "copied": True}]
    write_json(review / "evidence_manifest_stage2_r1.json", {"files": files})
    status = "TEST_PASS" if fixture else "PASS"
    write_json(review / "critic_gate_stage2_r1.json", {"stage": "stage2", "round": 1, "fixture": fixture,
                                                      "gate_status": status, "bundle_sha256": canonical_sha256(files)})
    write_json(out / FIGURE_MANIFEST_REL, {"schema": "figure_manifest/1", "figures": [{"figure_id": "demo"}]})
    png = b"\x89PNG\r\n\x1a\n" + struct.pack(">I4sIIB", 9, b"pHYs", 11811, 11811, 1) + b"\0" * 4
    specs = []
    for rid, media, n in reports:
        name = f"{rid}.{media}"
        (out / name).write_bytes(b"%PDF-1.4\n" + rid.encode() if media == "pdf" else f"<svg>{rid}</svg>".encode())
        pages = review / f"{rid}_pages"
        pages.mkdir(exist_ok=True)
        for i in range(1, n + 1):
            (pages / f"page-{i}.png").write_bytes(png + rid.encode() + bytes([i]))
        render = {"tool": "demo", "source_sha256": sha256_file(out / name)}
        if media == "html":
            render["viewport"] = list(HTML_VIEWPORT)
        specs.append({"report_id": rid, "file": name, "media_type": media, "expected_pages": n,
                      "pages_dir": f"05_review/{rid}_pages", "render": render})
    package = build_package(run, out, gate_record_rel="05_review/critic_gate_stage2_r1.json", fixture=fixture,
                            reports=specs, agent_instructions={"CLAUDE.md": "2" * 64})
    handoff = {"status": FIXTURE_ONLY if fixture else BLOCKED, "scientific_gate": status, "render_status": "COMPLETE",
               "visual_inspection": PENDING, "release_status": BLOCKED, "package": package,
               "package_sha256": canonical_sha256(package)}
    write_json(out / "HANDOFF.json", handoff)
    return handoff


class _hook:
    """Temporarily replace HTML_RENDERER_HOOK and hide installed renderers (self-test only)."""
    def __init__(self, hook):
        self.hook = hook

    def __enter__(self):
        global HTML_RENDERER_HOOK, chrome_binary, _playwright_renderer
        self.saved = HTML_RENDERER_HOOK, chrome_binary, _playwright_renderer
        HTML_RENDERER_HOOK, chrome_binary, _playwright_renderer = self.hook, (lambda: None), (lambda: None)

    def __exit__(self, *exc):
        global HTML_RENDERER_HOOK, chrome_binary, _playwright_renderer
        HTML_RENDERER_HOOK, chrome_binary, _playwright_renderer = self.saved


def self_test() -> int:
    """Stdlib-only checks; scripts/test_visual_gate.py exercises a packaged multiome report end to end."""
    with tempfile.TemporaryDirectory(prefix="visual_gate_") as tmp:
        run = Path(tmp) / "runs" / "2026-12-15_DEMO"
        make_demo_package(run, reports=(("report", "pdf", 2), ("schematic", "html", 1)))
        _, package = load_package(run)
        assert png_dpi(run / "05_review/report_pages/page-1.png") == 300.0
        assert len(recorded_pages(package)) == 3 and apply(run)["release_status"] == BLOCKED
        pages = current_pages(run, package)
        text = save_review(run, "gemini", "{}")
        add_inspections(run, [inspection("gemini", "agy", "metadata_only", pages, PASS, **text)])
        assert evaluate(run)["visual_receipt"]["status"] == "NO_QUALIFYING_INSPECTION"
        partial = {k: v for k, v in pages.items() if not k.startswith("schematic/")}
        add_inspections(run, [inspection("codex", "codex", "images", partial, PASS, **save_review(run, "codex", "{}"))])
        assert evaluate(run)["release_status"] == BLOCKED, "a PDF-only inspection released a PDF+HTML package"
        add_inspections(run, [inspection("codex", "codex", "images", pages, PASS, **save_review(run, "codex", "{}"))])
        assert apply(run)["release_status"] == APPROVED
        receipt = read_json(run / RECEIPT_REL)
        assert [e["seq"] for e in receipt["inspections"]] == [1, 2, 3], "history was not kept"
        # Missing transcript, unsafe paths, legacy handoffs.
        transcript = run / receipt["inspections"][2]["source_review"]
        saved = transcript.read_bytes()
        transcript.write_bytes(saved + b" ")
        assert evaluate(run)["visual_receipt"]["status"] == "TAMPERED"
        transcript.write_bytes(saved)
        for bad in ("/etc/passwd", "05_review/../final_handoff/x", "..", "05_review\\x"):
            try:
                safe_path(run, bad)
            except ValueError:
                continue
            raise AssertionError(f"unsafe path accepted: {bad}")
        os.symlink(run / "final_handoff", run / "05_review/link")
        try:
            safe_path(run, "05_review/link/HANDOFF.json")
        except ValueError:
            pass
        else:
            raise AssertionError("symlinked path accepted")
        (run / "05_review/report_pages/page-2.png").write_bytes(b"\x89PNG\r\n\x1a\nchanged")
        assert apply(run)["release_status"] == BLOCKED
        try:
            attest(run, "someone", PASS, "", interactive=False)
        except PermissionError:
            pass
        else:
            raise AssertionError("non-interactive attestation was accepted")
        legacy = Path(tmp) / "runs" / "2026-12-15_LEGACY"
        write_json(legacy / HANDOFF_REL, {"status": "LIVE_REVIEWED_ANALYSIS"})
        try:
            evaluate(legacy)
        except LegacyPackage:
            pass
        else:
            raise AssertionError("legacy handoff evaluated as releasable")
        # HTML rendering fails closed: no renderer, no pages, missing metadata, or HTML edited mid-render.
        html = Path(tmp) / "schematic.html"
        html.write_text("<html><body><svg></svg></body></html>")

        def page(meta=None, edit=False):
            def render(src, out, viewport):
                out.mkdir(parents=True, exist_ok=True)
                (out / "page-1.png").write_bytes(b"\x89PNG" + sha256_file(src).encode())
                if edit:
                    src.write_text(src.read_text() + "<!-- edited -->")
                return meta
            return render
        for n, (renderer, why) in enumerate([(None, "No deterministic HTML renderer"),
                                             (lambda *_: {"tool": "x"}, "no pages"), (page(None), "no metadata"),
                                             (page({"tool": "x"}, edit=True), "changed while")]):
            try:
                with _hook(None):
                    render_html(html, Path(tmp) / f"html_{n}", renderer=renderer)
            except ValueError as exc:
                assert why in str(exc), (why, exc)
            else:
                raise AssertionError(f"render_html accepted: {why}")
        meta = render_html(html, Path(tmp) / "html_ok", renderer=page({"tool": "stub", "version": "1"}))
        assert meta["viewport"] == list(HTML_VIEWPORT) and meta["pages"] == 1 and meta["tool"] == "stub"
    print("Visual gate self-test passed.")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("command", nargs="?", choices=["status", "verify", "attest"])
    ap.add_argument("--run-dir", type=Path)
    ap.add_argument("--inspector", help="attest: the person who inspected the pages")
    ap.add_argument("--verdict", choices=[PASS, FAIL], help="attest: PASS or FAIL")
    ap.add_argument("--notes", default="", help="attest: what was checked or found")
    ap.add_argument("--self-test", action="store_true")
    args = ap.parse_args()
    if args.self_test:
        return self_test()
    if not args.command or not args.run_dir:
        ap.error("choose status, verify or attest with --run-dir, or --self-test")
    run = args.run_dir.resolve()
    try:
        if args.command == "attest":
            if not args.inspector or not args.verdict:
                ap.error("attest needs --inspector and --verdict")
            attest(run, args.inspector, args.verdict, args.notes)
            state = apply(run)
        elif args.command == "verify":
            state = apply(run)
        else:
            state = evaluate(run)
    except (ValueError, PermissionError) as exc:
        print(f"VISUAL GATE ERROR: {exc}", file=sys.stderr)
        return 2
    print(f"scientific_gate={state['scientific_gate']} render_status={state['render_status']} "
          f"visual_inspection={state['visual_inspection']} release_status={state['release_status']} "
          f"receipt={state['visual_receipt']['status']}")
    for reason in state["visual_receipt"]["reasons"]:
        print(f"  - {reason}")
    if state["stale_handoff"]:
        print("  STALE: HANDOFF.json stores a different release state than the files support; trust the "
              "derived state above and run `visual_gate.py verify`.")
    released = state["release_status"] in RELEASED and not state["stale_handoff"]
    return 0 if released else 3


if __name__ == "__main__":
    sys.exit(main())
