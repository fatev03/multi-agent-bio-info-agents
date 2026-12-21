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

Inspections live in an append-only, hash-chained revision log per package generation:
05_review/visual_receipts/<package_generation_id>/rev_0000.json (genesis, written at sealing), rev_0001.json, ...
one inspection per revision. Each revision is created exclusively (never overwritten) and records the full package
binding (run_id, generation, canonical package digest, bundle_sha256, figure_manifest_sha256, fixture flag, report
and page hashes), previous_revision_sha256 and its own revision_sha256, with monotonic timestamps. HISTORY_HEAD.json
is the authoritative checkpoint (revision_count, head_seq, head_sha256), replaced atomically under the lock with
each append and never rolled back; it is cross-checked against the count and head HANDOFF.json last recorded.

Every entry point (verify/apply, status/evaluate, receipt_entries, add_inspections, attest and run_critic.py
--visual-pages via locked_snapshot) takes the exclusive fcntl lock on 05_review/visual_receipts.lock and runs
generation_guard() FIRST, before package_errors() and before any inspection precheck:
  * a binding that differs from the package record under the same generation id (including a malformed record, a
    mutated run_id or a changed HANDOFF.json package_sha256) writes DRIFT_DETECTED.json at once;
  * a chain shorter than, longer than, missing revisions from or divergent from the checkpoint, a checkpoint
    behind HANDOFF.json, or a chain in which the head HANDOFF.json recorded is not an exact ancestor at its seq
    (a forked replacement) writes HISTORY_TAMPERED.json at once.
attest() and run_critic.py --visual-pages read the package and history once, in one lock hold (locked_snapshot),
and never re-read HANDOFF.json unlocked; add_inspections() re-checks that snapshot against the file on disk under
the lock, before the guard, and writes DRIFT_DETECTED.json for the snapshot's generation on any mismatch, also when
HANDOFF.json now names another existing generation. Revisions and the checkpoint must be readable regular files. Any
interior corruption the guard or load_chain() finds (malformed, duplicate-key, symlinked or unreadable revision, schema
violation, broken predecessor hash, sequence gap, unexpected file) writes HISTORY_TAMPERED.json under the lock too. Both
markers are permanent: no agy, mock, vision or human call can append to or approve that generation again, and
restoring the original bytes does not reopen it. Re-package to inspect again.

Only an inspection that saw every rendered page of every report counts: a vision adapter in images mode
(run_critic.py --visual-pages) or a human at an interactive terminal. Every entry is re-derived on every check.
Adapter transcripts (05_review/visual_transcripts/raw_visual_*.json) are invocation records (transcript_record:
run_id, package_generation_id, package_sha256, reviewed_pages_sha256, inspector, adapter, mode, open failures, rc,
time and the raw output). verify checks those bindings against the SEALED package (exact page hashes, not names or
the entry's own copy), then re-parses the raw output with parse_visual_review(), the one parser run_critic.py also
uses. Human attestations are structured records (human_attestation_*.json: run, identity, TTY metadata, pages,
verdict, resolved failures, package digest) validated by parse_attestation(). For a live package the TTY record
must show stdin AND stdout on a named terminal; the interactive=True test override is honoured for fixtures only.
Inspector, time, verdict, page coverage and resolved failure ids must equal the entry exactly; a transcript path
is unique, canonical and run-local. Text-only adapters and invalid reviews are recorded but never count, and never
clear anything. A qualifying FAIL blocks release until a later qualifying PASS names it in `resolves`.

Release also re-verifies the complete scientific gate (gate_verify.verify_gate, shared with run_critic.py): the
latest canonical gate record, both reviewers, the fixture flag, evidence bytes, Tier A reports and, for Stage 3,
every parent's Gate A. A run with Stage 4 claims also needs a claim audit that still verifies
(gate_verify.release_claim_errors); seal_handoff() copies the claims and their audit into final_handoff/claim_audit/,
and a run without Stage 4 claims is unaffected. execution_plan.json["fixture"] is checked centrally: a fixture-marked run never seals or
releases as live. Every path must stay inside the run directory without symlinks.

Packaging: every modality reporter (sc, proteomics, geo, airway, epigenomics, integration, multiome) calls
seal_handoff(). It writes figure_manifest.json from run files only (figure_entry: real source/script/output
hashes, DPI read from the PNG, donor counts from run files), copies the review-frozen agent instructions, renders
each report into 05_review/visual_pages/<report_id>/ and writes HANDOFF.json with release blocked. PDFs render
with poppler (pdftoppm, page count checked by pdfinfo). HTML renders with headless Chrome/Chromium
(VISUAL_GATE_CHROME, else PATH) or Playwright, at a fixed viewport; the render record stores the tool, version,
viewport and the source SHA-256, hashed before and after rendering (a change during rendering fails). Report ids
must be canonical, every rendered PNG must fully decode (png_errors: stdlib check of CRCs, IHDR, size and every
scanline filter byte, interlaced pages rejected, plus a full Pillow decode when installed) at packaging and again at
every verify, and the renderer must report a version. A live HTML report with
no renderer blocks packaging; a fixture records it in `unrendered_reports`, which a live package may never carry.
HTML_RENDERER_HOOK (tests) is honoured for fixtures only; live tests use a stub browser via VISUAL_GATE_CHROME.
artifact_drift() compares the whole final_handoff/ inventory, so an unexpected added file also blocks.

    python3 scripts/visual_gate.py status --run-dir runs/<run>    # derived state, flags a stale HANDOFF.json
    python3 scripts/visual_gate.py verify --run-dir runs/<run>    # write state; exit 0 only when released
    python3 scripts/visual_gate.py attest --run-dir runs/<run> --inspector "<name>" --verdict PASS   # humans only
    python3 scripts/visual_gate.py --self-test

Exit codes: 0 released (APPROVED or FIXTURE_ONLY) and consistent, 3 blocked or stale, 2 error. Standard library
only (poppler and a browser are external tools).
"""
from __future__ import annotations

import argparse
import contextlib
import fcntl
import hashlib
import io
import json
import os
import re
import shutil
import stat
import struct
import subprocess
import sys
import tempfile
import uuid
import zlib
from datetime import datetime, timezone
from pathlib import Path, PurePosixPath

PACKAGE_SCHEMA = "visual_package/2"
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
GENERATION_ID = re.compile(r"[0-9a-f]{32}")
REPORT_ID = re.compile(r"[a-z0-9][a-z0-9_-]{0,63}")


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
    """Lenient read for records whose absence and corruption mean the same thing (None). Receipt history uses
    load_json_strict, which never hides corruption."""
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return None


def _no_duplicate_keys(pairs):
    out = {}
    for key, value in pairs:
        if key in out:
            raise ValueError(f"duplicate JSON key {key!r}")
        out[key] = value
    return out


def load_json_strict(path: Path):
    """Parse a JSON file or raise ValueError naming it: truncated, malformed, non-UTF-8 or duplicate-key JSON is
    an error, never silently None."""
    try:
        return json.loads(path.read_text(encoding="utf-8"), object_pairs_hook=_no_duplicate_keys)
    except (UnicodeDecodeError, ValueError) as exc:
        raise ValueError(f"{path.name}: malformed JSON ({exc})") from exc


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


PNG_DEPTHS = {0: (1, 2, 4, 8, 16), 2: (8, 16), 3: (1, 2, 4, 8), 4: (8, 16), 6: (8, 16)}
PNG_CHANNELS = {0: 1, 2: 3, 3: 1, 4: 2, 6: 4}
PNG_FILTERS = frozenset(range(5))                # None, Sub, Up, Average, Paeth


def png_structure_errors(data: bytes, name: str = "page") -> list[str]:
    """Standard-library decode check (always run, Pillow or not): signature, CRC of every chunk, IHDR first and
    exactly 13 bytes, IEND last with nothing after, a legal colour type / bit depth / compression / filter method,
    a palette for indexed colour, no interlacing (Adam7 is rejected, not half-checked), image data that
    decompresses to exactly the declared size, and every scanline filter byte in {0..4}."""
    if data[:8] != b"\x89PNG\r\n\x1a\n":
        return [f"{name}: not a PNG file"]
    pos, chunks = 8, []
    while pos < len(data):
        if pos + 12 > len(data):
            return [f"{name}: truncated chunk"]
        length, kind = struct.unpack(">I4s", data[pos:pos + 8])
        body, crc = data[pos + 8:pos + 8 + length], data[pos + 8 + length:pos + 12 + length]
        if len(body) != length or len(crc) != 4 or struct.unpack(">I", crc)[0] != zlib.crc32(kind + body):
            return [f"{name}: corrupt {kind!r} chunk"]
        chunks.append((kind, body))
        pos += 12 + length
        if kind == b"IEND":
            break
    if pos != len(data) or not chunks or chunks[0][0] != b"IHDR" or chunks[-1][0] != b"IEND":
        return [f"{name}: chunks must run from IHDR to IEND with nothing after"]
    if len(chunks[0][1]) != 13:
        return [f"{name}: IHDR must be 13 bytes"]
    width, height, depth, color, compression, filtering, interlace = struct.unpack(">IIBBBBB", chunks[0][1])
    if width < 1 or height < 1 or depth not in PNG_DEPTHS.get(color, ()) or compression != 0 or filtering != 0:
        return [f"{name}: invalid IHDR (colour type {color}, bit depth {depth})"]
    if interlace != 0:
        return [f"{name}: interlaced (Adam7) PNG pages are not accepted"]
    if color == 3 and not any(kind == b"PLTE" for kind, _ in chunks):
        return [f"{name}: indexed-colour PNG without a palette"]
    try:
        raw = zlib.decompress(b"".join(body for kind, body in chunks if kind == b"IDAT"))
    except zlib.error as exc:
        return [f"{name}: image data does not decompress ({exc})"]
    stride = 1 + (width * PNG_CHANNELS[color] * depth + 7) // 8
    if len(raw) != height * stride:
        return [f"{name}: decoded image size does not match IHDR"]
    bad = sorted({raw[row * stride] for row in range(height)} - PNG_FILTERS)
    if bad:
        return [f"{name}: invalid scanline filter type {bad}"]
    return []


def png_errors(path: Path) -> list[str]:
    """Empty list only when the rendered page genuinely decodes: the stdlib check above, then, when Pillow is
    installed, a full Pillow decode of every pixel (img.load() and tobytes())."""
    try:
        data = path.read_bytes()
    except OSError as exc:
        return [f"{path.name}: unreadable ({exc})"]
    errors = png_structure_errors(data, path.name)
    if errors:
        return errors
    try:
        from PIL import Image
    except ImportError:
        return []
    try:
        with Image.open(path) as img:
            if img.format != "PNG":
                return [f"{path.name}: Pillow reads it as {img.format}, not PNG"]
            img.load()
            img.tobytes()
    except Exception as exc:  # noqa: BLE001  (any decoder failure means the page cannot be inspected)
        return [f"{path.name}: Pillow cannot decode the image ({type(exc).__name__}: {exc})"]
    return []


def png_bytes(width: int = 64, height: int = 8, seed: bytes = b"", dpi: int | None = None,
              filter_byte: int = 0) -> bytes:
    """A grayscale PNG (standard library only) whose pixels derive from seed; optional pHYs resolution.
    filter_byte other than 0..4 builds a structurally valid file (CRCs, zlib, length) that does not decode."""
    def chunk(kind, body):
        return struct.pack(">I", len(body)) + kind + body + struct.pack(">I", zlib.crc32(kind + body) & 0xFFFFFFFF)
    fill = hashlib.sha256(seed).digest() * (width // 32 + 1)
    raw = b"".join(bytes([filter_byte]) + fill[:width] for _ in range(height))
    phys = chunk(b"pHYs", struct.pack(">IIB", round(dpi / 0.0254), round(dpi / 0.0254), 1)) if dpi else b""
    return (b"\x89PNG\r\n\x1a\n" + chunk(b"IHDR", struct.pack(">IIBBBBB", width, height, 8, 0, 0, 0, 0)) + phys
            + chunk(b"IDAT", zlib.compress(raw, 9)) + chunk(b"IEND", b""))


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
        pages_dir = safe_path(run, spec["pages_dir"], under="05_review")
        bad = [e for page in sorted(pages_dir.glob("*.png")) for e in png_errors(page)]
        if bad:
            raise ValueError(f"{spec['report_id']}: rendered pages do not decode: {bad}")
        pages = page_hashes(pages_dir)
        inventory.append({"report_id": spec["report_id"], "path": f"final_handoff/{spec['file']}",
                          "media_type": spec["media_type"], "sha256": artifacts.get(spec["file"], ""),
                          "expected_pages": spec["expected_pages"], "render": dict(spec.get("render") or {}),
                          "rendered_pages": {"dir": spec["pages_dir"], "sha256": pages}})
    package = {"attempt_ledger": (gate.get("numeric_integrity") or {}).get("attempt_ledger"), "schema": PACKAGE_SCHEMA, "run_id": run.name, "package_generation_id": uuid.uuid4().hex,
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
    if not isinstance(package.get("package_generation_id"), str) or \
            not GENERATION_ID.fullmatch(package["package_generation_id"]):
        errors.append("package_generation_id is missing or not a 32-hex-digit id")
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
        if not isinstance(rid, str) or not REPORT_ID.fullmatch(rid) or rid in seen:
            errors.append(f"report_id {rid!r} is missing, duplicated or not canonical ({REPORT_ID.pattern})")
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
    errors += plan_fixture_errors(run, package.get("fixture") is True)
    return errors


def plan_fixture_errors(run: Path, fixture: bool) -> list[str]:
    """execution_plan.json["fixture"] is checked centrally: a run its plan marks as a fixture can never be
    packaged or released as live, whatever the reporter or its command line says."""
    plan = run.resolve() / "execution_plan.json"
    if not plan.is_file():
        return []
    try:
        flag = load_json_strict(plan).get("fixture", False)
    except (ValueError, AttributeError) as exc:
        return [f"execution_plan.json is unreadable: {exc}"]
    if not isinstance(flag, bool):
        return ["execution_plan.json fixture must be true or false"]
    if flag and not fixture:
        return ["execution_plan.json marks this run as a fixture: it cannot be packaged or released as live"]
    return []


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
    """Packaged files whose bytes no longer match the immutable package record, plus any file (or symlink) now
    in final_handoff/ that the sealed inventory does not list. Only HANDOFF.json's mutable state keys may change."""
    drift = []
    for rel, digest in package["artifact_sha256"].items():
        path = safe_path(run, f"final_handoff/{rel}", under="final_handoff")
        if not path.is_file() or sha256_file(path) != digest:
            drift.append(rel)
    root = run.resolve() / "final_handoff"
    for path in sorted(root.rglob("*")):
        rel = path.relative_to(root).as_posix()
        if rel == "HANDOFF.json" or (path.is_dir() and not path.is_symlink()):
            continue
        if rel not in package["artifact_sha256"]:
            drift.append(f"unexpected: {rel}")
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
# Receipt history: one directory per package generation, 05_review/visual_receipts/<generation>/rev_NNNN.json.
# rev_0000 (genesis) is written at packaging; each later revision holds one inspection. Revisions are created
# exclusively (never overwritten), hash-chained through previous_revision_sha256 and bound to the package.
# HISTORY_HEAD.json is the authoritative checkpoint (revision_count, head_seq, head_sha256), replaced atomically
# only under the exclusive lock, together with each append. DRIFT_DETECTED.json and HISTORY_TAMPERED.json are
# permanent markers: once written, nothing can append to or approve that generation again.
RECEIPTS_ROOT = "05_review/visual_receipts"
RECEIPTS_LOCK = "05_review/visual_receipts.lock"
TRANSCRIPTS_ROOT = "05_review/visual_transcripts"
REVISION_SCHEMA = "visual_receipt_revision/4"
HEAD_SCHEMA = "visual_receipt_head/1"
TRANSCRIPT_SCHEMA = "visual_adapter_transcript/1"
ATTESTATION_SCHEMA = "human_visual_attestation/2"
DRIFT_MARKER = "DRIFT_DETECTED.json"
TAMPER_MARKER = "HISTORY_TAMPERED.json"
HEAD_NAME = "HISTORY_HEAD.json"
CONTROL_FILES = frozenset({DRIFT_MARKER, TAMPER_MARKER, HEAD_NAME})
REVISION_NAME = re.compile(r"rev_(\d{4})\.json")
TRANSCRIPT_NAME = re.compile(r"05_review/visual_transcripts/(raw_visual|human_attestation)_\d{8}T\d{12}_"
                             r"[0-9a-f]{12}_[A-Za-z0-9_.-]{1,40}\.json")
INSPECTOR = re.compile(r"[A-Za-z0-9_.-]{1,40}")


def receipt_dir_rel(package: dict) -> str:
    return f"{RECEIPTS_ROOT}/{package['package_generation_id']}"


def package_bindings(package: dict) -> dict:
    """Everything a visual inspection is bound to. A revision whose bindings differ is same-generation drift."""
    return {"run_id": package["run_id"], "package_generation_id": package["package_generation_id"],
            "package_sha256": canonical_sha256(package), "bundle_sha256": package["bundle_sha256"],
            "figure_manifest_sha256": package["figure_manifest_sha256"], "fixture": package.get("fixture") is True,
            "report_sha256": {r["report_id"]: r["sha256"] for r in package["reports"]},
            "rendered_pages_sha256": recorded_pages(package)}


def _bindings_or_none(package) -> dict | None:
    """package_bindings, or None when the record is too malformed to yield one (which is itself drift)."""
    try:
        return package_bindings(package)
    except (KeyError, TypeError, AttributeError, IndexError):
        return None


@contextlib.contextmanager
def receipts_lock(run: Path, exclusive: bool = True):
    """Per-run interprocess lock (fcntl.flock) serialising every receipt read-modify-write. Every entry point that
    reads receipt history takes it exclusively, because the generation guard may have to write a marker."""
    path = safe_path(run.resolve(), RECEIPTS_LOCK, under="05_review")
    with file_lock(path, exclusive):
        yield


@contextlib.contextmanager
def file_lock(path, exclusive=True):
    path.parent.mkdir(parents=True, exist_ok=True)
    fd = os.open(path, os.O_RDWR | os.O_CREAT | os.O_NOFOLLOW, 0o644)
    try:
        import stat
        if not stat.S_ISREG(os.fstat(fd).st_mode):
            raise ValueError("nonregular lock")
        fcntl.flock(fd, fcntl.LOCK_EX if exclusive else fcntl.LOCK_SH)
        yield
    finally:
        os.close(fd)  # close releases flock, including when validation failed before locking


def write_new_json(path: Path, obj) -> None:
    """Create path exactly once: fully written to a temporary file outside the history folder, then hard-linked
    into place, which fails if the name already exists. A reader never sees a partial or replaced record."""
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp = tempfile.mkstemp(dir=path.parent.parent, prefix=f".tmp_{path.name}.")
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as fh:
            fh.write(json.dumps(obj, indent=2) + "\n")
            fh.flush()
            os.fsync(fh.fileno())
        os.link(tmp, path)
    finally:
        os.unlink(tmp)


def write_checkpoint(folder: Path, generation: str, count: int, head_sha: str, attempt_ledger) -> None:
    """Atomically replace HISTORY_HEAD.json (temporary file outside the history folder, fsync, os.replace). Only
    called under the exclusive lock, right after a verified append; never to roll the checkpoint back."""
    body = {"attempt_ledger": attempt_ledger, "schema": HEAD_SCHEMA, "package_generation_id": generation, "revision_count": count,
            "head_seq": count - 1, "head_sha256": head_sha, "updated_utc": now_utc()}
    fd, tmp = tempfile.mkstemp(dir=folder.parent, prefix=f".tmp_{generation}_{HEAD_NAME}.")
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as fh:
            fh.write(json.dumps(body, indent=2) + "\n")
            fh.flush()
            os.fsync(fh.fileno())
        os.replace(tmp, folder / HEAD_NAME)
    except BaseException:
        with contextlib.suppress(FileNotFoundError):
            os.unlink(tmp)
        raise


def write_genesis(run: Path, package: dict) -> None:
    """rev_0000 and the first checkpoint: bind this generation's receipt history to the package at packaging."""
    body = {"schema": REVISION_SCHEMA, "kind": "genesis", "seq": 0, "previous_revision_sha256": None,
            "binding": package_bindings(package), "inspection": None, "written_utc": now_utc()}
    body["revision_sha256"] = canonical_sha256(body)
    folder = safe_path(run, receipt_dir_rel(package), under="05_review")
    write_new_json(folder / "rev_0000.json", body)
    write_checkpoint(folder, package["package_generation_id"], 1, body["revision_sha256"], package.get("attempt_ledger"))


def _mark(folder: Path, marker: str, reasons: list[str], extra: dict) -> None:
    path = folder / marker
    if not path.exists():
        with contextlib.suppress(FileExistsError):
            write_new_json(path, {"detected_utc": now_utc(), "reasons": list(reasons), **extra})


def _generation_folder(run: Path, package) -> Path | None:
    """The receipt folder of the generation this package names, when that id can be identified safely."""
    generation = package.get("package_generation_id") if isinstance(package, dict) else None
    if not isinstance(generation, str) or not GENERATION_ID.fullmatch(generation):
        return None
    try:
        return safe_path(run, f"{RECEIPTS_ROOT}/{generation}", under="05_review")
    except ValueError:
        return None


def _revision_seqs(names) -> list[int]:
    return sorted(int(REVISION_NAME.fullmatch(n).group(1)) for n in names if REVISION_NAME.fullmatch(n))


def load_receipt_file(path: Path):
    """load_json_strict for a revision or the checkpoint, which must be a regular file: a symlink (dangling or not),
    directory or other special file raises ValueError and is never followed or opened."""
    if not stat.S_ISREG(path.lstat().st_mode):
        raise ValueError(f"{path.name}: not a regular file (symlinks are refused)")
    return load_json_strict(path)


def _drift_reasons(folder: Path, names, handoff: dict, package) -> list[str]:
    """Compare every readable revision's binding with the package record as it is now. Unreadable revisions are
    left to the history checks; a package too malformed to bind, or a changed HANDOFF.json package_sha256 digest,
    is drift."""
    current = _bindings_or_none(package)
    for seq in _revision_seqs(names):
        name = f"rev_{seq:04d}.json"
        try:
            rev = load_receipt_file(folder / name)
        except (OSError, ValueError):
            continue
        binding = rev.get("binding") if isinstance(rev, dict) else None
        if not isinstance(binding, dict):
            continue
        if current is None:
            return [f"{name}: the package record no longer yields a binding (malformed under the same "
                    "package_generation_id): same-generation package drift"]
        changed = sorted(k for k in set(binding) | set(current) if binding.get(k) != current.get(k))
        if handoff.get("package_sha256") != binding.get("package_sha256"):
            changed.append("HANDOFF.json package_sha256")
        if changed:
            return [f"{name} is bound to a different package record ({', '.join(changed)}): same-generation "
                    "package drift; re-package and inspect again"]
    return []


def _revision_is(folder: Path, seq: int, sha: str) -> bool:
    """rev_<seq> exists, hashes to its own revision_sha256, holds that seq and has exactly the hash sha."""
    try:
        rev = load_receipt_file(folder / f"rev_{seq:04d}.json")
    except (OSError, ValueError):
        return False
    return isinstance(rev, dict) and rev.get("seq") == seq and rev.get("revision_sha256") == sha and \
        canonical_sha256({k: v for k, v in rev.items() if k != "revision_sha256"}) == sha


def _checkpoint_reasons(folder: Path, names, handoff: dict, generation: str) -> list[str]:
    """Every revision, whatever its position, must be a readable regular file. The on-disk chain must end exactly at
    the recorded checkpoint, and the checkpoint may not be behind the revision count and head HANDOFF.json last
    recorded. Anything shorter, longer or divergent is tampering. The
    head HANDOFF.json recorded must survive as an exact ancestor: a longer chain is only an append-only extension
    if its revision at seq known - 1 is that recorded head (a forked replacement chain is not)."""
    seqs = _revision_seqs(names)
    try:
        head = load_receipt_file(folder / HEAD_NAME)
    except (OSError, ValueError) as exc:
        return [f"the receipt history checkpoint {HEAD_NAME} is missing or unreadable ({exc})"]
    if not isinstance(head, dict) or head.get("attempt_ledger") != (handoff.get("numeric_integrity") or {}).get("attempt_ledger"):
        return ["attempt ledger differs from visual checkpoint"]
    keys = ("attempt_ledger", "schema", "package_generation_id", "revision_count", "head_seq", "head_sha256", "updated_utc")
    if not _exact_keys(head, keys) or head["schema"] != HEAD_SCHEMA or head["package_generation_id"] != generation \
            or type(head["revision_count"]) is not int or head["revision_count"] < 1 \
            or head["head_seq"] != head["revision_count"] - 1 or not isinstance(head["head_sha256"], str) \
            or not HEX64.fullmatch(head["head_sha256"]):
        return [f"the receipt history checkpoint {HEAD_NAME} is malformed"]
    count, head_sha = head["revision_count"], head["head_sha256"]
    reasons = []
    for seq in seqs:
        try:
            load_receipt_file(folder / f"rev_{seq:04d}.json")
        except (OSError, ValueError) as exc:
            reasons.append(f"receipt history is unreadable: {exc}")
    if seqs != list(range(len(seqs))):
        reasons.append(f"receipt revisions are missing from the history: {seqs}")
    if len(seqs) < count:
        reasons.append(f"receipt history was shortened: the checkpoint records {count} revisions, "
                       f"{len(seqs)} remain")
    elif len(seqs) > count:
        reasons.append(f"receipt history holds {len(seqs)} revisions but the checkpoint records {count}")
    elif not _revision_is(folder, count - 1, head_sha):
        reasons.append(f"the head revision rev_{count - 1:04d}.json diverges from the checkpoint head")
    recorded = handoff.get("visual_receipt") if isinstance(handoff.get("visual_receipt"), dict) else {}
    known, known_head = recorded.get("revisions"), recorded.get("head_revision_sha256")
    if type(known) is int and known > count:
        reasons.append(f"the checkpoint was rolled back: HANDOFF.json recorded {known} revisions, the checkpoint "
                       f"{count}")
    elif type(known) is int and known >= 1 and known_head is not None and \
            not (isinstance(known_head, str) and _revision_is(folder, known - 1, known_head)):
        reasons.append(f"the head HANDOFF.json recorded (revision {known - 1}) is not an exact ancestor of the "
                       f"current chain: the history was replaced, not extended")
    return reasons


def generation_guard(run: Path, handoff: dict, package) -> list[str]:
    """Generation-level checks every entry point runs first, while holding the exclusive receipts lock and BEFORE
    package_errors(): permanent markers, same-generation drift of the binding (persisted as DRIFT_DETECTED.json
    even when the package record is also invalid) and the history checkpoint (persisted as HISTORY_TAMPERED.json;
    the checkpoint itself is never rewritten here). Returns [] when no generation can be identified safely."""
    folder = _generation_folder(run, package)
    if folder is None or not folder.is_dir():
        return []
    names = {p.name for p in folder.iterdir()}
    if DRIFT_MARKER in names:
        return ["same-generation package drift was detected earlier: this generation is closed; re-package and "
                "inspect again"]
    if TAMPER_MARKER in names:
        return ["receipt history tampering was detected earlier: this generation is closed; re-package and "
                "inspect again"]
    drift = _drift_reasons(folder, names, handoff, package)
    if drift:
        _mark(folder, DRIFT_MARKER, drift, {"package_sha256_seen": canonical_sha256(package)
                                            if isinstance(package, dict) else None})
        return drift
    tampered = _checkpoint_reasons(folder, names, handoff, package["package_generation_id"])
    if tampered:
        _mark(folder, TAMPER_MARKER, tampered, {})
        return tampered
    return []


def check_generation(run: Path) -> list[str]:
    """generation_guard under the exclusive lock: a status probe only. Callers that go on to build an inspection
    use locked_snapshot(), so they never re-read HANDOFF.json after the lock is released."""
    run = run.resolve()
    with receipts_lock(run):
        handoff, package = load_package(run)
        return generation_guard(run, handoff, package)


def locked_snapshot(run: Path, after_guard=None) -> dict:
    """Read and validate, in ONE hold of the exclusive receipts lock, everything an inspection is built from: the
    generation guard first (markers persisted), then the package record, the rendered page hashes, the whole chain
    and every earlier entry. Returns {"handoff", "package", "package_sha256", "entries"}. attest() and
    run_critic.py --visual-pages work only from this snapshot and pass its package to add_inspections(), which
    re-checks it against the file on disk under the lock and persists DRIFT_DETECTED.json on any mismatch.
    after_guard(package), when given, runs inside the same hold right after the guard (attest's terminal check).
    Raises ValueError when the history cannot be extended."""
    run = run.resolve()
    with receipts_lock(run):
        handoff, package = load_package(run)
        guard = generation_guard(run, handoff, package)
        if guard:
            raise ValueError(f"Visual receipt history cannot be extended: {guard}")
        if after_guard is not None:
            after_guard(package)
        problems = package_errors(run, package)
        if problems:
            raise ValueError(f"Package record is invalid: {problems}")
        if current_pages(run, package) != recorded_pages(package):
            raise ValueError("Rendered pages differ from the packaged page hashes; re-package before inspecting")
        entries, errors, _ = load_chain(run, package)
        if errors:
            raise ValueError(f"Visual receipt history cannot be extended: {errors}")
        errors = history_errors(run, entries, package_bindings(package), parse_utc(package["created_utc"]))
        if errors:
            raise ValueError(f"Visual receipt history does not verify: {errors}")
        return {"handoff": handoff, "package": package, "package_sha256": canonical_sha256(package),
                "entries": entries}


def persist_history_errors(run: Path, package, errors: list[str], drift: bool) -> None:
    """Close the generation permanently for a history error (caller holds the exclusive lock): DRIFT_DETECTED.json
    for binding drift, HISTORY_TAMPERED.json for any other corruption, so restoring the bytes never reopens it."""
    folder = _generation_folder(run, package)
    if not errors or folder is None or not folder.is_dir():
        return
    if drift:
        _mark(folder, DRIFT_MARKER, errors, {"package_sha256_seen": canonical_sha256(package)})
    else:
        _mark(folder, TAMPER_MARKER, errors, {})


def load_chain(run: Path, package: dict) -> tuple[list[dict], list[str], bool]:
    """(inspection entries in order, errors, drift). Any error means the history cannot be trusted: release
    blocks and nothing may be appended. drift is True for same-generation package drift. The caller holds the
    exclusive receipts lock: any error (interior corruption, a broken predecessor hash, duplicate keys, a schema
    violation, a sequence gap, an unexpected file, drift) is persisted as a permanent marker before returning."""
    entries, errors, drift = _walk_chain(run, package)
    persist_history_errors(run, package, errors, drift)
    return entries, errors, drift


def _walk_chain(run: Path, package: dict) -> tuple[list[dict], list[str], bool]:
    folder = safe_path(run, receipt_dir_rel(package), under="05_review")
    if not folder.is_dir():
        return [], ["the receipt genesis for this package generation is missing: re-package"], False
    names = sorted(p.name for p in folder.iterdir())
    errors, entries, drift = [], [], DRIFT_MARKER in names
    if drift:
        errors.append("same-generation package drift was detected earlier: re-package and inspect again")
    if TAMPER_MARKER in names:
        errors.append("receipt history tampering was detected earlier: re-package and inspect again")
    revisions = [n for n in names if n not in CONTROL_FILES]
    unexpected = [n for n in revisions if not REVISION_NAME.fullmatch(n) or (folder / n).is_symlink()
                  or not (folder / n).is_file()]
    if unexpected:
        errors.append(f"unexpected files in the receipt history: {unexpected}")
    seqs = _revision_seqs(revisions)
    if seqs != list(range(len(seqs))) or not seqs:
        errors.append(f"receipt revisions are not a contiguous sequence from rev_0000: {seqs}")
        return [], errors, drift
    expected, previous, last_written = package_bindings(package), None, None
    for seq in seqs:
        name = f"rev_{seq:04d}.json"
        try:
            rev = load_receipt_file(folder / name)
        except (OSError, ValueError) as exc:
            errors.append(f"receipt history is unreadable: {exc}")
            break
        if not isinstance(rev, dict) or rev.get("schema") != REVISION_SCHEMA:
            errors.append(f"{name} is not a {REVISION_SCHEMA} record")
            break
        if canonical_sha256({k: v for k, v in rev.items() if k != "revision_sha256"}) != rev.get("revision_sha256"):
            errors.append(f"{name} fails its hash check")
            break
        if rev.get("seq") != seq or rev.get("previous_revision_sha256") != previous:
            errors.append(f"{name} breaks the hash chain or the sequence order")
            break
        binding = rev.get("binding") if isinstance(rev.get("binding"), dict) else {}
        changed = sorted(k for k in expected if binding.get(k) != expected[k])
        if changed:
            errors.append(f"{name} is bound to a different package record ({', '.join(changed)}): same-generation "
                          "package drift; re-package and inspect again")
            drift = True
            break
        written = parse_utc(rev.get("written_utc"))
        if written is None or (last_written is not None and written < last_written):
            errors.append(f"{name} has a missing or non-monotonic written_utc")
            break
        last_written, previous = written, rev["revision_sha256"]
        entry = rev.get("inspection")
        if seq == 0:
            if rev.get("kind") != "genesis" or entry is not None:
                errors.append("rev_0000 is not a genesis record")
                break
            continue
        if rev.get("kind") != "inspection" or not isinstance(entry, dict) or entry.get("seq") != seq or \
                entry.get("inspection_id") != f"{package['package_generation_id'][:12]}-{seq}":
            errors.append(f"{name} does not hold inspection {seq} of this generation")
            break
        entries.append(entry)
    return entries, errors, drift


def receipt_entries(run: Path) -> tuple[list[dict], list[str]]:
    """(entries, errors) of the current generation's history. The generation guard runs first under the exclusive
    lock: drift or tampering is persisted and returned as errors, never dropped."""
    run = run.resolve()
    with receipts_lock(run):
        handoff, package = load_package(run)
        errors = generation_guard(run, handoff, package)
        if errors:
            return [], errors
        entries, errors, _ = load_chain(run, package)
        return entries, errors


# ---------------------------------------------------------------------- shared visual-review parsing (stdlib)
def visual_review_schema(prior_fail_ids) -> dict:
    """JSON schema the adapter output must match (sent to adapters; parse_visual_review enforces the same rules)."""
    prior = {"type": "object", "additionalProperties": False, "required": ["inspection_id", "resolved", "note"],
             "properties": {"inspection_id": {"type": "string"}, "resolved": {"type": "boolean"},
                            "note": {"type": "string"}}}
    if prior_fail_ids:
        prior["properties"]["inspection_id"]["enum"] = list(prior_fail_ids)
    return {
        "$schema": "https://json-schema.org/draft/2020-12/schema", "type": "object", "additionalProperties": False,
        "required": ["verdict", "pages", "prior_failures"],
        "properties": {
            "verdict": {"type": "string", "enum": [PASS, FAIL]},
            "pages": {"type": "array", "items": {
                "type": "object", "additionalProperties": False, "required": ["page", "verdict", "issues"],
                "properties": {"page": {"type": "string"}, "verdict": {"type": "string", "enum": [PASS, FAIL]},
                               "issues": {"type": "array", "items": {"type": "string"}}}}},
            "prior_failures": {"type": "array", "items": prior, "maxItems": len(prior_fail_ids),
                               "minItems": len(prior_fail_ids)},
        },
    }


def _exact_keys(obj, keys) -> bool:
    return isinstance(obj, dict) and set(obj) == set(keys)


def parse_visual_review(raw: str, pages: dict, open_fail_ids) -> tuple[str, list[str], list[str], list[str]]:
    """(verdict, findings, resolves, errors) from a vision adapter transcript. Anything malformed, incomplete or
    not covering exactly these pages is INVALID. Used when recording and again at every verify."""
    fail_ids = list(open_fail_ids)
    cleaned = (raw or "").strip()
    if cleaned.startswith("```"):
        lines = cleaned.splitlines()
        cleaned = "\n".join(lines[1:-1] if lines[-1].strip().startswith("```") else lines[1:]).strip()
    try:
        parsed = json.loads(cleaned, object_pairs_hook=_no_duplicate_keys)
    except ValueError as exc:
        return "INVALID", [], [], [f"Malformed JSON output: {exc}"]
    if not _exact_keys(parsed, ("verdict", "pages", "prior_failures")):
        return "INVALID", [], [], ["output must have exactly verdict, pages and prior_failures"]
    if parsed["verdict"] not in (PASS, FAIL) or not isinstance(parsed["pages"], list) or \
            not isinstance(parsed["prior_failures"], list):
        return "INVALID", [], [], ["verdict must be PASS or FAIL; pages and prior_failures must be lists"]
    for item in parsed["pages"]:
        if not _exact_keys(item, ("page", "verdict", "issues")) or not isinstance(item["page"], str) or \
                item["verdict"] not in (PASS, FAIL) or not isinstance(item["issues"], list) or \
                not all(isinstance(i, str) for i in item["issues"]):
            return "INVALID", [], [], ["each page needs exactly page, verdict (PASS|FAIL) and issues (strings)"]
    for item in parsed["prior_failures"]:
        if not _exact_keys(item, ("inspection_id", "resolved", "note")) or item["inspection_id"] not in fail_ids \
                or not isinstance(item["resolved"], bool) or not isinstance(item["note"], str):
            return "INVALID", [], [], ["each prior failure needs exactly a known inspection_id, resolved and note"]
    seen = [item["page"].removeprefix("pages/") for item in parsed["pages"]]
    if sorted(seen) != sorted(pages):
        return "INVALID", [], [], [f"Reviewed pages {sorted(seen)} differ from the rendered pages {sorted(pages)}"]
    findings = [f"{item['page']}: {issue}" for item in parsed["pages"] for issue in item["issues"]]
    page_fail = any(item["verdict"] == FAIL for item in parsed["pages"])
    addressed = [p["inspection_id"] for p in parsed["prior_failures"]]
    if sorted(addressed) != sorted(fail_ids):
        return "INVALID", findings, [], ["prior_failures must address every unresolved earlier failure once"]
    resolved = {p["inspection_id"]: p["resolved"] for p in parsed["prior_failures"]}
    if parsed["verdict"] == PASS and (page_fail or not all(resolved.values())):
        return "INVALID", findings, [], ["PASS with a failing page or an unresolved earlier failure"]
    return parsed["verdict"], findings, (fail_ids if parsed["verdict"] == PASS else []), []


def review_text(pages: dict, verdict: str = PASS, open_fail_ids=(), issues=None) -> str:
    """A well-formed adapter transcript (tests and demos; real adapters produce this from the schema)."""
    issues = issues or {}
    return json.dumps({"verdict": verdict,
                       "pages": [{"page": key, "verdict": FAIL if issues.get(key) else PASS,
                                  "issues": list(issues.get(key, []))} for key in sorted(pages)],
                       "prior_failures": [{"inspection_id": i, "resolved": verdict == PASS, "note": "rechecked"}
                                          for i in open_fail_ids]})


ATTESTATION_KEYS = ("schema", "run_id", "inspector", "user", "tty", "package_generation_id", "package_sha256",
                    "report_sha256", "reviewed_pages", "verdict", "resolves", "open_failures_at_review",
                    "confirmation", "notes", "attested_utc")


def tty_evidence_errors(tty, fixture: bool) -> list[str]:
    """A live package needs real terminal evidence: interactive True, stdin AND stdout attached to a terminal and
    a named tty device. Only a fixture package (never releasable as live) accepts the explicit test override."""
    if not _exact_keys(tty, ("interactive", "stdin_isatty", "stdout_isatty", "tty_name")) or \
            tty["interactive"] is not True:
        return ["attestation lacks the interactive terminal record"]
    if fixture:
        if not all(isinstance(tty[k], bool) for k in ("stdin_isatty", "stdout_isatty")) or \
                not (tty["tty_name"] is None or isinstance(tty["tty_name"], str)):
            return ["attestation terminal record is malformed"]
        return []
    if tty["stdin_isatty"] is not True or tty["stdout_isatty"] is not True or \
            not isinstance(tty["tty_name"], str) or not tty["tty_name"].strip():
        return ["attestation terminal record is contradictory: a live package needs stdin and stdout on a named "
                "terminal (stdin_isatty, stdout_isatty, tty_name)"]
    return []


def parse_attestation(raw: str, bindings: dict, open_fail_ids, entry: dict | None = None
                      ) -> tuple[str, list[str], list[str], list[str], dict]:
    """(verdict, findings, resolves, errors, reviewed pages) from a structured human attestation record. With
    entry, the record's inspector and attested_utc must equal the receipt entry's inspector and inspected_at_utc."""
    try:
        record = json.loads(raw, object_pairs_hook=_no_duplicate_keys)
    except ValueError as exc:
        return "INVALID", [], [], [f"malformed attestation: {exc}"], {}
    if not _exact_keys(record, ATTESTATION_KEYS) or record["schema"] != ATTESTATION_SCHEMA:
        return "INVALID", [], [], [f"attestation must be a {ATTESTATION_SCHEMA} record with exactly "
                                   f"{ATTESTATION_KEYS}"], {}
    errors, pages = tty_evidence_errors(record["tty"], bindings.get("fixture") is True), record["reviewed_pages"]
    if not isinstance(record["inspector"], str) or not record["inspector"].strip() or \
            not isinstance(record["user"], str) or not record["user"].strip() or not isinstance(record["notes"], str):
        errors.append("attestation needs a named inspector, user and notes")
    for key in ("run_id", "package_generation_id", "package_sha256", "report_sha256"):
        if record[key] != bindings[key]:
            errors.append(f"attestation {key} does not match the package")
    if pages != bindings["rendered_pages_sha256"]:
        errors.append("attestation did not cover exactly the rendered pages of the package")
    if record["verdict"] not in (PASS, FAIL) or parse_utc(record["attested_utc"]) is None:
        errors.append("attestation verdict must be PASS or FAIL with a zoned attested_utc")
    if entry is not None and (record["inspector"] != entry.get("inspector")
                              or record["attested_utc"] != entry.get("inspected_at_utc")):
        errors.append("attestation inspector or attested_utc differs from the receipt entry")
    if sorted(record["open_failures_at_review"] or []) != sorted(open_fail_ids):
        errors.append("attestation open failures differ from the receipt entry")
    want = sorted(open_fail_ids) if record["verdict"] == PASS else []
    if sorted(record["resolves"] or []) != want:
        errors.append("a PASS attestation must resolve every open failure; a FAIL resolves none")
    if not isinstance(pages, dict) or record["confirmation"] != canonical_sha256(pages)[:8]:
        errors.append("attestation confirmation does not match the reviewed pages")
    if errors:
        return "INVALID", [], [], errors, {}
    return record["verdict"], ([record["notes"]] if record["notes"] else []), want, [], pages


TRANSCRIPT_KEYS = ("schema", "run_id", "package_generation_id", "package_sha256", "reviewed_pages_sha256",
                   "inspector", "adapter", "visual_mode", "open_failures_at_review", "rc", "stderr",
                   "recorded_utc", "raw_output")


def transcript_record(package: dict, inspector: str, adapter: str, mode: str, pages: dict, raw: str,
                      open_fail_ids=(), rc: int = 0, stderr: str = "") -> dict:
    """The invocation record run_critic.py --visual-pages persists for one adapter call: the adapter's raw output
    together with the sealed package it was shown (run_id, generation, canonical package digest) and the exact
    page-path -> SHA-256 mapping of the images it received."""
    return {"schema": TRANSCRIPT_SCHEMA, "run_id": package["run_id"],
            "package_generation_id": package["package_generation_id"], "package_sha256": canonical_sha256(package),
            "reviewed_pages_sha256": dict(sorted(pages.items())), "inspector": inspector, "adapter": adapter,
            "visual_mode": mode, "open_failures_at_review": list(open_fail_ids), "rc": int(rc),
            "stderr": (stderr or "")[:400], "recorded_utc": now_utc(), "raw_output": raw or ""}


def transcript_errors(record, bindings: dict, entry: dict) -> list[str]:
    """Check an adapter invocation record against the SEALED package (not the receipt entry's own copy): run_id,
    generation, canonical package digest, and every reviewed page hash equal to the packaged rendered page hash.
    The record must also describe exactly the receipt entry (inspector, adapter, mode, pages, open failures, time)."""
    if not _exact_keys(record, TRANSCRIPT_KEYS) or record["schema"] != TRANSCRIPT_SCHEMA:
        return [f"transcript is not a {TRANSCRIPT_SCHEMA} invocation record bound to the package"]
    errors = []
    for key in ("run_id", "package_generation_id", "package_sha256"):
        if not isinstance(record[key], str) or not record[key] or record[key] != bindings[key]:
            errors.append(f"transcript {key} does not match the sealed package")
    reviewed, rendered = record["reviewed_pages_sha256"], bindings["rendered_pages_sha256"]
    images = entry.get("images_sha256") or {}
    if not isinstance(reviewed, dict) or (images and not reviewed) or any(
            not isinstance(sha, str) or rendered.get(page) != sha for page, sha in reviewed.items()):
        errors.append("transcript reviewed_pages_sha256 is not the exact rendered page hashes of the sealed package")
    elif reviewed != images:
        errors.append("transcript reviewed pages differ from the receipt entry")
    for key, entry_key in (("inspector", "inspector"), ("adapter", "adapter"), ("visual_mode", "visual_mode"),
                           ("open_failures_at_review", "open_failures_at_review"),
                           ("recorded_utc", "inspected_at_utc")):
        if record[key] != entry.get(entry_key):
            errors.append(f"transcript {key} differs from the receipt entry")
    if type(record["rc"]) is not int or not isinstance(record["raw_output"], str) or \
            not isinstance(record["stderr"], str):
        errors.append("transcript rc, stderr or raw_output is malformed")
    return errors


def sees_images(adapter, visual_mode, images_sha256) -> bool:
    return (visual_mode == "images" and isinstance(images_sha256, dict) and bool(images_sha256)
            and (adapter in VISION_ADAPTERS or adapter == HUMAN))


def _save_transcript(run: Path, kind: str, inspector: str, text: str) -> dict:
    if not INSPECTOR.fullmatch(inspector or ""):
        raise ValueError(f"inspector name {inspector!r} must match {INSPECTOR.pattern}")
    run = run.resolve()
    name = f"{kind}_{datetime.now(timezone.utc):%Y%m%dT%H%M%S%f}_{uuid.uuid4().hex[:12]}_{inspector}.json"
    path = safe_path(run, f"{TRANSCRIPTS_ROOT}/{name}", under="05_review")
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "x", encoding="utf-8") as fh:
        fh.write(text)
    return {"source_review": f"{TRANSCRIPTS_ROOT}/{name}", "source_review_sha256": sha256_file(path)}


def save_review(run: Path, inspector: str, text: str) -> dict:
    """Write raw text as an adapter transcript once (never overwritten). Tests use it to model forgeries; real
    inspections go through adapter_inspection, which persists a bound invocation record."""
    return _save_transcript(run, "raw_visual", inspector, text)


def inspection(inspector: str, adapter: str, visual_mode: str, images_sha256: dict, verdict: str,
               findings=(), *, resolves=(), open_failures=(), **detail) -> dict:
    """One inspector's entry. A text-only adapter is recorded but can never satisfy visual inspection."""
    if verdict not in VERDICTS:
        raise ValueError(f"verdict must be one of {sorted(VERDICTS)}, not {verdict!r}")
    can = sees_images(adapter, visual_mode, images_sha256)
    return {"inspector": inspector, "adapter": adapter, "visual_mode": visual_mode,
            "can_satisfy_visual_inspection": can,
            "images_sha256": dict(sorted(images_sha256.items())) if can else {},
            "verdict": verdict if can else TEXT_ONLY, "reported_verdict": verdict,
            "findings": [str(f) for f in findings], "resolves": list(resolves) if can and verdict == PASS else [],
            "open_failures_at_review": list(open_failures) if can else [],
            "inspected_at_utc": now_utc(), **detail}


def adapter_inspection(run: Path, name: str, adapter: str, mode: str, pages: dict, raw: str, open_fail_ids=(),
                       *, rc: int = 0, stderr: str = "", package: dict | None = None, **detail) -> dict:
    """Persist an adapter's invocation record (transcript_record: raw output bound to the sealed package and the
    exact page hashes shown) and build its entry by parsing that record, through parse_visual_review (the same
    parse verify repeats). Text-only adapters and failed calls are recorded but never count."""
    package = load_package(run)[1] if package is None else package
    if mode != "images" or adapter not in VISION_ADAPTERS:
        record = transcript_record(package, name, adapter, mode, {}, raw, (), rc, stderr)
        saved = _save_transcript(run, "raw_visual", name, json.dumps(record, indent=2) + "\n")
        return inspection(name, adapter, mode, {}, "INVALID", ["text-only adapter: page images were not shown"],
                          **detail, **saved, inspected_at_utc=record["recorded_utc"])
    record = transcript_record(package, name, adapter, mode, pages, raw, open_fail_ids, rc, stderr)
    saved = _save_transcript(run, "raw_visual", name, json.dumps(record, indent=2) + "\n")
    if rc != 0:
        verdict, findings, resolves, errors = "INVALID", [], [], [f"Process exited with rc={rc}: {stderr[:200]}"]
    else:
        verdict, findings, resolves, errors = parse_visual_review(raw, pages, open_fail_ids)
    return inspection(name, adapter, mode, pages, verdict, findings, resolves=resolves, open_failures=open_fail_ids,
                      validation_errors=errors, **detail, **saved, inspected_at_utc=record["recorded_utc"])


def entry_errors(run: Path, entry: dict, prior: list[dict], bindings: dict, used: set) -> list[str]:
    """Re-derive one inspection from its saved transcript or attestation record and require exact equality."""
    iid = entry.get("inspection_id") or entry.get("inspector")
    rel = entry.get("source_review")
    if not isinstance(rel, str) or not TRANSCRIPT_NAME.fullmatch(rel):
        return [f"{iid}: transcript path {rel!r} is not a canonical {TRANSCRIPTS_ROOT}/ record"]
    if rel in used:
        return [f"{iid}: transcript {rel} is reused by another inspection"]
    used.add(rel)
    try:
        path = safe_path(run, rel, under="05_review")
    except ValueError as exc:
        return [f"{iid}: transcript {exc}"]
    if not path.is_file() or sha256_file(path) != entry.get("source_review_sha256"):
        return [f"{iid}: saved transcript is missing or changed"]
    try:
        raw = path.read_text(encoding="utf-8")
    except (OSError, UnicodeDecodeError) as exc:
        return [f"{iid}: transcript unreadable ({exc})"]
    adapter, mode, pages = entry.get("adapter"), entry.get("visual_mode"), entry.get("images_sha256")
    can = sees_images(adapter, mode, pages)
    if entry.get("can_satisfy_visual_inspection") is not can:
        return [f"{iid}: can_satisfy_visual_inspection does not match the adapter and images"]
    if adapter == HUMAN:
        if not rel.startswith(f"{TRANSCRIPTS_ROOT}/human_attestation_"):
            return [f"{iid}: a human inspection needs a human attestation record"]
        record = None
    else:
        if not rel.startswith(f"{TRANSCRIPTS_ROOT}/raw_visual_"):
            return [f"{iid}: an adapter inspection needs an adapter transcript"]
        try:
            record = json.loads(raw, object_pairs_hook=_no_duplicate_keys)
        except ValueError:
            record = None
        problems = transcript_errors(record, bindings, entry)
        if problems:
            return [f"{iid}: adapter transcript binding does not verify: {problems}"]
    if not can:
        if entry.get("verdict") != TEXT_ONLY or entry.get("resolves") or entry.get("images_sha256"):
            return [f"{iid}: a text-only or image-less inspection must be NOT_APPLICABLE_TEXT_ONLY"]
        return []
    open_ids = list(entry.get("open_failures_at_review") or [])
    earlier_fails = {e["inspection_id"] for e in prior
                     if sees_images(e.get("adapter"), e.get("visual_mode"), e.get("images_sha256"))
                     and e.get("verdict") == FAIL and e.get("images_sha256") == pages}
    if not set(open_ids) <= earlier_fails:
        return [f"{iid}: open_failures_at_review names failures that are not earlier FAILs on these pages"]
    if adapter == HUMAN:
        verdict, findings, resolves, errors, seen = parse_attestation(raw, bindings, open_ids, entry)
        if seen and seen != pages:
            errors = errors + ["attestation pages differ from the receipt entry"]
        if errors:
            return [f"{iid}: human attestation record does not verify: {errors}"]
    elif record["rc"] != 0:
        verdict, findings, resolves = "INVALID", [], []
    else:
        verdict, findings, resolves, _ = parse_visual_review(record["raw_output"], record["reviewed_pages_sha256"],
                                                             open_ids)
    if (verdict, findings, resolves) != (entry.get("reported_verdict"), entry.get("findings"),
                                         entry.get("resolves")) or entry.get("verdict") != verdict:
        return [f"{iid}: receipt entry does not match its re-parsed transcript (verdict {verdict}, "
                f"receipt {entry.get('verdict')}/{entry.get('reported_verdict')})"]
    return []


def history_errors(run: Path, entries: list[dict], bindings: dict, created) -> list[str]:
    errors, used = [], set()
    for i, entry in enumerate(entries):
        errors += entry_errors(run, entry, entries[:i], bindings, used)
        stamp = parse_utc(entry.get("inspected_at_utc"))
        if stamp is None or stamp < created:
            errors.append(f"{entry.get('inspection_id')}: inspection predates the package (stale)")
    return errors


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


def add_inspections(run: Path, new: list[dict], *, expected_package_sha256: str | None = None,
                    expected_package: dict | None = None) -> dict:
    """Append inspections to the current generation's history under the exclusive receipts lock. expected_package
    (the locked_snapshot package the inspection was built from) or expected_package_sha256 is compared with the
    record on disk first: a mismatch is drift and is persisted as DRIFT_DETECTED.json in the snapshot's generation
    before failing, even when the record now names another existing generation (which the generation guard closes
    too if it drifted). The generation guard runs next (drift and checkpoint, persisted as permanent markers). Then
    the package record, the whole existing chain and every earlier entry are re-verified: broken, unreadable,
    shortened or drifted history is never extended. Each revision is created exclusively, then the checkpoint
    advances. Nothing is overwritten."""
    run = run.resolve()
    if expected_package is not None:
        expected_package_sha256 = canonical_sha256(expected_package)
    with receipts_lock(run):
        handoff, package = load_package(run)
        if expected_package_sha256 is not None and (canonical_sha256(package) != expected_package_sha256
                                                    or handoff.get("package_sha256") != expected_package_sha256):
            reasons = ["the package record on disk differs from the lock-verified snapshot the inspection was "
                       "built from: same-generation package drift; re-package and inspect again"]
            folder = _generation_folder(run, expected_package if expected_package is not None else package)
            if folder is not None and folder.is_dir():
                _mark(folder, DRIFT_MARKER, reasons, {"package_sha256_seen": canonical_sha256(package)})
            generation_guard(run, handoff, package)      # also closes a swapped-in generation that now drifts
            raise ValueError(f"Visual receipt history cannot be extended: {reasons}")
        guard = generation_guard(run, handoff, package)
        if guard:
            raise ValueError(f"Visual receipt history cannot be extended: {guard}")
        problems = package_errors(run, package)
        if problems:
            raise ValueError(f"Package record is invalid: {problems}")
        if current_pages(run, package) != recorded_pages(package):
            raise ValueError("Rendered pages differ from the packaged page hashes; re-package before inspecting")
        entries, errors, _ = load_chain(run, package)
        if errors:
            raise ValueError(f"Visual receipt history cannot be extended: {errors}")
        bindings, created = package_bindings(package), parse_utc(package["created_utc"])
        errors = history_errors(run, entries, bindings, created)
        if errors:
            raise ValueError(f"Visual receipt history does not verify: {errors}")
        folder = safe_path(run, receipt_dir_rel(package), under="05_review")
        head = load_json_strict(folder / f"rev_{len(entries):04d}.json")["revision_sha256"]
        used = {e["source_review"] for e in entries}
        for item in new:
            entry = dict(item)
            seq = len(entries) + 1
            entry["seq"], entry["inspection_id"] = seq, f"{package['package_generation_id'][:12]}-{seq}"
            problems = entry_errors(run, entry, entries, bindings, used)
            if problems:
                raise ValueError(f"{entry.get('inspector')}: inspection does not match its saved transcript: "
                                 f"{problems}")
            body = {"schema": REVISION_SCHEMA, "kind": "inspection", "seq": seq, "previous_revision_sha256": head,
                    "binding": bindings, "inspection": entry, "written_utc": now_utc()}
            body["revision_sha256"] = canonical_sha256(body)
            write_new_json(folder / f"rev_{seq:04d}.json", body)
            write_checkpoint(folder, package["package_generation_id"], seq + 1, body["revision_sha256"], package.get("attempt_ledger"))
            entries.append(entry)
            head = body["revision_sha256"]
        handoff_path = safe_path(run, HANDOFF_REL, under="final_handoff")
        handoff = read_json(handoff_path)
        receipt = dict(handoff.get("visual_receipt") or {})
        receipt.update(revisions=len(entries) + 1, head_revision_sha256=head)
        handoff["visual_receipt"] = receipt
        write_json(handoff_path, handoff)
        return {"package_generation_id": package["package_generation_id"], "head_revision_sha256": head,
                "inspections": entries}


# ----------------------------------------------------------------------------------------------- evaluation
def project_root_of(run: Path) -> Path:
    run = run.resolve()
    return run.parent.parent if run.parent.name == "runs" else Path(__file__).resolve().parents[1]


def verify_numeric_package(run, package, gate):
    from data_forensics import require
    from numeric_report import verify_reports
    require(package["reports"] and package["attempt_ledger"] == gate["numeric_integrity"]["attempt_ledger"],
            "missing reports or stale attempt binding")
    specs = []
    for report in package["reports"]:
        path = safe_path(run, report["path"], under="final_handoff")
        require(path.parent == run.resolve()/"final_handoff" and sha256_file(path) == report["sha256"],
                "changed report")
        specs.append(dict(report, file=path.name))
    verify_reports(run, run/"final_handoff", specs)


def scientific_errors(run: Path, package: dict, approved=()) -> list[str]:
    """Re-run the complete scientific gate verification (gate_verify.verify_gate) at release time: canonical latest
    round, both reviewers, explicit fixture flags, reviewed evidence bytes, Tier A reports and Stage 3 parents. The
    Stage 4 claim audit is re-run whatever the gate said, so neither failure hides the other; approved is HANDOFF.json's
    approved_scientific_claims."""
    import gate_verify
    errors = gate_record_errors(run, package)
    try:
        errors += gate_verify.release_claim_errors(run, fixture=package.get("fixture") is True, approved=approved or ())
    except (OSError, ValueError, KeyError, TypeError, AttributeError) as exc:
        errors.append(f"interpreted claims cannot be verified: {exc}")
    return errors


def gate_record_errors(run: Path, package: dict) -> list[str]:
    """scientific_errors without the claim audit: the gate record, its numeric integrity and its package bindings."""
    import gate_verify
    record = package["scientific_gate_record"]
    try:
        gate = gate_verify.verify_gate(run, record.get("stage"), fixture=package.get("fixture") is True,
                                       project_root=project_root_of(run))
    except (OSError, ValueError, KeyError, TypeError, AttributeError) as exc:
        return [f"scientific gate no longer verifies: {exc}"]
    errors = []
    canonical = f"05_review/critic_gate_{record.get('stage')}_r{gate['round']}.json"
    if record.get("path") != canonical or record.get("round") != gate["round"]:
        errors.append(f"the package was sealed against {record.get('path')}, not the latest gate record {canonical}")
    if gate.get("numeric_integrity") != read_json(run / HANDOFF_REL).get("numeric_integrity"):
        errors.append("numeric integrity binding changed in HANDOFF.json")
    if gate.get("numeric_integrity"):
        import data_forensics
        try:
            verify_numeric_package(run, package, gate)
        except data_forensics.ERRORS as exc:
            errors.append(f"numeric disclosure verification failed: {exc}")
    if gate.get("bundle_sha256") != package.get("bundle_sha256"):
        errors.append("bundle_sha256 differs from the verified scientific gate")
    return errors


def page_decode_errors(run: Path, package: dict) -> list[str]:
    """Every current rendered page must still genuinely decode (png_errors), whatever its hash."""
    return [f"{r['report_id']}/{e}" for r in package["reports"]
            for page in sorted(safe_path(run, r["rendered_pages"]["dir"], under="05_review").glob("*.png"))
            for e in png_errors(page)]


def _evaluate(run: Path) -> dict:
    """Derive the state; the caller holds the exclusive receipts lock (the generation guard may write a marker)."""
    handoff, package = load_package(run)
    reasons, stored = [], {k: handoff.get(k) for k in ("release_status", "visual_inspection", "status")}
    guard = generation_guard(run, handoff, package)
    problems = package_errors(run, package)
    gate_status = gate_errors(run, package)[1] if not problems else None
    visual, receipt_status, receipt_sha = PENDING, "ABSENT", None
    render, drift, science, revisions = "FAILED", [], [], None
    folder = _generation_folder(run, package)
    closed_by_drift = bool(guard) and folder is not None and (folder / DRIFT_MARKER).is_file()
    if guard:
        reasons += guard
        receipt_status = "INVALIDATED" if closed_by_drift else "TAMPERED"
    if problems:
        reasons += problems
    else:
        recorded, current = recorded_pages(package), current_pages(run, package)
        undecodable = page_decode_errors(run, package)
        render = "COMPLETE" if set(current) == set(recorded) and not undecodable else "FAILED"
        if set(current) != set(recorded):
            reasons.append(f"rendered pages missing or added: {sorted(set(current) ^ set(recorded))}")
        if undecodable:
            reasons.append(f"rendered pages do not decode: {undecodable}")
        changed = sorted(k for k in recorded if current.get(k) != recorded[k])
        if changed:
            reasons.append(f"rendered pages changed since packaging: {changed}")
        drift = artifact_drift(run, package)
        if drift:
            reasons.append(f"packaged artifacts changed or appeared since packaging: {drift}")
        science = scientific_errors(run, package, handoff.get("approved_scientific_claims"))
        reasons += science
        known = (handoff.get("visual_receipt") or {}).get("revisions")
        if guard:
            revisions = known
        else:
            entries, chain_errors, drift_found = load_chain(run, package)     # persists its own markers
            revisions = known if chain_errors else len(entries) + 1
            if not chain_errors and type(known) is int and revisions < known:
                chain_errors = [f"receipt history was shortened: {known} revisions were recorded, {revisions} remain"]
                revisions = known
            if chain_errors:
                receipt_status = "INVALIDATED" if drift_found else "TAMPERED"
                reasons += chain_errors
            else:
                head = safe_path(run, receipt_dir_rel(package), under="05_review") / f"rev_{len(entries):04d}.json"
                receipt_sha = load_json_strict(head)["revision_sha256"]
                bad = history_errors(run, entries, package_bindings(package), parse_utc(package["created_utc"]))
                if bad:
                    receipt_status = "TAMPERED"
                    reasons += bad
                elif changed:
                    receipt_status = "INVALIDATED"
                    reasons.append("visual receipt is bound to different page hashes than the rendered pages")
                elif not entries:
                    reasons.append("no visual inspection is recorded yet")
                else:
                    qualifying, open_fails = unresolved_failures(entries, current)
                    if open_fails:
                        visual, receipt_status = FAIL, "FAILED"
                        reasons.append("unresolved visual FAIL from " + ", ".join(
                            f"{f['inspector']} ({f['inspection_id']})" for f in open_fails))
                    elif any(e["verdict"] == PASS for e in qualifying):
                        visual, receipt_status = PASS, "VALID"
                    else:
                        receipt_status = "NO_QUALIFYING_INSPECTION"
                        reasons.append("no inspector that saw every rendered page reported PASS (text-only "
                                       "adapters cannot satisfy visual inspection)")
    fixture = package.get("fixture") is True if isinstance(package, dict) else False
    if problems:
        release = "BLOCKED_PACKAGE_INVALID"
    elif render != "COMPLETE":
        release = "BLOCKED_RENDER_FAILED"
    elif drift:
        release = "BLOCKED_ARTIFACT_CHANGED"
    elif science:
        release = "BLOCKED_SCIENTIFIC_GATE"
    elif visual != PASS:
        release = BLOCKED
    elif fixture:
        release = FIXTURE_ONLY
    elif gate_status != "PASS":
        release = "BLOCKED_SCIENTIFIC_GATE"
    else:
        release = APPROVED
    path = receipt_dir_rel(package) if folder is not None else RECEIPTS_ROOT
    state = {"scientific_gate": gate_status, "render_status": render, "visual_inspection": visual,
             "release_status": release, "fixture": fixture,
             "visual_receipt": {"status": receipt_status, "head_revision_sha256": receipt_sha, "path": path,
                                "revisions": None if problems else revisions, "reasons": reasons}}
    state["status"] = FIXTURE_ONLY if fixture else release
    state["stale_handoff"] = any(stored[k] is not None and stored[k] != state[k] for k in stored)
    return state


def evaluate(run: Path) -> dict:
    """Derive the release state from the files on disk. Never trusts a status stored in HANDOFF.json. Takes the
    exclusive receipts lock because the generation guard persists drift or tampering the moment it is seen."""
    run = run.resolve()
    with receipts_lock(run):
        return _evaluate(run)


def apply(run: Path) -> dict:
    """Write the derived state into the mutable HANDOFF.json keys. Never touches the package record, any packaged
    artifact or the receipt checkpoint, so nothing can be re-baselined here. The recorded revision count and head
    never move backwards, so a rolled-back history stays detectable."""
    run = run.resolve()
    with receipts_lock(run):
        state = _evaluate(run)
        path = safe_path(run, HANDOFF_REL, under="final_handoff")
        handoff = read_json(path)
        before = handoff.get("visual_receipt") if isinstance(handoff.get("visual_receipt"), dict) else {}
        handoff.update({k: state[k] for k in STATE_KEYS if k in state})
        receipt = dict(handoff["visual_receipt"])
        if type(before.get("revisions")) is int and not (type(receipt.get("revisions")) is int
                                                          and receipt["revisions"] >= before["revisions"]):
            receipt["revisions"] = before["revisions"]
        if receipt.get("head_revision_sha256") is None and before.get("head_revision_sha256"):
            receipt["head_revision_sha256"] = before["head_revision_sha256"]
        handoff["visual_receipt"] = receipt
        handoff["release_checked_at_utc"] = now_utc()
        write_json(path, handoff)
    state["stale_handoff"] = False
    return state


def _tty_name() -> str | None:
    try:
        return os.ttyname(sys.stdin.fileno())
    except (OSError, ValueError, AttributeError):
        return None


def _isatty(stream) -> bool:
    try:
        return stream.isatty() is True
    except (AttributeError, ValueError, OSError):
        return False


def terminal_record() -> dict:
    """What the process can prove about its terminal right now."""
    stdin, stdout, name = _isatty(sys.stdin), _isatty(sys.stdout), _tty_name()
    return {"interactive": stdin and stdout and bool(name), "stdin_isatty": stdin, "stdout_isatty": stdout,
            "tty_name": name}


def attest(run: Path, inspector: str, verdict: str, notes: str, ask=input, interactive: bool | None = None) -> dict:
    """Record a human visual inspection as a structured attestation record (re-verified at every check).

    The generation guard runs first, so drift or tampering is persisted even when the call is then refused. A live
    package needs real terminal evidence (stdin and stdout on a named tty): agents and scripts cannot attest.
    interactive=True is an explicit test override honoured for fixture packages only; interactive=False refuses."""
    if verdict not in (PASS, FAIL):
        raise ValueError("verdict must be PASS or FAIL")
    run = run.resolve()
    tty = terminal_record()

    def require_terminal(package: dict) -> None:
        fixture = package.get("fixture") is True if isinstance(package, dict) else False
        if interactive is False or not (tty["interactive"] or (fixture and interactive is True)):
            raise PermissionError("Human attestation needs an interactive terminal (stdin and stdout on a named "
                                  "tty). Agents and scripts cannot attest; the orchestrator uses run_critic.py "
                                  "--visual-pages for an adapter inspection.")
    # One lock hold: guard first (markers persisted), then the terminal check, then package, pages and history.
    # HANDOFF.json is never re-read unlocked; add_inspections re-checks this snapshot against disk.
    snapshot = locked_snapshot(run, after_guard=require_terminal)
    package, entries = snapshot["package"], snapshot["entries"]
    if not tty["interactive"]:
        tty = dict(tty, interactive=True)            # fixture-only override, visible in the record
    pages = recorded_pages(package)
    open_fails = unresolved_failures(entries, pages)[1]
    digest = canonical_sha256(pages)
    print(f"Package {package['package_generation_id']} ({package['run_id']}), rendered pages:")
    for name, sha in pages.items():
        print(f"  {name}  sha256 {sha}")
    for fail in open_fails:
        print(f"  UNRESOLVED FAIL {fail['inspection_id']} by {fail['inspector']}: {'; '.join(fail['findings'])}")
    typed = ask(f"Inspect every page above{' and each failure' if open_fails else ''}. To confirm, type the first "
                f"8 characters of {digest}: ").strip()
    if typed != digest[:8]:
        raise PermissionError("Confirmation did not match; nothing recorded")
    bindings = package_bindings(package)
    open_ids = [f["inspection_id"] for f in open_fails]
    resolves = open_ids if verdict == PASS else []
    import getpass
    record = {"schema": ATTESTATION_SCHEMA, "run_id": bindings["run_id"], "inspector": inspector,
              "user": getpass.getuser(), "tty": tty,
              "package_generation_id": bindings["package_generation_id"], "package_sha256": bindings["package_sha256"],
              "report_sha256": bindings["report_sha256"], "reviewed_pages": pages, "verdict": verdict,
              "resolves": resolves, "open_failures_at_review": open_ids, "confirmation": typed, "notes": notes or "",
              "attested_utc": now_utc()}
    handle = re.sub(r"[^A-Za-z0-9_.-]", "_", inspector)[:40] or "human"
    saved = _save_transcript(run, "human_attestation", handle, json.dumps(record, indent=2) + "\n")
    item = inspection(inspector, HUMAN, "images", pages, verdict, [notes] if notes else [], resolves=resolves,
                      open_failures=open_ids, inspector_kind="human", **saved, inspected_at_utc=record["attested_utc"])
    return add_inspections(run, [item], expected_package=package)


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


def check_pages(source: Path, out_dir: Path) -> list[Path]:
    """Every rendered page must be a decodable PNG; raises otherwise."""
    pages = sorted(out_dir.glob("*.png"))
    bad = [e for page in pages for e in png_errors(page)]
    if not pages or bad or any(p.is_symlink() for p in pages):
        raise ValueError(f"{source.name}: the renderer produced no valid PNG pages {bad}")
    return pages


def render_pdf(pdf: Path, out_dir: Path, dpi: int = PDF_RENDER_DPI) -> dict:
    """Rasterize every page with pdftoppm and check the page count against pdfinfo. The PDF is hashed before and
    after rendering; a change in between fails. source_sha256 binds the pages to those exact bytes."""
    tool = shutil.which("pdftoppm")
    if tool is None:
        raise ValueError("pdftoppm (poppler) is required to render report pages")
    source = sha256_file(pdf)
    expected = pdf_page_count(pdf)
    out_dir.mkdir(parents=True, exist_ok=True)
    subprocess.run([tool, "-png", "-r", str(dpi), str(pdf), str(out_dir / "page")], check=True,
                   capture_output=True)
    pages = check_pages(pdf, out_dir)
    if sha256_file(pdf) != source:
        raise ValueError(f"{pdf.name} changed while it was rendered")
    if len(pages) != expected:
        raise ValueError(f"{pdf.name}: rendered {len(pages)} of {expected} pages")
    version = _tool_version([tool, "-v"])
    if not version or version == "unknown":
        raise ValueError("pdftoppm did not report a version")
    return {"tool": "pdftoppm", "version": version, "dpi": dpi, "pages": expected, "source_sha256": source}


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


def html_renderer(*, allow_hook: bool = False):
    """Local headless Chrome/Chromium (VISUAL_GATE_CHROME, else PATH), else Playwright; None when neither is
    installed. HTML_RENDERER_HOOK is honoured only with allow_hook, which seal_handoff grants to fixtures alone:
    a live package is always rendered by a real browser."""
    if allow_hook and HTML_RENDERER_HOOK is not None:
        return HTML_RENDERER_HOOK
    binary = chrome_binary()
    return _chrome_renderer(binary) if binary else _playwright_renderer()


def render_html(html: Path, out_dir: Path, renderer=None, viewport=HTML_VIEWPORT) -> dict:
    """Render an HTML report to PNG pages at a fixed viewport. Hashed before and after; pages must decode; the
    renderer must name its tool and version. source_sha256 binds the pages to the exact HTML bytes."""
    renderer = renderer or html_renderer()
    if renderer is None:
        raise ValueError("No deterministic HTML renderer (headless Chrome/Chromium or Playwright) is installed")
    source = sha256_file(html)
    meta = dict(renderer(html, out_dir, tuple(viewport)) or {})
    pages = sorted(out_dir.glob("*.png")) if out_dir.is_dir() else []
    if not pages or not meta.get("tool") or not str(meta.get("version") or "").strip():
        raise ValueError(f"{html.name}: the HTML renderer produced no pages or no tool/version metadata")
    pages = check_pages(html, out_dir)
    if sha256_file(html) != source:
        raise ValueError(f"{html.name} changed while it was rendered")
    return {**meta, "viewport": list(viewport), "pages": len(pages), "source_sha256": source}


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
    plan_problems = plan_fixture_errors(run, fixture)
    if plan_problems:
        raise ValueError(plan_problems[0])
    if html_renderer_fn is not None and not fixture:
        raise ValueError("An injected HTML renderer is accepted for fixtures only; live packages use a real browser")
    ids = [spec.get("report_id") for spec in reports]
    for spec in reports:
        if not isinstance(spec.get("report_id"), str) or not REPORT_ID.fullmatch(spec["report_id"]) or \
                ids.count(spec["report_id"]) != 1:
            raise ValueError(f"report_id {spec.get('report_id')!r} is not a unique canonical id ({REPORT_ID.pattern})")
        if not isinstance(spec.get("file"), str) or PurePosixPath(spec["file"]).name != spec["file"] or \
                spec["file"] in ("", ".", "..", "HANDOFF.json"):
            raise ValueError(f"report file {spec.get('file')!r} must be a plain file name inside final_handoff/")
    if not figures:
        raise ValueError("A package needs at least one figure in figure_manifest.json")
    if not reports:
        raise ValueError("A package needs at least one report")
    (folder / "figures").mkdir(exist_ok=True)
    import data_forensics as df
    if not fixture and not gate.get("numeric_integrity"):
        raise ValueError("SANITY_FAIL missing live numeric integrity record")
    if gate.get("numeric_integrity"):
        df.check(run, fixture=fixture, expected=gate["numeric_integrity"], staging=folder)
        disclosure = df.report(run)
        (folder / "numeric_integrity.txt").write_text(df.report(run,full=True))
        from numeric_report import verify_reports
        verify_reports(run, folder, reports)
        handoff_fields = dict(handoff_fields, numeric_integrity=gate["numeric_integrity"])
    else:
        disclosure = None
    manifest = {"schema": "figure_manifest/2", "figures": figures, "numeric_disclosure": disclosure,
                "note": "Immutable packaging provenance, read from run files. visual_inspection records the state at "
                        "packaging; the live visual and release state is in HANDOFF.json (scripts/visual_gate.py)."}
    (folder / FIGURE_MANIFEST_REL).write_text(json.dumps(manifest, indent=2) + "\n")
    agents = freeze_instructions(run, gate, folder / "agent_instructions", required_instructions)
    import gate_verify
    gate_verify.freeze_claims(run, folder, fixture=fixture)  # no-op without Stage 4 claims; refuses unverified ones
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
                    renderer = html_renderer_fn if fixture else None
                    renderer = renderer or html_renderer(allow_hook=fixture)
                    meta = render_html(path, out, renderer)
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
        for spec in reports:                             # the bytes rendered are the bytes packaged
            if spec["report_id"] in renders and \
                    renders[spec["report_id"]][1]["source_sha256"] != sha256_file(folder / spec["file"]):
                raise ValueError(f"{spec['file']} changed after it was rendered")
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
                          "render": dict(meta)})
    record = build_package(run, folder, gate_record_rel=f"05_review/critic_gate_{gate['stage']}_r{gate['round']}.json",
                           fixture=fixture, reports=specs, agent_instructions=agents, unrendered=unrendered)
    index = {**handoff_fields,
             "status": FIXTURE_ONLY if fixture else BLOCKED, "fixture": fixture,
             "live_review_performed": not fixture,
             "scientific_gate": gate["gate_status"], "render_status": "COMPLETE", "visual_inspection": PENDING,
             "release_status": BLOCKED,
             "visual_receipt": {"status": "ABSENT", "head_revision_sha256": None, "path": receipt_dir_rel(record),
                                "reasons": []},
             "bundle_sha256": gate["bundle_sha256"],
             "figure_ids": [f["figure_id"] for f in figures],
             "package": record, "package_sha256": canonical_sha256(record)}
    (folder / "HANDOFF.json").write_text(json.dumps(index, indent=2) + "\n")
    with receipts_lock(run):
        write_genesis(run, record)
    folder.rename(dest)
    return index


# ---------------------------------------------------------------------------------------- test-only fixture
def tier_a_report(run: Path, rel: str, kind: str, inputs: dict, **extra) -> None:
    """A passing Tier A deterministic report binding the given run files by hash (tests only)."""
    path = run / rel
    write_json(path, {"tier": "A", "verified": True, "status": "PASS", "errors": [], "kind": kind,
                      "inputs": {k: {"path": os.path.relpath(run / v, path.parent), "sha256": sha256_file(run / v)}
                                 for k, v in inputs.items()}, **extra})


def demo_gate(run: Path, *, fixture: bool = False, stage: str = "stage2") -> dict:
    """A scientific gate that genuinely verifies (gate_verify.verify_gate): two reviewers, Tier A reports, an
    evidence manifest over real file bytes and a frozen policy snapshot. For tests only."""
    review = run / "05_review"
    (run / "01_download").mkdir(parents=True, exist_ok=True)
    (run / "02_qc_and_prep").mkdir(parents=True, exist_ok=True)
    (run / "01_download/counts.csv").write_text("feature_id,s1,s2\nG1,10,12\n")
    (run / "01_download/samples.csv").write_text("sample_id,condition,unit\ns1,a,u1\ns2,b,u2\n")
    (run / "02_qc_and_prep/qc_thresholds.json").write_text('{"min_count": 10}\n')
    tier_a_report(run, "01_download/design_gate.json", "design",
                  {"counts": "01_download/counts.csv", "metadata": "01_download/samples.csv"}, contrast_estimable=True)
    tier_a_report(run, "02_qc_and_prep/threshold_gate.json", "thresholds",
                  {"thresholds": "02_qc_and_prep/qc_thresholds.json"})
    review.mkdir(parents=True, exist_ok=True)
    (review / f"{stage}_proposal.md").write_text("# Proposal\n")
    files = [{"path": f"proposal/{stage}_proposal.md", "sha256": sha256_file(review / f"{stage}_proposal.md"),
              "bytes": 11, "copied": True}]
    for rel in ("01_download/counts.csv", "01_download/samples.csv", "01_download/design_gate.json",
                "02_qc_and_prep/threshold_gate.json"):
        files.append({"path": f"run/{rel}", "sha256": sha256_file(run / rel), "bytes": 1, "copied": True})
    from test_numeric_support import freeze_numeric
    numeric = freeze_numeric(run, files, fixture)
    write_json(review / f"evidence_manifest_{stage}_r1.json", {"files": files})
    status, adapter = ("TEST_PASS", "mock") if fixture else ("PASS", "codex")
    gate = {"numeric_integrity": numeric, "stage": stage, "round": 1, "fixture": fixture, "gate_status": status,
            "bundle_sha256": canonical_sha256(files),
            "reviewers": {name: {"adapter": adapter, "effective_status": "PASS"} for name in ("gemini", "codex")}}
    write_json(review / f"critic_gate_{stage}_r1.json", gate)
    return gate


def make_demo_package(run: Path, *, fixture: bool = False, reports=(("report", "pdf", 2),)) -> dict:
    """Write a minimal but fully hashed package (verifiable gate, figure manifest, reports, valid rendered pages
    and the receipt genesis) under run. For tests only: every value is synthetic."""
    run.mkdir(parents=True, exist_ok=True)
    review, out = run / "05_review", run / "final_handoff"
    gate = demo_gate(run, fixture=fixture)
    status = "TEST_PASS" if fixture else "PASS"
    (out / "figures").mkdir(parents=True, exist_ok=True)
    write_json(out / FIGURE_MANIFEST_REL, {"schema": "figure_manifest/1", "figures": [{"figure_id": "demo"}]})
    import numeric_report
    from reportlab.pdfgen.canvas import Canvas
    (out/"numeric_integrity.txt").write_text(numeric_report.report(run,full=True))
    specs = []
    for rid, media, n in reports:
        name = f"{rid}.{media}"
        if media == "pdf":
            canvas = Canvas(str(out/name))
            numeric_report.canvas_pages(canvas,numeric_report.report(run))
            canvas.save()
        else:
            (out/name).write_text(numeric_report.schematic(run,f"<html><body>{rid}</body></html>"))
        pages = review / f"{rid}_pages"
        pages.mkdir(exist_ok=True)
        for i in range(1, n + 1):
            (pages / f"page-{i}.png").write_bytes(png_bytes(seed=rid.encode() + bytes([i]), dpi=300))
        render = {"tool": "demo", "version": "1", "source_sha256": sha256_file(out / name)}
        if media == "html":
            render["viewport"] = list(HTML_VIEWPORT)
        specs.append({"report_id": rid, "file": name, "media_type": media, "expected_pages": n,
                      "pages_dir": f"05_review/{rid}_pages", "render": render})
    package = build_package(run, out, gate_record_rel="05_review/critic_gate_stage2_r1.json", fixture=fixture,
                            reports=specs, agent_instructions={"CLAUDE.md": "2" * 64})
    handoff = {"numeric_integrity": gate["numeric_integrity"], "status": FIXTURE_ONLY if fixture else BLOCKED, "scientific_gate": status, "render_status": "COMPLETE",
               "visual_inspection": PENDING, "release_status": BLOCKED, "package": package,
               "package_sha256": canonical_sha256(package)}
    write_json(out / "HANDOFF.json", handoff)
    with receipts_lock(run):
        write_genesis(run, package)
    return handoff


def vision_pass(run: Path, name: str = "codex", verdict: str = PASS, pages=None, issues=None) -> dict:
    """A vision-adapter inspection of every rendered page (or the given pages), built from a structured
    transcript exactly as run_critic.py --visual-pages records it. Tests only."""
    package = load_package(run)[1]
    pages = recorded_pages(package) if pages is None else pages
    entries, _ = receipt_entries(run)
    open_ids = [f["inspection_id"] for f in unresolved_failures(entries, pages)[1]]
    raw = review_text(pages, verdict, open_ids, issues)
    return adapter_inspection(run, name, "codex" if name == "codex" else "gemini-api", "images", pages, raw, open_ids)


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


def _raises(fn, needle: str, what: str) -> None:
    try:
        fn()
    except (ValueError, PermissionError) as exc:
        assert needle in str(exc), (what, exc)
    else:
        raise AssertionError(what)


def clone_run(run: Path, root: Path, tag: str) -> Path:
    """Copy a run to root/clone_<tag>/runs/<same name> (run_id is the folder name), for destructive checks."""
    dest = root / f"clone_{tag}" / "runs" / run.name
    shutil.copytree(run, dest, symlinks=True)
    from data_forensics import anchor
    shutil.copytree(anchor(run),anchor(dest),dirs_exist_ok=True)
    return dest


def bound_transcript(run: Path, pages: dict, raw: str, name: str = "codex", adapter: str = "codex",
                     package: dict | None = None) -> dict:
    """A correctly bound invocation record whose raw output is chosen by the caller, and the entry claiming PASS
    (tests: models an attacker who writes a well-formed envelope around a useless review)."""
    package = load_package(run)[1] if package is None else package
    record = transcript_record(package, name, adapter, "images", pages, raw)
    saved = _save_transcript(run, "raw_visual", name, json.dumps(record))
    return inspection(name, adapter, "images", pages, PASS, **saved, inspected_at_utc=record["recorded_utc"])


def self_test() -> int:
    """Stdlib-only checks; scripts/test_visual_gate.py exercises a packaged multiome report end to end."""
    with tempfile.TemporaryDirectory(prefix="visual_gate_") as tmp:
        root = Path(tmp)
        run = root / "runs" / "2026-12-15_DEMO"
        make_demo_package(run, reports=(("report", "pdf", 2), ("schematic", "html", 1)))
        _, package = load_package(run)
        assert png_dpi(run / "05_review/report_pages/page-1.png") == 300.0
        assert not png_errors(run / "05_review/report_pages/page-1.png")
        assert len(recorded_pages(package)) == 3 and apply(run)["release_status"] == BLOCKED
        pages = current_pages(run, package)
        # Text-only adapters are recorded but never count.
        add_inspections(run, [adapter_inspection(run, "gemini", "agy", "metadata_only", pages, "{}")])
        assert evaluate(run)["visual_receipt"]["status"] == "NO_QUALIFYING_INSPECTION"
        partial = {k: v for k, v in pages.items() if not k.startswith("schematic/")}
        add_inspections(run, [vision_pass(run, pages=partial)])
        assert evaluate(run)["release_status"] == BLOCKED, "a PDF-only inspection released a PDF+HTML package"
        # A receipt entry must be re-derivable from a bound transcript: a bare file, or a well-formed envelope
        # around {} or a bare verdict, never passes.
        for text in ("{}", '{"verdict": "PASS"}'):
            forged = inspection("codex", "codex", "images", pages, PASS, **save_review(run, "codex", text))
            _raises(lambda: add_inspections(run, [forged]), "binding does not verify", f"unbound transcript {text}")
            _raises(lambda: add_inspections(run, [bound_transcript(run, pages, text)]), "re-parsed transcript",
                    f"forged transcript {text}")
        add_inspections(run, [vision_pass(run)])
        assert apply(run)["release_status"] == APPROVED
        entries, errors = receipt_entries(run)
        assert not errors and [e["seq"] for e in entries] == [1, 2, 3], "history was not kept"
        # A changed transcript re-blocks release.
        transcript = run / entries[2]["source_review"]
        saved = transcript.read_bytes()
        transcript.write_bytes(saved + b" ")
        assert evaluate(run)["visual_receipt"]["status"] == "TAMPERED"
        transcript.write_bytes(saved)
        assert evaluate(run)["release_status"] == APPROVED
        # Destructive checks run on copies. A truncated head revision diverges from the checkpoint: the generation
        # is closed for good, and restoring the bytes does not reopen it.
        broken = clone_run(run, root, "truncated")
        head = broken / receipt_dir_rel(package) / "rev_0003.json"
        good = head.read_bytes()
        head.write_bytes(good[: len(good) // 2])
        assert evaluate(broken)["release_status"] == BLOCKED and evaluate(broken)["visual_receipt"]["status"] == \
            "TAMPERED"
        _raises(lambda: add_inspections(broken, [vision_pass(run)]), "cannot be extended", "appended to broken history")
        head.write_bytes(good)
        assert evaluate(broken)["release_status"] == BLOCKED and (head.parent / TAMPER_MARKER).is_file()
        # Deleting the newest revision is a shortened history, persisted the first time anyone looks.
        short = clone_run(run, root, "short")
        (short / receipt_dir_rel(package) / "rev_0003.json").unlink()
        assert receipt_entries(short)[1] and (short / receipt_dir_rel(package) / TAMPER_MARKER).is_file()
        assert "tampering" in str(evaluate(short)["visual_receipt"]["reasons"])
        # Same-generation drift is persisted even when the package record is also invalid (run_id mutated).
        mutated = clone_run(run, root, "run_id")
        handoff_path = mutated / HANDOFF_REL
        original_handoff = handoff_path.read_bytes()
        changed = json.loads(original_handoff)
        changed["package"]["run_id"] = "2026-12-15_OTHER"
        write_json(handoff_path, changed)
        assert evaluate(mutated)["release_status"] == "BLOCKED_PACKAGE_INVALID"
        handoff_path.write_bytes(original_handoff)
        state = evaluate(mutated)
        assert state["release_status"] == BLOCKED and state["visual_receipt"]["status"] == "INVALIDATED", state
        assert (mutated / receipt_dir_rel(package) / DRIFT_MARKER).is_file()
        # Scientific evidence is re-verified at release.
        counts = run / "01_download/counts.csv"
        original = counts.read_bytes()
        counts.write_bytes(original + b"G2,1,1\n")
        assert evaluate(run)["release_status"] == "BLOCKED_SCIENTIFIC_GATE"
        counts.write_bytes(original)
        assert evaluate(run)["release_status"] == APPROVED
        # An unexpected file in final_handoff/ blocks release.
        (run / "final_handoff/extra.csv").write_text("unreviewed\n")
        assert evaluate(run)["release_status"] == "BLOCKED_ARTIFACT_CHANGED"
        (run / "final_handoff/extra.csv").unlink()
        for bad in ("/etc/passwd", "05_review/../final_handoff/x", "..", "05_review\\x"):
            _raises(lambda: safe_path(run, bad), "", f"unsafe path accepted: {bad}")
        os.symlink(run / "final_handoff", run / "05_review/link")
        _raises(lambda: safe_path(run, "05_review/link/HANDOFF.json"), "symlink", "symlinked path accepted")
        (run / "05_review/report_pages/page-2.png").write_bytes(png_bytes(seed=b"changed", dpi=300))
        assert apply(run)["release_status"] == BLOCKED
        # Attestation: the interactive=True test override is honoured for fixtures only, never for a live package.
        _raises(lambda: attest(run, "someone", PASS, "", interactive=False), "interactive", "non-interactive attest")
        if not terminal_record()["interactive"]:
            _raises(lambda: attest(run, "someone", PASS, "", interactive=True), "interactive",
                    "the test TTY override authorised a live package")
        fixture = root / "runs" / "2026-12-15_FIXTURE"
        make_demo_package(fixture, fixture=True)
        digest = canonical_sha256(recorded_pages(load_package(fixture)[1]))
        with contextlib.redirect_stdout(io.StringIO()):
            attest(fixture, "tester", PASS, "fixture check", ask=lambda _: digest[:8], interactive=True)
        assert apply(fixture)["release_status"] == FIXTURE_ONLY
        human = receipt_entries(fixture)[0][-1]
        record = json.loads((fixture / human["source_review"]).read_text())
        bindings = package_bindings(load_package(fixture)[1])
        assert parse_attestation(json.dumps(record), bindings, [], human)[0] == PASS
        assert parse_attestation(json.dumps(record), dict(bindings, fixture=False), [], human)[0] == "INVALID", \
            "a fixture-override terminal record verified for a live package"
        if not terminal_record()["interactive"]:
            assert record["tty"]["stdin_isatty"] is False, "the fixture override hid the real terminal state"
        legacy = root / "runs" / "2026-12-15_LEGACY"
        write_json(legacy / HANDOFF_REL, {"status": "LIVE_REVIEWED_ANALYSIS"})
        try:
            evaluate(legacy)
        except LegacyPackage:
            pass
        else:
            raise AssertionError("legacy handoff evaluated as releasable")
        # PNG pages must genuinely decode: a filter byte of 5 or an interlaced file, though structurally valid
        # (signature, CRCs, zlib stream and decompressed length), is rejected with or without Pillow.
        bad_filter = png_bytes(seed=b"x", filter_byte=5)
        assert "filter" in str(png_structure_errors(bad_filter)), "filter byte 5 accepted"
        assert png_structure_errors(png_bytes(seed=b"x", filter_byte=4)) == []
        ihdr = struct.pack(">IIBBBBB", 64, 8, 8, 0, 0, 0, 1)
        interlaced = bad_filter[:16] + ihdr + struct.pack(">I", zlib.crc32(b"IHDR" + ihdr)) + bad_filter[33:]
        assert "interlaced" in str(png_structure_errors(interlaced)), "interlaced PNG accepted"
        ihdr = struct.pack(">IIBBBBB", 64, 9, 8, 0, 0, 0, 0)            # one row more than the data holds
        short = bad_filter[:16] + ihdr + struct.pack(">I", zlib.crc32(b"IHDR" + ihdr)) + bad_filter[33:]
        assert "size does not match" in str(png_structure_errors(short)), "short image data accepted"
        page_dir = root / "pages_bad"
        page_dir.mkdir()
        (page_dir / "page-1.png").write_bytes(bad_filter)
        assert png_errors(page_dir / "page-1.png"), "png_errors accepted filter byte 5"
        _raises(lambda: check_pages(page_dir / "x.html", page_dir), "no valid PNG", "check_pages accepted filter 5")
        from unittest import mock
        sealed = root / "runs" / "2026-12-15_BADPAGE"
        with mock.patch.dict(globals(), {"png_errors": lambda path: []}):   # a gate that did not decode pages
            make_demo_package(sealed)
        (sealed / "05_review/report_pages/page-1.png").write_bytes(bad_filter)
        assert evaluate(sealed)["render_status"] == "FAILED", "verify accepted an undecodable page"
        build = root / "runs" / "2026-12-15_BUILD"
        make_demo_package(build)
        shutil.copytree(page_dir, build / "05_review/pages_bad")
        render = {"tool": "demo", "version": "1", "source_sha256": sha256_file(build / "final_handoff/report.pdf")}
        spec = {"report_id": "report", "file": "report.pdf", "media_type": "pdf", "expected_pages": 1,
                "pages_dir": "05_review/pages_bad", "render": render}
        _raises(lambda: build_package(build, build / "final_handoff", fixture=False, reports=[spec],
                                      gate_record_rel="05_review/critic_gate_stage2_r1.json",
                                      agent_instructions={"CLAUDE.md": "2" * 64}),
                "do not decode", "build_package sealed an undecodable page")
        # Pillow, when installed, must fully decode the image: a decoder failure blocks.
        try:
            from PIL import Image
        except ImportError:
            Image = None
        if Image is not None:
            class Broken:
                format = "PNG"

                def __enter__(self):
                    return self

                def __exit__(self, *exc):
                    return False

                def load(self):
                    raise OSError("broken data stream")
            good_page = run / "05_review/report_pages/page-1.png"
            with mock.patch.object(Image, "open", lambda *a, **k: Broken()):
                assert "Pillow cannot decode" in str(png_errors(good_page)), "Pillow decode failure ignored"
        # HTML rendering fails closed: no renderer, no pages, missing metadata, undecodable PNG, mid-render edits.
        html = root / "schematic.html"
        html.write_text("<html><body><svg></svg></body></html>")

        def page(meta=None, edit=False, valid=True):
            def render(src, out, viewport):
                out.mkdir(parents=True, exist_ok=True)
                body = png_bytes(seed=sha256_file(src).encode()) if valid else b"\x89PNG" + b"x" * 40
                (out / "page-1.png").write_bytes(body)
                if edit:
                    src.write_text(src.read_text() + "<!-- edited -->")
                return meta
            return render
        cases = [(None, "No deterministic HTML renderer"), (lambda *_: {"tool": "x", "version": "1"}, "no pages"),
                 (page(None), "tool/version"), (page({"tool": "x"}), "tool/version"),
                 (page({"tool": "x", "version": "1"}, valid=False), "no valid PNG"),
                 (page({"tool": "x", "version": "1"}, edit=True), "changed while")]
        for n, (renderer, why) in enumerate(cases):
            with _hook(None):
                _raises(lambda: render_html(html, root / f"html_{n}", renderer=renderer), why,
                        f"render_html accepted: {why}")
        meta = render_html(html, root / "html_ok", renderer=page({"tool": "stub", "version": "1"}))
        assert meta["viewport"] == list(HTML_VIEWPORT) and meta["pages"] == 1 and meta["tool"] == "stub"
        assert meta["source_sha256"] == sha256_file(html)
        with _hook(page({"tool": "hook", "version": "1"})):
            assert html_renderer() is None and html_renderer(allow_hook=True) is not None, "live used the hook"
        # A fixture-marked execution plan can never be live.
        plan = root / "runs" / "2026-12-15_PLAN"
        plan.mkdir(parents=True)
        write_json(plan / "execution_plan.json", {"fixture": True})
        assert plan_fixture_errors(plan, False) and not plan_fixture_errors(plan, True)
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
        from test_anchors import isolated_anchors
        with isolated_anchors():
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
