#!/usr/bin/env python3
"""Visual release gate: keep scientific approval and visual approval of rendered report pages apart.

A packaged report carries four separate states in final_handoff/HANDOFF.json:

  scientific_gate    PASS | TEST_PASS          the Gate A/B record the package was built from
  render_status      COMPLETE | FAILED         every PDF page rendered to PNG and hashed at packaging
  visual_inspection  PENDING | PASS | FAIL     PASS only with a receipt bound to the current page hashes
  release_status     BLOCKED_PENDING_VISUAL_REVIEW until visual_inspection is PASS; then APPROVED for a live
                     PASS gate, FIXTURE_ONLY for a mock TEST_PASS gate. BLOCKED_RENDER_FAILED and
                     BLOCKED_ARTIFACT_CHANGED never release.

A receipt (05_review/visual_inspection_receipt.json) lists one inspection per inspector, each bound to the exact
SHA-256 of every rendered page image it saw. Only an inspector that saw the images can satisfy the gate: a vision
adapter run in images mode (run_critic.py --visual-pages), or a human attesting at an interactive terminal.
Text-only adapters are recorded as NOT_APPLICABLE_TEXT_ONLY and never count. The state is recomputed from the
files on every check, so changing one byte of a page after inspection invalidates the receipt and release falls
back to BLOCKED_PENDING_VISUAL_REVIEW.

    python3 scripts/visual_gate.py status --run-dir runs/<run>    # derived state; changes nothing
    python3 scripts/visual_gate.py verify --run-dir runs/<run>    # write it to HANDOFF.json; exit 0 only if released
    python3 scripts/visual_gate.py attest --run-dir runs/<run> --inspector "<name>" --verdict PASS   # humans only
    python3 scripts/visual_gate.py --self-test

Standard library only.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import struct
import sys
import tempfile
from datetime import datetime, timezone
from pathlib import Path

SCHEMA = "visual_inspection_receipt/1"
RECEIPT_REL = "05_review/visual_inspection_receipt.json"
HANDOFF_REL = "final_handoff/HANDOFF.json"
FIGURE_MANIFEST_REL = "figures/figure_manifest.json"          # relative to final_handoff/
# Adapters that receive the image files (shared with run_critic.py). agy and mock are text-only.
VISION_ADAPTERS = frozenset({"codex", "gemini-api", "gemini-cli"})
HUMAN = "human"
PENDING, PASS, FAIL = "PENDING", "PASS", "FAIL"
TEXT_ONLY = "NOT_APPLICABLE_TEXT_ONLY"
VERDICTS = {PASS, FAIL, "INVALID"}
BLOCKED = "BLOCKED_PENDING_VISUAL_REVIEW"
APPROVED = "APPROVED"
FIXTURE_ONLY = "FIXTURE_ONLY"


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def canonical_sha256(obj) -> str:
    return hashlib.sha256(json.dumps(obj, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def now_utc() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def write_json(path: Path, obj) -> None:
    """Atomic write, so a reader never sees half a gate record."""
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


def page_hashes(pages_dir: Path) -> dict[str, str]:
    """{file name: sha256} for every rendered PNG page in the folder (empty when absent)."""
    if not pages_dir.is_dir():
        return {}
    return {p.name: sha256_file(p) for p in sorted(pages_dir.glob("*.png"))}


def png_dpi(path: Path) -> float | None:
    """Export resolution from the PNG pHYs chunk, or None when the file does not declare one."""
    data = path.read_bytes()
    if data[:8] != b"\x89PNG\r\n\x1a\n":
        return None
    pos = 8
    while pos + 8 <= len(data):
        length, kind = struct.unpack(">I4s", data[pos:pos + 8])
        if kind == b"pHYs" and length == 9:
            x, y, unit = struct.unpack(">IIB", data[pos + 8:pos + 17])
            return round(x * 0.0254, 1) if unit == 1 and x == y else None
        if kind in (b"IDAT", b"IEND"):                 # pHYs must precede the image data
            return None
        pos += 12 + length
    return None


def sees_images(adapter: str, visual_mode: str, images_sha256: dict) -> bool:
    return visual_mode == "images" and bool(images_sha256) and (adapter in VISION_ADAPTERS or adapter == HUMAN)


def inspection(inspector: str, adapter: str, visual_mode: str, images_sha256: dict, verdict: str,
               findings=(), **detail) -> dict:
    """One inspector's entry. A text-only adapter is recorded but can never satisfy visual inspection."""
    if verdict not in VERDICTS:
        raise ValueError(f"verdict must be one of {sorted(VERDICTS)}, not {verdict!r}")
    can = sees_images(adapter, visual_mode, images_sha256)
    return {"inspector": inspector, "adapter": adapter, "visual_mode": visual_mode,
            "can_satisfy_visual_inspection": can,
            "images_sha256": dict(sorted(images_sha256.items())) if can else {},
            "verdict": verdict if can else TEXT_ONLY, "reported_verdict": verdict,
            "findings": list(findings), "inspected_at_utc": now_utc(), **detail}


def build_receipt(run: Path, pages_rel: str, inspections: list[dict], report_rel: str | None = None) -> dict:
    pages = page_hashes(run / pages_rel)
    if not pages:
        raise ValueError(f"No rendered pages in {pages_rel}")
    body = {"schema": SCHEMA, "created_utc": now_utc(), "pages_dir": pages_rel, "rendered_pages_sha256": pages,
            "report_sha256": {report_rel: sha256_file(run / report_rel)} if report_rel else {},
            "inspections": inspections}
    body["receipt_sha256"] = canonical_sha256(body)
    return body


def receipt_intact(receipt) -> bool:
    if not isinstance(receipt, dict) or receipt.get("schema") != SCHEMA:
        return False
    body = {k: v for k, v in receipt.items() if k != "receipt_sha256"}
    return canonical_sha256(body) == receipt.get("receipt_sha256")


def rendered(handoff: dict) -> tuple[str | None, dict, str | None]:
    info = handoff.get("rendered_pages") or {}
    return info.get("dir"), info.get("sha256") or {}, info.get("report")


def add_inspections(run: Path, new: list[dict]) -> dict:
    """Merge inspections into the receipt for the current pages; a receipt for other pages is superseded."""
    handoff = read_json(run / HANDOFF_REL)
    if not isinstance(handoff, dict):
        raise ValueError(f"Missing {HANDOFF_REL}: package the report before visual inspection")
    pages_rel, recorded, report_rel = rendered(handoff)
    if not pages_rel or page_hashes(run / pages_rel) != recorded:
        raise ValueError("Rendered pages differ from the packaged page hashes; re-package before inspecting")
    path = run / RECEIPT_REL
    old = read_json(path)
    kept = []
    if receipt_intact(old) and old.get("rendered_pages_sha256") == recorded:
        names = {item["inspector"] for item in new}
        kept = [item for item in old["inspections"] if item.get("inspector") not in names]
    elif path.exists():
        path.rename(path.with_name(f"visual_inspection_receipt.superseded_{datetime.now(timezone.utc):%Y%m%dT%H%M%S%f}.json"))
    receipt = build_receipt(run, pages_rel, kept + list(new), report_rel)
    write_json(path, receipt)
    return receipt


def artifact_drift(run: Path, handoff: dict) -> list[str]:
    """Packaged files whose bytes no longer match HANDOFF.json (apply() re-hashes the figure manifest it writes)."""
    out = run / "final_handoff"
    return sorted(rel for rel, digest in (handoff.get("artifact_sha256") or {}).items()
                  if not (out / rel).is_file() or sha256_file(out / rel) != digest)


def evaluate(run: Path) -> dict:
    """Derive the release state from the files on disk. Never trusts a status stored in HANDOFF.json."""
    handoff = read_json(run / HANDOFF_REL)
    if not isinstance(handoff, dict):
        raise ValueError(f"Missing or unreadable {HANDOFF_REL}")
    gate, render = handoff.get("scientific_gate"), handoff.get("render_status")
    fixture = handoff.get("fixture") is True or gate == "TEST_PASS"
    pages_rel, recorded, report_rel = rendered(handoff)
    current = page_hashes(run / pages_rel) if pages_rel else {}
    reasons = []
    if render == "COMPLETE" and not recorded:
        render = "FAILED"
        reasons.append("HANDOFF.json records no rendered page hashes")
    changed = sorted(set(recorded) ^ set(current) | {k for k in recorded if current.get(k, recorded[k]) != recorded[k]})
    if changed:
        reasons.append(f"rendered pages changed since packaging: {changed}")

    visual, receipt_status, receipt_sha = PENDING, "ABSENT", None
    receipt = read_json(run / RECEIPT_REL)
    if receipt is not None:
        receipt_sha = receipt.get("receipt_sha256") if isinstance(receipt, dict) else None
        if not receipt_intact(receipt):
            receipt_status = "TAMPERED"
            reasons.append("visual receipt hash does not match its contents")
        elif changed or receipt.get("rendered_pages_sha256") != current or receipt.get("pages_dir") != pages_rel:
            receipt_status = "INVALIDATED"
            reasons.append("visual receipt is bound to different page hashes than the rendered pages")
        elif any(not (run / rel).is_file() or sha256_file(run / rel) != digest
                 for rel, digest in (receipt.get("report_sha256") or {}).items()):
            receipt_status = "INVALIDATED"
            reasons.append("the report PDF changed after visual inspection")
        else:
            # Recompute eligibility instead of trusting the stored flag: text-only adapters never qualify.
            seen = [item for item in receipt.get("inspections", [])
                    if sees_images(item.get("adapter"), item.get("visual_mode"), item.get("images_sha256") or {})
                    and item.get("images_sha256") == current]
            if any(item.get("verdict") == FAIL for item in seen):
                visual, receipt_status = FAIL, "FAILED"
                reasons.append("a visual inspector reported FAIL")
            elif any(item.get("verdict") == PASS for item in seen):
                visual, receipt_status = PASS, "VALID"
            else:
                receipt_status = "NO_QUALIFYING_INSPECTION"
                reasons.append("no inspector that saw every rendered page reported PASS (text-only adapters "
                               "cannot satisfy visual inspection)")
    drift = artifact_drift(run, handoff)
    if drift:
        reasons.append(f"packaged artifacts changed: {drift}")

    if render != "COMPLETE":
        release = "BLOCKED_RENDER_FAILED"
    elif drift:
        release = "BLOCKED_ARTIFACT_CHANGED"
    elif visual != PASS:
        release = BLOCKED
    elif fixture:
        release = FIXTURE_ONLY
    elif gate != "PASS":
        release = "BLOCKED_SCIENTIFIC_GATE"
    else:
        release = APPROVED
    return {"scientific_gate": gate, "render_status": render, "visual_inspection": visual,
            "release_status": release, "fixture": fixture,
            "visual_receipt": {"status": receipt_status, "receipt_sha256": receipt_sha, "path": RECEIPT_REL,
                               "reasons": reasons}}


def apply(run: Path) -> dict:
    """Write the derived state into HANDOFF.json and the figure manifest. Returns the state."""
    state = evaluate(run)
    out = run / "final_handoff"
    handoff = read_json(out / "HANDOFF.json")
    figures = out / FIGURE_MANIFEST_REL
    manifest = read_json(figures)
    if isinstance(manifest, dict):
        for item in manifest.get("figures", []):
            item["visual_inspection"] = state["visual_inspection"]
        write_json(figures, manifest)
        handoff.setdefault("artifact_sha256", {})[FIGURE_MANIFEST_REL] = sha256_file(figures)
    handoff.update({k: state[k] for k in ("scientific_gate", "render_status", "visual_inspection",
                                          "release_status", "visual_receipt")})
    handoff["status"] = FIXTURE_ONLY if state["fixture"] else state["release_status"]
    handoff["release_checked_at_utc"] = now_utc()
    write_json(out / "HANDOFF.json", handoff)
    return state


def attest(run: Path, inspector: str, verdict: str, notes: str, ask=input, interactive: bool | None = None) -> dict:
    """Record a human visual inspection. Requires an interactive terminal: agents cannot attest."""
    if interactive is None:
        interactive = sys.stdin.isatty() and sys.stdout.isatty()
    if not interactive:
        raise PermissionError("Human attestation needs an interactive terminal. Agents and scripts cannot attest; "
                              "use run_critic.py --visual-pages for an adapter inspection.")
    handoff = read_json(run / HANDOFF_REL) or {}
    pages_rel, recorded, _ = rendered(handoff)
    if not recorded:
        raise ValueError("No rendered pages recorded in HANDOFF.json")
    digest = canonical_sha256(recorded)
    print(f"Rendered pages in {pages_rel}:")
    for name, sha in recorded.items():
        print(f"  {name}  sha256 {sha}")
    typed = ask(f"Open and inspect every page above. To confirm, type the first 8 characters of {digest}: ")
    if typed.strip() != digest[:8]:
        raise PermissionError("Confirmation did not match; nothing recorded")
    item = inspection(inspector, HUMAN, "images", recorded, verdict,
                      [notes] if notes else [], inspector_kind="human")
    return add_inspections(run, [item])


def self_test() -> int:
    """Stdlib-only checks; scripts/test_visual_gate.py exercises the packaged multiome report end to end."""
    png = b"\x89PNG\r\n\x1a\n" + struct.pack(">I4sIIB", 9, b"pHYs", 11811, 11811, 1) + b"\0" * 4
    with tempfile.TemporaryDirectory(prefix="visual_gate_") as tmp:
        run = Path(tmp)
        pages = run / "05_review/pages"
        pages.mkdir(parents=True)
        for i in (1, 2):
            (pages / f"page-{i}.png").write_bytes(png + bytes([i]))
        assert png_dpi(pages / "page-1.png") == 300.0
        (run / "final_handoff").mkdir()
        (run / "final_handoff/report.pdf").write_bytes(b"%PDF-1.4\n")
        write_json(run / HANDOFF_REL, {
            "scientific_gate": "PASS", "render_status": "COMPLETE", "fixture": False,
            "rendered_pages": {"dir": "05_review/pages", "sha256": page_hashes(pages),
                               "report": "final_handoff/report.pdf"},
            "artifact_sha256": {"report.pdf": sha256_file(run / "final_handoff/report.pdf")}})
        assert apply(run)["release_status"] == BLOCKED
        current = page_hashes(pages)
        add_inspections(run, [inspection("gemini", "agy", "metadata_only", current, PASS)])
        state = evaluate(run)
        assert state["release_status"] == BLOCKED and state["visual_receipt"]["status"] == "NO_QUALIFYING_INSPECTION"
        add_inspections(run, [inspection("codex", "codex", "images", current, PASS)])
        assert apply(run)["release_status"] == APPROVED
        assert read_json(run / HANDOFF_REL)["status"] == APPROVED
        (pages / "page-2.png").write_bytes((pages / "page-2.png").read_bytes()[:-1] + b"\x07")
        state = apply(run)
        assert state["release_status"] == BLOCKED and state["visual_receipt"]["status"] == "INVALIDATED", state
        try:
            attest(run, "someone", PASS, "", interactive=False)
        except PermissionError:
            pass
        else:
            raise AssertionError("non-interactive attestation was accepted")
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
    return 0 if state["release_status"] in (APPROVED, FIXTURE_ONLY) or args.command == "status" else 3


if __name__ == "__main__":
    sys.exit(main())
