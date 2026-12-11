#!/usr/bin/env python3
"""Append-only agent telemetry for a run directory.

Every role logs short, structured events to <run_dir>/agent_events.jsonl.
The log is advisory telemetry for humans and for scripts/agent_arcade.py;
it never substitutes for a Tier A gate file.

    python3 scripts/agent_events.py --run-dir runs/X --role qc-analyst --event start --msg "Phase 1A empirical QC"
    python3 scripts/agent_events.py --run-dir runs/X --role qc-analyst --event artifact --path 02_qc_and_prep/qc_empirical.json
    python3 scripts/agent_events.py --run-dir runs/X --tail 10
"""
from __future__ import annotations

import argparse
import json
import sys
from datetime import datetime, timezone
from pathlib import Path

ROLE_STAGE = {
    "orchestrator": "pipeline",
    "gatekeeper-scout": "stage0",
    "qc-analyst": "stage1",
    "stat-modeler": "stage2",
    "critic-gate-a": "gate_a",
    "integration-specialist": "stage3",
    "critic-gate-b": "gate_b",
    "bio-interpreter": "stage4",
    "handoff-compiler": "stage5",
}
EVENTS = ("start", "step", "artifact", "gate", "warning", "blocked", "needs_user", "done")
LOG_NAME = "agent_events.jsonl"
MAX_MSG = 280


def clean(text: str | None) -> str:
    """Single line, bounded, no control characters: the log must not carry raw data or study prose."""
    if not text:
        return ""
    flat = " ".join(str(text).split())
    flat = "".join(ch for ch in flat if ch.isprintable())
    return flat[:MAX_MSG]


def append(run_dir: Path, role: str, event: str, msg: str = "", path: str = "", status: str = "") -> dict:
    if role not in ROLE_STAGE:
        raise SystemExit(f"unknown role {role!r}; expected one of {sorted(ROLE_STAGE)}")
    if event not in EVENTS:
        raise SystemExit(f"unknown event {event!r}; expected one of {EVENTS}")
    if not run_dir.is_dir():
        raise SystemExit(f"run directory not found: {run_dir}")
    if path:
        p = Path(path)
        if p.is_absolute():
            try:
                path = str(p.resolve().relative_to(run_dir.resolve()))
            except ValueError:
                raise SystemExit("--path must be inside the run directory")
    record = {
        "ts": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "role": role,
        "stage": ROLE_STAGE[role],
        "event": event,
        "msg": clean(msg),
    }
    if path:
        record["path"] = clean(path)
    if status:
        record["status"] = clean(status).upper()
    with open(run_dir / LOG_NAME, "a", encoding="utf-8") as fh:
        fh.write(json.dumps(record, ensure_ascii=False) + "\n")
    return record


def read(run_dir: Path) -> list[dict]:
    log = run_dir / LOG_NAME
    if not log.exists():
        return []
    out = []
    for line in log.read_text(encoding="utf-8").splitlines():
        try:
            rec = json.loads(line)
        except json.JSONDecodeError:
            continue
        if isinstance(rec, dict) and rec.get("role") in ROLE_STAGE:
            out.append(rec)
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--run-dir", required=True, type=Path)
    ap.add_argument("--role", choices=sorted(ROLE_STAGE))
    ap.add_argument("--event", choices=EVENTS)
    ap.add_argument("--msg", default="")
    ap.add_argument("--path", default="", help="Artifact path relative to the run directory.")
    ap.add_argument("--status", default="", help="Gate or stage status, e.g. PASS, BLOCK, TEST_PASS.")
    ap.add_argument("--tail", type=int, help="Print the last N events instead of logging.")
    args = ap.parse_args()

    if args.tail is not None:
        for rec in read(args.run_dir)[-args.tail:]:
            extra = f" [{rec['status']}]" if rec.get("status") else ""
            where = f" -> {rec['path']}" if rec.get("path") else ""
            print(f"{rec['ts']} {rec['role']:<22} {rec['event']:<10}{extra} {rec['msg']}{where}")
        return 0
    if not (args.role and args.event):
        ap.error("--role and --event are required unless --tail is given")
    append(args.run_dir, args.role, args.event, args.msg, args.path, args.status)
    return 0


if __name__ == "__main__":
    sys.exit(main())
