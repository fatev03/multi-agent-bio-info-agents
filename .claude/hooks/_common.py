"""Shared helpers for the project's Claude Code hooks (stdlib only, Python >= 3.9).

Hooks read one JSON payload on stdin and answer on stdout. They never print payload contents, keys or
study prose to the terminal: decisions carry short reasons only.
"""
from __future__ import annotations

import json
import os
import re
import sys
from pathlib import Path

CODE_ROOT = Path(__file__).resolve().parents[2]

# Pipeline subagents, keyed by Claude Code agent_type. Modality analysts own Stage 1-2 for their assay.
PIPELINE_ROLES = ("gatekeeper-scout", "qc-analyst", "stat-modeler", "integration-specialist", "bio-interpreter",
                  "handoff-compiler", "proteomics-analyst", "sc-analyst", "epigenomics-analyst", "multiome-analyst",
                  "stats-specialist")
MODALITY_ANALYSTS = ("proteomics-analyst", "sc-analyst", "epigenomics-analyst", "multiome-analyst")
RUN_NAME = re.compile(r"runs/(\d{4}-\d{2}-\d{2}_[A-Za-z0-9_.-]+)")
STATUS = re.compile(r"^\W*STATUS:\s*(DONE|BLOCKED|NEEDS_USER)\b")


def read_payload() -> dict | None:
    """The hook payload, or None when stdin is not a JSON object."""
    try:
        data = json.loads(sys.stdin.read() or "null")
    except (ValueError, UnicodeDecodeError):
        return None
    return data if isinstance(data, dict) else None


def project_root(payload: dict | None) -> Path:
    raw = os.environ.get("CLAUDE_PROJECT_DIR") or (payload or {}).get("cwd") or os.getcwd()
    return Path(os.path.realpath(raw))


def emit(obj: dict) -> None:
    sys.stdout.write(json.dumps(obj) + "\n")


def _texts(content) -> list[str]:
    if isinstance(content, str):
        return [content]
    if isinstance(content, list):
        return [b.get("text", "") for b in content if isinstance(b, dict) and b.get("type") == "text"]
    return []


def transcript_messages(path: str | None) -> list[tuple[str, str]]:
    """(role, text) pairs from a Claude Code JSONL transcript; empty when unreadable."""
    if not path:
        return []
    out = []
    try:
        with open(path, encoding="utf-8") as fh:
            for line in fh:
                try:
                    rec = json.loads(line)
                except ValueError:
                    continue
                msg = rec.get("message") if isinstance(rec, dict) else None
                if isinstance(msg, dict) and msg.get("role") in ("user", "assistant"):
                    text = "\n".join(_texts(msg.get("content")))
                    if text.strip():
                        out.append((msg["role"], text))
    except OSError:
        return []
    return out


def _named_run(text: str, root: Path) -> Path | None:
    for name in RUN_NAME.findall(text or ""):
        candidate = root / "runs" / name
        if candidate.is_dir():
            return candidate
    return None


def resolve_run_dir(payload: dict, root: Path) -> Path | None:
    """The run a subagent works on: the first existing run named in its brief, else BIOINFO_RUN_DIR,
    else runs/.active_run. None when nothing resolves (callers must then stay passive)."""
    for key in ("agent_transcript_path", "transcript_path"):
        msgs = transcript_messages(payload.get(key))
        first_user = next((t for r, t in msgs if r == "user"), "")
        found = _named_run(first_user, root)
        if found:
            return found
    env = os.environ.get("BIOINFO_RUN_DIR")
    if env and Path(env).is_dir():
        return Path(os.path.realpath(env))
    pointer = root / "runs" / ".active_run"
    if pointer.is_file():
        target = pointer.read_text(encoding="utf-8").strip()
        cand = Path(target) if os.path.isabs(target) else root / target
        if cand.is_dir():
            return Path(os.path.realpath(cand))
    return None


MAX_RETURN_LINES = 15
FIELD = re.compile(r"^\s*[-*]?\s*([a-z_]+)\s*:\s*(.*?)\s*$")


def final_text(payload: dict) -> str:
    """The subagent's final message (last_assistant_message, else the last assistant turn of its transcript)."""
    text = payload.get("last_assistant_message")
    if not isinstance(text, str):
        msgs = transcript_messages(payload.get("agent_transcript_path"))
        text = next((t for r, t in reversed(msgs) if r == "assistant"), "")
    return text


def final_status(payload: dict) -> str | None:
    """DONE / BLOCKED / NEEDS_USER from the subagent's final message, or None if it has no STATUS line."""
    first = next((line for line in final_text(payload).splitlines() if line.strip()), "")
    m = STATUS.match(first)
    return m.group(1) if m else None


def handoff_fields(text: str) -> tuple[dict, int]:
    """(key: value fields after the STATUS line, number of non-empty lines) of a compact handoff."""
    lines = [line for line in text.splitlines() if line.strip()]
    fields = {}
    for line in lines[1:]:
        m = FIELD.match(line)
        if m and m.group(1) not in fields:
            fields[m.group(1)] = m.group(2)
    return fields, len(lines)
