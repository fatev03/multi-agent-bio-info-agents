#!/usr/bin/env python3
"""SubagentStart / SubagentStop telemetry: log lifecycle events through scripts/agent_events.py.

Subagents no longer spend tokens on start/done bookkeeping. The run comes from the subagent's brief (first
existing runs/<YYYY-MM-DD_id> it names), else BIOINFO_RUN_DIR, else runs/.active_run. A start whose run is not
yet known is parked under runs/.hook_state/ and logged at stop. The stop event follows the final STATUS line
(DONE -> done, BLOCKED -> blocked, NEEDS_USER -> needs_user, missing -> warning). Telemetry never blocks: any
failure exits 0 silently, and it never replaces a Tier A gate file.
"""
from __future__ import annotations

import json
import os
import re
import sys
from datetime import datetime, timezone

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _common import CODE_ROOT, PIPELINE_ROLES, final_status, project_root, read_payload, resolve_run_dir  # noqa: E402

sys.path.insert(0, str(CODE_ROOT / "scripts"))
import agent_events  # noqa: E402

# agent_events knows the seven core roles; modality analysts own Stage 1-2 and log under stat-modeler.
ROLE_ALIAS = {"proteomics-analyst": "stat-modeler", "sc-analyst": "stat-modeler",
              "epigenomics-analyst": "stat-modeler", "multiome-analyst": "stat-modeler",
              "stats-specialist": "orchestrator"}
STOP_EVENT = {"DONE": "done", "BLOCKED": "blocked", "NEEDS_USER": "needs_user", None: "warning"}
SAFE_ID = re.compile(r"[^A-Za-z0-9_.-]")


def log(run, agent: str, event: str, note: str) -> None:
    role = agent if agent in agent_events.ROLE_STAGE else ROLE_ALIAS[agent]
    agent_events.append(run, role, event, f"agent_type={agent} {note} [hook]")


def handle(payload: dict) -> None:
    agent = payload.get("agent_type")
    if agent not in PIPELINE_ROLES:
        return
    root = project_root(payload)
    run = resolve_run_dir(payload, root)
    agent_id = SAFE_ID.sub("_", str(payload.get("agent_id") or ""))
    parked = root / "runs" / ".hook_state" / f"pending_{agent_id}.json" if agent_id else None
    if payload.get("hook_event_name") == "SubagentStart":
        if run is not None:
            log(run, agent, "start", "subagent started")
        elif parked is not None:
            parked.parent.mkdir(parents=True, exist_ok=True)
            parked.write_text(json.dumps({"agent_type": agent,
                                          "ts": datetime.now(timezone.utc).isoformat(timespec="seconds")}))
        return
    if payload.get("hook_event_name") != "SubagentStop" or run is None:
        return
    if parked is not None and parked.is_file():
        started = json.loads(parked.read_text()).get("ts", "?")
        log(run, agent, "start", f"subagent started {started} (run resolved at stop)")
        parked.unlink()
    status = final_status(payload)
    log(run, agent, STOP_EVENT[status], f"subagent stopped: STATUS {status or 'missing'}")


def main() -> int:
    payload = read_payload()
    if payload is not None:
        try:
            handle(payload)
        except (OSError, ValueError, KeyError, SystemExit):
            pass                                   # telemetry is advisory: never break the session
    return 0


if __name__ == "__main__":
    sys.exit(main())
