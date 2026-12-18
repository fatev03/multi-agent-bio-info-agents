#!/usr/bin/env python3
"""Agent Arcade: a retro overworld view of what the pipeline agents did in each run.

    python3 scripts/agent_arcade.py serve              # live view on http://127.0.0.1:8765 (polls every 3 s)
    python3 scripts/agent_arcade.py build              # static snapshot -> runs/agent_arcade.html
    python3 scripts/agent_arcade.py state --run runs/X # JSON state for one run (debugging)

Read-only: it never writes inside a run directory. Stage status is inferred from the artifacts each
role is required to write, merged with <run_dir>/agent_events.jsonl when roles log telemetry.
"Weak spots" are the deterministic stage_preflight.py checks for that room.
"""
from __future__ import annotations

import argparse
import json
import re
import sys
from datetime import datetime, timezone
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))
import agent_events  # noqa: E402
import stage_preflight as pf  # noqa: E402

# key, title, role, sprite, kind, expected artifacts (relative to run dir)
NODES = [
    ("scout", "Intake", "gatekeeper-scout", "scout", "room", [
        "01_download/feasibility_report.json", "01_download/design_gate.json", "01_download/manifest.json",
        "01_download/samples.csv", "execution_plan.json", "01_download/source_headers.txt"]),
    ("qc", "QC lab", "qc-analyst", "qc", "room", [
        "02_qc_and_prep/qc_empirical.json", "02_qc_and_prep/qc_decision.json", "02_qc_and_prep/qc_thresholds.json",
        "02_qc_and_prep/threshold_gate.json", "02_qc_and_prep/matrix_registry.json", "02_qc_and_prep/zero_audit.csv",
        "02_qc_and_prep/counts_qced.csv"]),
    ("modeler", "Model tower", "stat-modeler", "mage", "room", [
        "04_results/differential_expression.csv", "04_results/analysis_summary.json", "04_results/claims_table.csv",
        "04_results/runtime.json", "05_review/stage2_proposal.md"]),
    ("gate_a", "Gate A", "critic-gate-a", "boss", "gate", [
        "05_review/critic_gate_stage2_r1.json", "05_review/stage2_rebuttal_r1.md", "05_review/critic_gate_stage2_r2.json"]),
    ("integration", "Merge forge", "integration-specialist", "smith", "room", [
        "04_results/harmonization_manifest.json", "04_results/integration_gate.json", "05_review/stage3_proposal.md"]),
    ("gate_b", "Gate B", "critic-gate-b", "boss", "gate", ["05_review/critic_gate_stage3_r1.json"]),
    ("interpreter", "Library", "bio-interpreter", "sage", "room", [
        "04_results/scientific_interpretation.md", "04_results/scientific_claims.csv",
        "04_results/db_queries/query_log.json"]),
    ("handoff", "Handoff", "handoff-compiler", "courier", "room", [
        "final_handoff/HANDOFF.json", "final_handoff/QC_Report.pdf", "final_handoff/trace.md",
        "final_handoff/analyst_vs_critic_log.md"]),
]
ROLE_OF = {k: role for k, _, role, *_ in NODES}


def handoff_state(handoff: dict) -> str:
    """Room status for a written HANDOFF.json. Complete only once scripts/visual_gate.py has released it
    (release_status APPROVED); a legacy handoff without release_status keeps its completed status. Fixtures
    are "test"; a package awaiting visual sign-off is still "active"; every other BLOCKED_* is "blocked"."""
    release, status = handoff.get("release_status"), str(handoff.get("status") or "")
    if handoff.get("fixture") is True or "FIXTURE_ONLY" in (release, status):
        return "test"
    if release is None:
        return "blocked" if status.startswith("BLOCKED") or not status else "done"
    if release == "APPROVED":
        return "done"
    return "active" if release == "BLOCKED_PENDING_VISUAL_REVIEW" else "blocked"

def jload(path: Path):
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError, UnicodeDecodeError):
        return None


def iso(ts: float) -> str:
    return datetime.fromtimestamp(ts, tz=timezone.utc).isoformat(timespec="seconds")


def clip(text, n=260):
    text = " ".join(str(text or "").split())
    return text if len(text) <= n else text[: n - 1] + "…"


def agent_roster() -> dict:
    roster = {}
    for md in sorted((ROOT / ".claude" / "agents").glob("*.md")):
        text = md.read_text(encoding="utf-8")
        m = re.match(r"---\n(.*?)\n---", text, re.S)
        if not m:
            continue
        meta = dict(re.findall(r"^(\w+):\s*(.+)$", m.group(1), re.M))
        if "name" in meta:
            roster[meta["name"]] = {k: meta.get(k, "") for k in ("name", "model", "effort", "tools", "description")}
    roster["critic-gate-a"] = {"name": "critic-gate-a", "model": "Antigravity + Codex", "effort": "high",
                               "tools": "frozen evidence, read-only", "description": "Stage 2 independent sanity check"}
    roster["critic-gate-b"] = dict(roster["critic-gate-a"], name="critic-gate-b",
                                   description="Stage 3 independent sanity check")
    return roster


def gate_rounds(run: Path, stage: str) -> list[dict]:
    rounds = []
    for p in sorted((run / "05_review").glob(f"critic_gate_{stage}_r*.json")):
        g = jload(p)
        if not isinstance(g, dict):
            continue
        n = g.get("round") or int(re.search(r"_r(\d+)", p.name).group(1))
        answers = {}
        reb = run / "05_review" / f"{stage}_rebuttal_r{n}.md"
        if reb.exists():
            for line in reb.read_text(encoding="utf-8").splitlines():
                m = re.match(r"-\s*([A-Z0-9_]+)\.\s*(.+)", line.strip())
                if m:
                    answers[m.group(1)] = clip(m.group(2), 520)
        reviewers = []
        for name, r in (g.get("reviewers") or {}).items():
            reviewers.append({
                "name": "Antigravity" if name == "gemini" else name.capitalize(),
                "adapter": r.get("adapter"), "model": r.get("model"),
                "status": r.get("effective_status"), "blocking": r.get("blocking_count", 0),
            })
        findings = [{
            "id": f.get("id"), "reviewer": f.get("reviewer"), "file": f.get("file_path"),
            "issue": clip(f.get("issue"), 320), "fix": clip(f.get("required_test_or_fix"), 480),
            "answer": answers.get(f.get("id") or ""),
        } for f in g.get("blocking_findings") or []]
        rounds.append({
            "round": n, "status": g.get("gate_status"), "fixture": bool(g.get("fixture")),
            "elapsed": g.get("elapsed_seconds"), "ts": g.get("timestamp_utc"),
            "tier_a_blockers": len(g.get("tier_a_blockers") or []),
            "reviewers": reviewers, "findings": findings,
        })
    return sorted(rounds, key=lambda r: r["round"])


def weak_spots(run: Path, key: str, fixture: bool, integrated: bool) -> dict:
    rep = pf.Report(fixture)
    if key == "scout":
        pf.check_stage1(run, rep)
    elif key == "qc":
        pf.check_stage2(run, rep)
    elif key == "modeler":
        pf.check_gate_a(run, rep)
    elif key == "gate_a":
        pf.require_live_pass(run, "stage2", rep, "Gate A")
    elif key == "integration" and integrated:
        pf.check_gate_b(run, rep)
    elif key == "gate_b" and integrated:
        pf.require_live_pass(run, "stage3", rep, "Gate B")
    elif key == "interpreter":
        if pf.taxon_id(run) is None:
            rep.err("ncbi_taxon_id not found in execution_plan.json or study_config.json")
    elif key == "handoff":
        pf.check_stage5(run, rep)
        rep.errors = [e for e in rep.errors if "critic_gate" not in e]
        rep.warnings = [w for w in rep.warnings if "critic_gate" not in w]
    return {"errors": list(dict.fromkeys(rep.errors)),
            "warnings": [w for w in dict.fromkeys(rep.warnings) if "required before stage4" not in w]}


def run_state(run: Path, roster: dict) -> dict:
    feas = jload(run / "01_download" / "feasibility_report.json") or {}
    design = jload(run / "01_download" / "design_gate.json") or {}
    summary = jload(run / "04_results" / "analysis_summary.json") or jload(run / "04_results" / "summary.json") or {}
    handoff = jload(run / "final_handoff" / "HANDOFF.json") or {}
    handoff_blocked = (run / "final_handoff" / "HANDOFF_BLOCKED.json").exists()
    ga, gb = gate_rounds(run, "stage2"), gate_rounds(run, "stage3")
    fixture = any(r["fixture"] for r in ga) or handoff.get("status") == "FIXTURE_ONLY"
    integrated = (run / "04_results" / "harmonization_manifest.json").exists()
    events = agent_events.read(run)
    last_by_role = {}
    for e in events:
        last_by_role[e["role"]] = e

    nodes, prev_ok = [], True
    for key, title, role, sprite, kind, arts in NODES:
        artifacts = []
        for rel in arts:
            p = run / rel
            artifacts.append({"path": rel, "exists": p.exists(), "mtime": iso(p.stat().st_mtime) if p.exists() else None})
        present = sum(a["exists"] for a in artifacts)
        facts, status = [], "locked"

        if key == "scout":
            verdict = feas.get("verdict")
            if verdict == "REJECT" or (design and design.get("status") not in (None, "PASS")):
                status = "blocked"
            elif verdict and design.get("status") == "PASS":
                status = "done"
            elif present:
                status = "active"
            else:
                status = "ready"
            if verdict:
                facts.append(f"Verdict {verdict}")
            units = feas.get("biological_units_per_condition")
            if units:
                facts.append("Units per group: " + ", ".join(f"{k} {v}" for k, v in units.items()))
            if design.get("residual_df") is not None:
                facts.append(f"Residual df {design['residual_df']}")
        elif key == "qc":
            tg = jload(run / "02_qc_and_prep" / "threshold_gate.json") or {}
            emp = jload(run / "02_qc_and_prep" / "qc_empirical.json") or {}
            if tg.get("status") == "PASS" and (run / "02_qc_and_prep" / "counts_qced.csv").exists():
                status = "done"
            elif tg and tg.get("status") != "PASS":
                status = "blocked"
            elif present:
                status = "active"
            if emp.get("library_totals"):
                vals = list(emp["library_totals"].values())
                facts.append(f"Libraries {len(vals)}, depth {min(vals)/1e6:.1f}–{max(vals)/1e6:.1f} M")
            if emp.get("low_depth_flagged") is not None:
                facts.append(f"Low-depth flagged: {len(emp['low_depth_flagged'])}")
            facts.append("Dated QC decision: " + ("yes" if (run / "02_qc_and_prep/qc_decision.json").exists() else "missing"))
        elif key == "modeler":
            if (run / "04_results/differential_expression.csv").exists() and (run / "05_review/stage2_proposal.md").exists():
                status = "done"
            elif present:
                status = "active"
            if summary.get("design"):
                facts.append(f"Design {summary['design']}")
            if summary.get("features_tested"):
                facts.append(f"Tested {summary['features_tested']:,} features")
            if summary.get("features_fdr_lt_0_05") is not None:
                facts.append(f"FDR < 0.05: {summary['features_fdr_lt_0_05']:,}")
        elif key in ("gate_a", "gate_b"):
            rounds = ga if key == "gate_a" else gb
            if key == "gate_b" and not integrated and not rounds:
                status = "skip"
            elif rounds:
                last = rounds[-1]["status"]
                status = {"PASS": "done", "TEST_PASS": "test", "BLOCK": "blocked"}.get(last, "active")
                facts.append(f"{len(rounds)} round(s), last {last}")
                facts.append(f"Findings raised: {sum(len(r['findings']) for r in rounds)}")
        elif key == "integration":
            if not integrated:
                status = "skip"
                facts.append("Single-study run: no integration needed")
            else:
                ig = jload(run / "04_results/integration_gate.json") or {}
                status = "done" if ig.get("status") == "PASS" else "active"
        elif key == "interpreter":
            if (run / "04_results/scientific_claims.csv").exists():
                status = "done"
            elif present:
                status = "active"
            else:
                facts.append("Not played in this run")
        elif key == "handoff":
            if handoff_blocked:
                status = "blocked"
            elif handoff:
                status = handoff_state(handoff)
                facts.append(f"Status {handoff.get('release_status') or handoff.get('status')}")
                facts.append(f"Approved claims: {len(handoff.get('approved_scientific_claims') or [])}")
            elif present:
                status = "active"

        if status == "locked" and prev_ok:
            status = "ready"
        if status == "ready" and not prev_ok:
            status = "locked"
        ev = last_by_role.get(role)
        if ev and ev["event"] in ("start", "step", "artifact") and status not in ("done", "test", "skip"):
            status = "active"
        if ev and ev["event"] in ("blocked", "needs_user"):
            status = "blocked"
        if status != "skip":
            prev_ok = status in ("done", "test")

        ws = weak_spots(run, key, fixture, integrated) if status not in ("skip", "locked", "ready") else {"errors": [], "warnings": []}
        nodes.append({"key": key, "title": title, "role": role, "sprite": sprite, "kind": kind,
                      "status": status, "facts": facts, "artifacts": artifacts, "weak": ws,
                      "agent": roster.get(role, {"name": role}),
                      "last_event": ev})

    # quest log: logged events + inferred "artifact appeared" events
    log = [dict(e, source="logged") for e in events]
    for n in nodes:
        for a in n["artifacts"]:
            if a["exists"]:
                log.append({"ts": a["mtime"], "role": n["role"], "event": "artifact", "msg": f"Wrote {a['path']}",
                            "source": "file"})
    for stage_rounds, role in ((ga, "critic-gate-a"), (gb, "critic-gate-b")):
        for r in stage_rounds:
            if r["ts"]:
                log.append({"ts": r["ts"], "role": role, "event": "gate", "status": r["status"],
                            "msg": f"Round {r['round']}: {r['status']} with {len(r['findings'])} blocking finding(s)",
                            "source": "file"})
    seen, dedup = set(), []
    for e in sorted(log, key=lambda e: e.get("ts") or "", reverse=True):
        sig = (e.get("role"), e.get("msg"))
        if sig in seen and e["source"] == "file":
            continue
        seen.add(sig)
        dedup.append(e)

    cleared = sum(n["status"] in ("done", "test") for n in nodes)
    playable = sum(n["status"] != "skip" for n in nodes)
    return {
        "id": run.name,
        "study": handoff.get("study_id") or (re.search(r"GSE\d+", run.name) or [run.name])[0],
        "label": run.name.split("_", 2)[-1] if run.name.count("_") >= 2 else run.name,
        "date": run.name[:10],
        "question": feas.get("question") or handoff.get("scientific_question") or "",
        "fixture": fixture,
        "handoff_status": handoff.get("release_status") or handoff.get("status"),
        "released": bool(handoff) and handoff_state(handoff) == "done",
        "cleared": cleared, "playable": playable,
        "weak_total": sum(len(n["weak"]["errors"]) for n in nodes),
        "stats": {
            "samples": summary.get("samples") or design.get("n_samples_counts"),
            "tested": summary.get("features_tested"),
            "fdr": summary.get("features_fdr_lt_0_05"),
            "residual_df": design.get("residual_df"),
        },
        "nodes": nodes,
        "gates": {"gate_a": ga, "gate_b": gb},
        "log": dedup[:120],
        "has_telemetry": bool(events),
    }


def full_state(runs_dir: Path) -> dict:
    roster = agent_roster()
    runs = [run_state(p, roster) for p in sorted(runs_dir.iterdir(), reverse=True)
            if p.is_dir() and not p.name.startswith(".") and (p / "01_download").is_dir()]
    return {"generated_at": datetime.now(timezone.utc).isoformat(timespec="seconds"), "runs": runs}


def render(state: dict | None) -> str:
    snap = "null" if state is None else json.dumps(state).replace("</", "<\\/")
    return HTML.replace("/*__SNAPSHOT__*/null", snap)


def serve(runs_dir: Path, host: str, port: int) -> None:
    class Handler(BaseHTTPRequestHandler):
        def log_message(self, *a):
            pass

        def _send(self, body: bytes, ctype: str):
            self.send_response(200)
            self.send_header("Content-Type", ctype)
            self.send_header("Cache-Control", "no-store")
            self.end_headers()
            self.wfile.write(body)

        def do_GET(self):
            if self.path.startswith("/api/state"):
                self._send(json.dumps(full_state(runs_dir)).encode(), "application/json")
            elif self.path in ("/", "/index.html"):
                self._send(render(None).encode(), "text/html; charset=utf-8")
            else:
                self.send_error(404)

    srv = ThreadingHTTPServer((host, port), Handler)
    print(f"Agent Arcade live at http://{host}:{port}  (Ctrl+C to stop)")
    try:
        srv.serve_forever()
    except KeyboardInterrupt:
        pass


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("serve")
    s.add_argument("--runs", type=Path, default=ROOT / "runs")
    s.add_argument("--host", default="127.0.0.1")
    s.add_argument("--port", type=int, default=8765)
    b = sub.add_parser("build")
    b.add_argument("--runs", type=Path, default=ROOT / "runs")
    b.add_argument("--out", type=Path, default=ROOT / "runs" / "agent_arcade.html")
    st = sub.add_parser("state")
    st.add_argument("--run", type=Path, required=True)
    args = ap.parse_args()
    if args.cmd == "serve":
        serve(args.runs, args.host, args.port)
    elif args.cmd == "build":
        args.out.write_text(render(full_state(args.runs)), encoding="utf-8")
        print(f"wrote {args.out}")
    else:
        print(json.dumps(run_state(args.run, agent_roster()), indent=1))
    return 0


HTML = r"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Agent Arcade</title>
<link rel="preconnect" href="https://fonts.googleapis.com">
<link href="https://fonts.googleapis.com/css2?family=Press+Start+2P&family=VT323&display=swap" rel="stylesheet">
<style>
:root{
  --night:#1c1a3b; --deep:#15132e; --panel:#2a2856; --panel-2:#33306a; --edge:#4b4790;
  --ink:#efe4c8; --dim:#a9a2c9; --faint:#6f6a9e;
  --pass:#62d48f; --block:#ff5d63; --mock:#ffb547; --live:#5fd4ea; --gold:#ffd86b;
  --px:4px;
}
*{box-sizing:border-box}
html,body{margin:0;background:var(--night);color:var(--ink)}
body{font-family:"VT323",ui-monospace,monospace;font-size:21px;line-height:1.25;min-height:100vh;
  background:
    radial-gradient(circle at 1px 1px, rgba(255,255,255,.05) 1px, transparent 1.5px) 0 0/16px 16px,
    var(--night)}
body::after{content:"";position:fixed;inset:0;pointer-events:none;
  background:repeating-linear-gradient(0deg, rgba(0,0,0,.16) 0 1px, transparent 1px 3px);mix-blend-mode:multiply}
h1,h2,h3,.pixel{font-family:"Press Start 2P",ui-monospace,monospace;font-weight:400;letter-spacing:0}
h1{font-size:clamp(18px,3.2vw,30px);line-height:1.35;margin:0 0 10px}
h2{font-size:13px;margin:0 0 14px;color:var(--gold)}
h3{font-size:11px;margin:0 0 8px}
button{font:inherit;color:inherit}
:focus-visible{outline:3px solid var(--gold);outline-offset:2px}
.wrap{max-width:1240px;margin:0 auto;padding:18px 16px 60px}
.frame{background:var(--panel);border:var(--px) solid var(--edge);
  box-shadow:0 0 0 var(--px) var(--deep), var(--px) var(--px) 0 var(--px) var(--deep);padding:16px}
.muted{color:var(--dim)}
.topbar{display:flex;gap:16px;align-items:center;justify-content:space-between;margin-bottom:16px;flex-wrap:wrap}
.brand{display:flex;gap:12px;align-items:center}
.brand canvas{width:36px;height:36px}
.brand .pixel{font-size:14px}
.live-dot{display:inline-block;width:10px;height:10px;background:var(--live);margin-right:8px;vertical-align:middle}
.live-dot.off{background:var(--faint)}
/* save slots */
.slots{display:flex;gap:14px;overflow-x:auto;padding:6px 6px 14px;margin:0 -6px 8px;scrollbar-color:var(--edge) transparent}
.slot{flex:0 0 220px;text-align:left;background:var(--deep);border:var(--px) solid var(--panel-2);padding:10px 12px;cursor:pointer;position:relative}
.slot[aria-pressed="true"]{border-color:var(--gold);background:#24214a}
.slot .pixel{font-size:10px;display:block;margin-bottom:6px;color:var(--gold)}
.slot .bar{height:8px;background:var(--panel-2);margin:8px 0 4px;position:relative}
.slot .bar i{position:absolute;inset:0 auto 0 0;background:var(--pass)}
.slot .tag{position:absolute;top:8px;right:8px;font-size:16px;padding:0 5px;border:2px solid currentColor}
/* hero */
.hero{display:grid;grid-template-columns:1fr auto;gap:18px;align-items:end;margin:8px 0 18px}
.hero p{margin:0;max-width:70ch;color:var(--dim);font-size:22px}
.scores{display:flex;gap:10px;flex-wrap:wrap;justify-content:flex-end}
.score{background:var(--deep);border:var(--px) solid var(--panel-2);padding:6px 10px;min-width:92px;text-align:right}
.score b{display:block;font-family:"Press Start 2P",monospace;font-size:14px;font-weight:400;margin-bottom:4px}
.score span{color:var(--dim);font-size:17px}
/* map */
.map{overflow-x:auto;padding:10px 4px 18px;scrollbar-color:var(--edge) transparent}
.track{display:flex;align-items:center;min-width:max-content;gap:0;padding:8px 8px 4px}
.path{width:34px;height:var(--px);background:repeating-linear-gradient(90deg,var(--faint) 0 8px,transparent 8px 14px);flex:0 0 auto}
.path.lit{background:repeating-linear-gradient(90deg,var(--gold) 0 8px,transparent 8px 14px)}
.node{flex:0 0 auto;width:118px;text-align:center;background:none;border:0;padding:0;cursor:pointer}
.tile{width:104px;height:104px;margin:0 auto;display:grid;place-items:center;position:relative;background:var(--deep);
  border:var(--px) solid var(--faint)}
.node.gate .tile{width:88px;height:104px;border-radius:44px 44px 0 0;border-bottom-width:calc(var(--px)*2)}
.node[aria-pressed="true"] .tile{box-shadow:0 0 0 var(--px) var(--gold)}
.tile canvas{width:60px;height:60px;image-rendering:pixelated}
.node .name{display:block;font-family:"Press Start 2P",monospace;font-size:9px;margin-top:10px;line-height:1.5}
.node .st{display:inline-block;margin-top:4px;font-size:17px;padding:0 6px}
.s-done .tile{border-color:var(--pass)} .s-done .st{color:var(--pass)}
.s-test .tile{border-color:var(--mock)} .s-test .st{color:var(--mock)}
.s-blocked .tile{border-color:var(--block)} .s-blocked .st{color:var(--block)}
.s-active .tile{border-color:var(--live)} .s-active .st{color:var(--live)}
.s-ready .tile{border-style:dashed} .s-ready .st{color:var(--dim)}
.s-locked .tile, .s-skip .tile{opacity:.45} .s-locked .st, .s-skip .st{color:var(--faint)}
.s-skip .tile{background:repeating-linear-gradient(45deg,var(--deep) 0 6px,#211f44 6px 12px)}
.badge{position:absolute;top:-12px;right:-12px;min-width:26px;height:26px;padding:0 4px;background:var(--block);color:#1c1a3b;
  font-family:"Press Start 2P",monospace;font-size:9px;display:grid;place-items:center;border:3px solid var(--deep)}
.s-active canvas{animation:step .6s steps(2) infinite}
@keyframes step{50%{transform:translateY(-4px)}}
@media (prefers-reduced-motion:reduce){.s-active canvas{animation:none}}
/* panels */
.grid{display:grid;grid-template-columns:minmax(0,1.15fr) minmax(0,.85fr);gap:22px;margin-top:22px}
.agent-head{display:flex;gap:14px;align-items:center;margin-bottom:12px}
.agent-head canvas{width:72px;height:72px;image-rendering:pixelated;background:var(--deep);border:var(--px) solid var(--panel-2)}
.agent-head .pixel{font-size:12px;display:block;margin-bottom:6px}
ul.clean{list-style:none;margin:0;padding:0}
.arts li{display:flex;gap:10px;align-items:baseline;padding:2px 0}
.arts .ok{color:var(--pass)} .arts .no{color:var(--faint)}
.arts code{font-family:inherit;color:var(--ink);overflow-wrap:anywhere}
.arts .no + code{color:var(--faint)}
.facts{display:flex;flex-wrap:wrap;gap:8px;margin:0 0 14px}
.facts span{background:var(--deep);padding:2px 8px;border-left:var(--px) solid var(--gold)}
.weak li{padding:6px 8px;margin-bottom:6px;background:var(--deep);border-left:var(--px) solid var(--block)}
.weak li.w{border-left-color:var(--mock)}
.section{margin-top:18px}
/* log */
.log{max-height:520px;overflow-y:auto;scrollbar-color:var(--edge) transparent}
.log li{display:grid;grid-template-columns:72px 22px minmax(0,1fr);gap:8px;padding:3px 0;align-items:start;border-bottom:2px solid #252352}
.log li > div{overflow-wrap:anywhere}
.log time{color:var(--faint)}
.log canvas{width:20px;height:20px;image-rendering:pixelated;margin-top:2px}
.log .src{color:var(--faint);font-size:16px}
.log .g-PASS{color:var(--pass)} .log .g-BLOCK{color:var(--block)} .log .g-TEST_PASS{color:var(--mock)}
/* boss */
.boss{margin-top:22px}
.rounds{display:flex;gap:8px;margin-bottom:14px;flex-wrap:wrap}
.rounds button{background:var(--deep);border:var(--px) solid var(--panel-2);padding:4px 12px;cursor:pointer}
.rounds button[aria-pressed="true"]{border-color:var(--gold)}
.arena{display:grid;grid-template-columns:repeat(2,minmax(0,1fr));gap:16px;margin-bottom:16px}
.foe{display:flex;gap:14px;align-items:center;background:var(--deep);padding:12px;border:var(--px) solid var(--panel-2)}
.foe canvas{width:84px;height:84px;image-rendering:pixelated;flex:0 0 auto}
.foe .pixel{font-size:11px;display:block;margin-bottom:6px}
.verdict{font-family:"Press Start 2P",monospace;font-size:13px}
.v-PASS{color:var(--pass)} .v-BLOCK{color:var(--block)} .v-other{color:var(--mock)}
.hearts{color:var(--block);letter-spacing:2px}
.finding{background:var(--deep);border-left:var(--px) solid var(--block);padding:10px 12px;margin-bottom:10px}
.finding .pixel{font-size:10px;color:var(--block);display:block;margin-bottom:6px;overflow-wrap:anywhere}
.finding .ans{margin-top:8px;padding-left:10px;border-left:var(--px) solid var(--pass);color:var(--ink)}
.finding .fix{color:var(--dim);margin-top:6px}
.empty{color:var(--dim);padding:8px 0}
.legend{display:flex;gap:16px;flex-wrap:wrap;color:var(--dim);font-size:18px;margin-top:6px}
.legend i{display:inline-block;width:12px;height:12px;margin-right:6px;vertical-align:-1px}
@media (max-width:860px){
  .grid,.hero{grid-template-columns:1fr}
  .scores{justify-content:flex-start}
  .arena{grid-template-columns:1fr}
  body{font-size:20px}
}
</style>
</head>
<body>
<div class="wrap">
  <div class="topbar">
    <div class="brand"><canvas id="logo" width="12" height="12" aria-hidden="true"></canvas>
      <span class="pixel">Agent Arcade</span></div>
    <div class="muted" id="feed"><span class="live-dot off"></span>Loading runs</div>
  </div>

  <nav class="slots" id="slots" aria-label="Runs"></nav>

  <header class="hero">
    <div><h1 id="title"></h1><p id="question"></p></div>
    <div class="scores" id="scores"></div>
  </header>

  <section class="frame" aria-label="Pipeline map">
    <h2>Overworld</h2>
    <div class="map"><div class="track" id="track"></div></div>
    <div class="legend">
      <span><i style="background:var(--pass)"></i>Cleared</span>
      <span><i style="background:var(--mock)"></i>Mock review only</span>
      <span><i style="background:var(--live)"></i>In progress</span>
      <span><i style="background:var(--block)"></i>Blocked or weak spot</span>
      <span><i style="background:var(--faint)"></i>Locked or not on this route</span>
    </div>
  </section>

  <div class="grid">
    <section class="frame" id="inspector" aria-live="polite"></section>
    <section class="frame">
      <h2>Quest log</h2>
      <ul class="clean log" id="log"></ul>
    </section>
  </div>

  <section class="frame boss" id="boss"></section>
</div>

<script>
const SNAPSHOT = /*__SNAPSHOT__*/null;
const PAL = {k:"#141228", s:"#f2c28d", w:"#fff6e0", e:"#141228", g:"#62d48f", G:"#2f8f5b", b:"#5fa8ff", B:"#2f5fb0",
  p:"#b07cff", P:"#6a3fb8", r:"#ff5d63", R:"#a8323a", y:"#ffd86b", Y:"#c9952d", o:"#ff9a4d", c:"#5fd4ea", C:"#2b8ea3",
  n:"#8b6a4f", x:"#9aa0c8", X:"#5d6290"};
const SPRITES = {
  scout:[
"....GGGG....","...GggggG...","..GggsssgG..","..Ggskskgg..","..GgssssgG..","...GssssGG..",
"..GGggggGG..",".sGgggggGgs.","..GgggggGg..","...nn..nn...","...kk..kk...","............"],
  qc:[
"....kkkk....","...kwwwwk...","..kccwwcck..","..kcckkcck..","..kssssssk..","...ksssk....",
"..wwwwwwww..",".swwwwwwwws.","..wwwgwwww.y","...ww..ww.yy","...kk..kk.yy","............"],
  mage:[
".....P......","....Pp......","...PppP.....","..PppppP....",".PPPPPPPPP..","..ssskssk...",
"..ssssss....","..PppppP...y",".sPppppPs..k","..PppppP...k","..PP..PP...k","..kk..kk...."],
  smith:[
"...XXXXXX...","..XxxxxxxX..","..XxxxxxxX..","..XsksksX...","..XssssssX..","...ssssss...",
"..oooooooo..",".soooooooos.","..oooooooo.X","...nn..nn.XX","...kk..kk..X","............"],
  sage:[
"....bbbb....","...bBBBBb...","..bBssssBb..","..Bskssks...","..Bwwwwww...","...wwwwww...",
"..bbwwwwbb..",".sbbbwwbbbs.","..bbbbbbbb..","...bb..bb...","...kk..kk...","............"],
  courier:[
"............","...rrrrrr...","..rrrrrrrrR.","..ssksskss..","..ssssssss..","...ssssss...",
"..rrnnnnrr..",".srnnnnnnrs.","..rrnnnnrr..","...BB..BB...","...kk..kk...","............"],
  boss:[
"..k......k..",".kXk....kXk.",".kXXkkkkXXk.","kXXXXXXXXXXk","kXrrXXXXrrXk","kXrrXXXXrrXk",
"kXXXXXXXXXXk","kXwkwkwkwkXk","kXXXXXXXXXXk",".kXXXXXXXXk.","..kkXXXXkk..","....kkkk...."],
  antigravity:[
".....cc.....","....cCCc....","...cCwwCc...","..cCwwwwCc..",".cCCkwwkCCc.","cCCCCCCCCCCc",
".cCCCCCCCCc.","..cCCCCCCc..","...cCCCCc...","....cCCc....",".....cc.....","..c......c.."],
  codex:[
"...kkkkkk...","..kgggggGk..","..kgkGGkgk..","..kgggggGk..","..kGkkkkGk..","...kkGGkk...",
".kkgggggGkk.","kGkgGkkGgkGk","kGkgggggGkGk",".k.kgGGgk.k.","...kk..kk...","..kkk..kkk.."],
  logo:[
"............",".yyy....yyy.","yYYYy..yYYYy","yYkYy..yYkYy","yYYYyyyyYYYy",".yyyyyyyyyy.",
"..yyyyyyyy..","..yrryyrry..","...yyyyyy...","....yyyy....","............","............"],
};
const ROLE_SPRITE = {"gatekeeper-scout":"scout","qc-analyst":"qc","stat-modeler":"mage","critic-gate-a":"boss",
  "integration-specialist":"smith","critic-gate-b":"boss","bio-interpreter":"sage","handoff-compiler":"courier","orchestrator":"logo"};
const STATUS_TEXT = {done:"Cleared",test:"Mock only",blocked:"Blocked",active:"In progress",ready:"Ready",locked:"Locked",skip:"Not on route"};

function sprite(name, scale){
  const rows = SPRITES[name] || SPRITES.logo;
  const c = document.createElement("canvas");
  c.width = 12; c.height = 12;
  const ctx = c.getContext("2d");
  rows.forEach((row,y)=>[...row].forEach((ch,x)=>{ if(PAL[ch]){ctx.fillStyle=PAL[ch];ctx.fillRect(x,y,1,1);} }));
  c.setAttribute("aria-hidden","true");
  return c;
}
function el(tag, attrs, ...kids){
  const n = document.createElement(tag);
  for (const [k,v] of Object.entries(attrs||{})){
    if (k==="class") n.className=v; else if (k==="text") n.textContent=v; else n.setAttribute(k,v);
  }
  kids.flat().forEach(k=>{ if(k==null) return; n.append(k.nodeType? k : document.createTextNode(String(k))); });
  return n;
}
function fmt(n){ return (n==null)? "–" : Number(n).toLocaleString("en-US"); }
function hhmm(ts){ if(!ts) return ""; const d=new Date(ts); return d.toLocaleTimeString([], {hour:"2-digit",minute:"2-digit",second:"2-digit",hour12:false}); }

let STATE = null, runId = null, nodeKey = null, roundIdx = {}, lastSig = "";
try { runId = localStorage.getItem("arcade.run"); } catch(e) {}

function currentRun(){ return STATE.runs.find(r=>r.id===runId) || STATE.runs[0]; }

function renderSlots(){
  const box = document.getElementById("slots"); box.replaceChildren();
  STATE.runs.forEach(r=>{
    const pct = r.playable ? Math.round(100*r.cleared/r.playable) : 0;
    const tag = r.fixture ? el("span",{class:"tag",style:"color:var(--mock)",text:"Mock"})
      : (r.released ? el("span",{class:"tag",style:"color:var(--pass)",text:"Live"}) : null);
    const b = el("button",{class:"slot","aria-pressed":String(r.id===currentRun().id)},
      el("span",{class:"pixel",text:r.study}),
      el("div",{text:r.label.replace(/_/g," ")}),
      el("div",{class:"muted",text:r.date}),
      el("div",{class:"bar"}, el("i",{style:`width:${pct}%`})),
      el("div",{class:"muted",text:`${r.cleared} of ${r.playable} rooms cleared`}),
      el("div",{style:`color:${r.weak_total? "var(--block)":"var(--pass)"}`,text: r.weak_total? `${r.weak_total} weak spot${r.weak_total>1?"s":""}` : "No weak spots"}),
      tag);
    b.addEventListener("click",()=>{ runId=r.id; nodeKey=null; try{localStorage.setItem("arcade.run",r.id);}catch(e){} renderAll(); });
    box.append(b);
  });
}

function renderHero(r){
  document.getElementById("title").textContent = `${r.study}: ${r.label.replace(/_/g," ")}`;
  document.getElementById("question").textContent = r.question || "No scientific question recorded yet.";
  const s = document.getElementById("scores"); s.replaceChildren();
  [["Samples",r.stats.samples],["Tested",r.stats.tested],["FDR < 0.05",r.stats.fdr],["Residual df",r.stats.residual_df]]
    .forEach(([k,v])=>s.append(el("div",{class:"score"}, el("b",{text:fmt(v)}), el("span",{text:k}))));
}

function defaultNode(r){
  const order = ["active","blocked"];
  for (const st of order){ const n=r.nodes.find(n=>n.status===st); if(n) return n.key; }
  const lastDone=[...r.nodes].reverse().find(n=>n.status==="done"||n.status==="test");
  return (lastDone||r.nodes[0]).key;
}

function renderMap(r){
  const t = document.getElementById("track"); t.replaceChildren();
  r.nodes.forEach((n,i)=>{
    if(i>0){ const lit = ["done","test"].includes(r.nodes[i-1].status) && n.status!=="locked"; t.append(el("div",{class:"path"+(lit?" lit":"")})); }
    const tile = el("div",{class:"tile"}, sprite(n.sprite));
    const weak = n.weak.errors.length;
    if (weak) tile.append(el("span",{class:"badge",title:`${weak} weak spot(s)`,text:String(weak)}));
    const b = el("button",{class:`node ${n.kind} s-${n.status}`,"aria-pressed":String(n.key===nodeKey),
        "aria-label":`${n.title}, ${STATUS_TEXT[n.status]}${weak?`, ${weak} weak spots`:""}`},
      tile, el("span",{class:"name",text:n.title}), el("span",{class:"st",text:STATUS_TEXT[n.status]}));
    b.addEventListener("click",()=>{ nodeKey=n.key; renderMap(r); renderInspector(r); });
    t.append(b);
  });
}

function renderInspector(r){
  const n = r.nodes.find(n=>n.key===nodeKey); const box=document.getElementById("inspector"); box.replaceChildren();
  const a = n.agent||{};
  const avatar = sprite(n.sprite);
  box.append(el("h2",{text:n.title}),
    el("div",{class:"agent-head"}, avatar,
      el("div",{}, el("span",{class:"pixel",text:a.name||n.role}),
        el("div",{class:"muted",text:[a.model, a.effort && `effort ${a.effort}`].filter(Boolean).join(", ")}),
        el("div",{text:a.description||""}))));
  if (n.facts.length) box.append(el("div",{class:"facts"}, n.facts.map(f=>el("span",{text:f}))));
  if (n.last_event) box.append(el("div",{class:"muted",text:`Last logged: ${n.last_event.event} at ${hhmm(n.last_event.ts)}, ${n.last_event.msg||""}`}));

  const ws = el("div",{class:"section"}, el("h3",{text:"Weak spots"}));
  if (!n.weak.errors.length && !n.weak.warnings.length){
    ws.append(el("div",{class:"empty",text: ["locked","ready","skip"].includes(n.status) ? "Nothing to check until this room is played." : "Preflight checks pass for this room."}));
  } else {
    ws.append(el("ul",{class:"clean weak"},
      n.weak.errors.map(e=>el("li",{text:e})), n.weak.warnings.map(w=>el("li",{class:"w",text:w}))));
  }
  box.append(ws);

  box.append(el("div",{class:"section"}, el("h3",{text:"Loot (required artifacts)"}),
    el("ul",{class:"clean arts"}, n.artifacts.map(x=>el("li",{},
      el("span",{class:x.exists?"ok":"no",text:x.exists?"■":"□","aria-label":x.exists?"present":"missing"}),
      el("code",{text:x.path}))))));
}

function renderLog(r){
  const ul = document.getElementById("log"); ul.replaceChildren();
  if(!r.log.length){ ul.append(el("li",{class:"empty",text:"No events yet. Roles log here with scripts/agent_events.py."})); return; }
  r.log.forEach(e=>{
    const msg = el("div",{}, e.status? el("span",{class:"g-"+e.status,text:e.status+" "}):null, e.msg||e.event,
      el("div",{class:"src",text:`${e.role}${e.source==="file"?", from file time":""}`}));
    ul.append(el("li",{}, el("time",{text:hhmm(e.ts)}), sprite(ROLE_SPRITE[e.role]||"logo"), msg));
  });
}

function renderBoss(r){
  const box = document.getElementById("boss"); box.replaceChildren();
  const gates = [["gate_a","Gate A boss fight"],["gate_b","Gate B boss fight"]].filter(([k])=>r.gates[k].length);
  if(!gates.length){ box.append(el("h2",{text:"Boss fight"}), el("div",{class:"empty",text:"No critic review has run for this save yet."})); return; }
  gates.forEach(([k,label])=>{
    const rounds = r.gates[k];
    const idx = Math.min(roundIdx[r.id+k] ?? rounds.length-1, rounds.length-1);
    const rd = rounds[idx];
    const tabs = el("div",{class:"rounds",role:"group","aria-label":"Review rounds"}, rounds.map((x,i)=>{
      const b=el("button",{"aria-pressed":String(i===idx)},`Round ${x.round}: `, el("span",{class: x.status==="PASS"?"v-PASS":x.status==="BLOCK"?"v-BLOCK":"v-other",text:x.status}));
      b.addEventListener("click",()=>{ roundIdx[r.id+k]=i; renderBoss(r); }); return b; }));
    const arena = el("div",{class:"arena"}, rd.reviewers.map(v=>{
      const cls = v.status==="PASS"?"v-PASS":v.status==="BLOCK"?"v-BLOCK":"v-other";
      return el("div",{class:"foe"}, sprite(v.name==="Antigravity"?"antigravity":"codex"),
        el("div",{}, el("span",{class:"pixel",text:v.name}),
          el("div",{class:"muted",text:`${v.adapter}${v.model?`, ${v.model}`:""}`}),
          el("div",{class:"verdict "+cls,text: rd.fixture? `${v.status} (mock)` : v.status}),
          el("div",{}, v.blocking? el("span",{class:"hearts",text:"♥".repeat(Math.min(v.blocking,8))}) : null,
            ` ${v.blocking} blocking hit${v.blocking===1?"":"s"}`)));
    }));
    const meta = el("div",{class:"muted",style:"margin-bottom:12px",
      text:`${rd.fixture?"Mock reviewers: TEST_PASS cannot approve science. ":""}Tier A blockers ${rd.tier_a_blockers}. Took ${rd.elapsed?Math.round(rd.elapsed)+" s":"–"}.`});
    const finds = rd.findings.length ? rd.findings.map(f=>el("div",{class:"finding"},
        el("span",{class:"pixel",text:f.id||"finding"}),
        el("div",{text:f.issue}),
        f.fix? el("div",{class:"fix",text:`Required: ${f.fix}`}):null,
        el("div",{class:"muted",text:`${f.reviewer||""}${f.file?`, ${f.file}`:""}`}),
        f.answer? el("div",{class:"ans",text:`Analyst counter: ${f.answer}`}):null))
      : [el("div",{class:"empty",text:"No blocking findings this round."})];
    box.append(el("h2",{text:label}), tabs, arena, meta, ...finds);
  });
}

function renderAll(){
  if(!STATE || !STATE.runs.length){
    document.getElementById("title").textContent="No runs yet";
    document.getElementById("question").textContent="Create runs/YYYY-MM-DD_<study_id>/ and start the gatekeeper-scout.";
    return;
  }
  const r = currentRun(); runId = r.id;
  if(!nodeKey || !r.nodes.find(n=>n.key===nodeKey)) nodeKey = defaultNode(r);
  renderSlots(); renderHero(r); renderMap(r); renderInspector(r); renderLog(r); renderBoss(r);
}

document.getElementById("logo").replaceWith(Object.assign(sprite("logo"),{id:"logo",style:"width:36px;height:36px;image-rendering:pixelated"}));

async function poll(){
  try{
    const res = await fetch("/api/state",{cache:"no-store"});
    if(!res.ok) throw new Error(res.status);
    const next = await res.json();
    const sig = JSON.stringify(next.runs);
    document.getElementById("feed").replaceChildren(el("span",{class:"live-dot"}), `Live, checked ${hhmm(next.generated_at)}`);
    if (sig !== lastSig){ lastSig = sig; STATE = next; renderAll(); }
  }catch(e){
    document.getElementById("feed").replaceChildren(el("span",{class:"live-dot off"}), "Server unreachable. Start it with: python3 scripts/agent_arcade.py serve");
  }
}
if (SNAPSHOT){
  STATE = SNAPSHOT;
  document.getElementById("feed").replaceChildren(el("span",{class:"live-dot off"}), `Snapshot from ${new Date(STATE.generated_at).toLocaleString()}`);
  renderAll();
} else { poll(); setInterval(poll, 3000); }
</script>
</body>
</html>
"""

if __name__ == "__main__":
    sys.exit(main())
