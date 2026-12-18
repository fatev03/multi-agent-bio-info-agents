#!/usr/bin/env python3
"""SubagentStop contract: a pipeline subagent may stop only with a compact handoff and its required outputs.

Every return is at most 15 non-empty lines and opens with STATUS: DONE|BLOCKED|NEEDS_USER. A DONE return is a
compact handoff of file pointers, never pasted logs (no code fences), with one line per field:
    owner: <its agent_type>            stage: <a stage that role owns>
    plan_hash: <sha256 of runs/<run>/execution_plan.json, or NONE when the run has none>
    artifact_path: <run-relative path> sha256:<hex>[; <path> sha256:<hex> ...]
    unresolved_blockers: none          next_permitted_action: <one line>      stop_reason: <one line>
Each artifact must exist inside the run with exactly that hash (a stale pointer fails), the plan hash must be
current, and the upstream gate of the stage must be open (design / threshold / integration gate PASS, or the latest
critic gate PASS or TEST_PASS for Stages 4-5 with its evidence manifest still matching bundle_sha256).

Every pipeline role must open its final message with STATUS: DONE|BLOCKED|NEEDS_USER. A DONE return must leave
the stage outputs below in its run (resolved as in subagent_telemetry). A failed check answers
{"decision": "block"} so the subagent keeps working; when stop_hook_active shows it was already refused once,
the hook lets it stop and reports the gap instead of looping. BLOCKED / NEEDS_USER returns are not checked, and
an unresolvable run is skipped with a note (never blocked).

handoff-compiler: a migrated package (HANDOFF.json["package"], scripts/visual_gate.py) must ship every primary
report its `reports` inventory declares (Multiome_Report.pdf, QC_Report.pdf, ...), state scientific_gate,
render_status, visual_inspection and release_status, record agent_instructions_sha256 and ship
final_handoff/figures/figure_manifest.json. Any release claim (release_status APPROVED, visual_inspection PASS or
status APPROVED) must equal what visual_gate.evaluate() derives from the real file hashes; a pending release stops
with a note. A legacy package without that record is checked for the report it declares (qc_report) and may not
claim a release at all. visual_gate.verify, not this hook, is the authority on release.
"""
from __future__ import annotations

import json
import os
import re
import sys
from datetime import datetime

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _common import (CODE_ROOT, MAX_RETURN_LINES, MODALITY_ANALYSTS, PIPELINE_ROLES, emit, final_status,  # noqa: E402
                     final_text, handoff_fields, project_root, read_payload, resolve_run_dir)

sys.path.insert(0, str(CODE_ROOT / "scripts"))
import visual_gate  # noqa: E402  (stdlib only)

CLAIMS_HEADER = ["claim_id", "statement", "evidence_tier", "source_table", "feature_id", "effect_size", "fdr",
                 "loso_stable", "caveats"]
# The columns scripts/audit_claims.py needs (S4_COLS). Release requires a passing claim audit, so new runs use these.
AUDIT_HEADER = ["claim_id", "statement", "evidence_tier", "source_table", "feature_id", "symbol", "effect_column",
                "effect_size", "fdr_column", "fdr", "metric_key", "metric_value", "loso_stable", "citation_keys", "caveats"]
RELEASE_FIELDS = ("scientific_gate", "render_status", "visual_inspection", "release_status")
FIGURE_FIELDS = ("figure_id", "source_table", "source_sha256", "plot_script_sha256", "output_sha256",
                 "biological_unit", "n_independent_donors", "uncertainty", "synthetic", "export_dpi",
                 "visual_inspection")


def _json(path):
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return None


def _nonempty(run, rel, problems):
    p = run / rel
    if not p.is_file() or p.stat().st_size == 0:
        problems.append(f"missing or empty {rel}")
        return False
    return True


HANDOFF_FIELDS = ("owner", "stage", "plan_hash", "artifact_path", "unresolved_blockers", "next_permitted_action",
                  "stop_reason")
ROLE_STAGES = {"gatekeeper-scout": ("stage0",), "qc-analyst": ("stage1",), "stat-modeler": ("stage2",),
               "integration-specialist": ("stage3",), "bio-interpreter": ("stage4",), "handoff-compiler": ("stage5",),
               "stats-specialist": ("diagnostic",), **{r: ("stage1", "stage2") for r in MODALITY_ANALYSTS}}
POINTER = re.compile(r"^(\S+)\s+sha256:([0-9a-f]{64})$")
MAX_FIELD_CHARS = 300


def _gate_status(run, rel, key="status"):
    record = _json(run / rel)
    return record.get(key) if isinstance(record, dict) else None


def latest_critic_gate(run, stage):
    rounds = []
    for path in (run / "05_review").glob(f"critic_gate_{stage}_r*.json"):
        suffix = path.stem.rsplit("_r", 1)[-1]
        if suffix.isdigit():
            rounds.append((int(suffix), path))
    return max(rounds)[1] if rounds else None


def upstream_problems(run, stage):
    """Deterministic checks that the gate a stage depends on is open, from files only."""
    if stage in ("stage0", "diagnostic"):
        return []
    if stage in ("stage1", "stage2"):
        out = [] if _gate_status(run, "01_download/design_gate.json") == "PASS" else \
            ["upstream design gate 01_download/design_gate.json is not PASS"]
        if stage == "stage2" and _gate_status(run, "02_qc_and_prep/threshold_gate.json") != "PASS":
            out.append("upstream threshold gate 02_qc_and_prep/threshold_gate.json is not PASS")
        return out
    if stage == "stage3":
        return [] if _gate_status(run, "04_results/integration_gate.json") == "PASS" else \
            ["upstream integration gate 04_results/integration_gate.json is not PASS"]
    critic = "stage3" if (run / "04_results/integration_gate.json").exists() else "stage2"
    path = latest_critic_gate(run, critic)
    record = _json(path) if path else None
    if not isinstance(record, dict) or record.get("gate_status") not in ("PASS", "TEST_PASS"):
        return [f"upstream critic gate {critic} is missing or not PASS/TEST_PASS"]
    manifest = _json(run / "05_review" / f"evidence_manifest_{critic}_r{record.get('round')}.json")
    files = manifest.get("files") if isinstance(manifest, dict) else None
    if not isinstance(files, list) or visual_gate.canonical_sha256(files) != record.get("bundle_sha256"):
        return [f"upstream critic gate {critic}: the evidence manifest no longer matches bundle_sha256"]
    return []


def check_compact_handoff(agent, run, text, problems):
    """Fields, file pointers and upstream state of a DONE return (see the module docstring)."""
    fields, _ = handoff_fields(text)
    missing = [f for f in HANDOFF_FIELDS if not fields.get(f)]
    if missing:
        problems.append("compact DONE handoff lacks " + ", ".join(missing))
        return
    if "```" in text or any(len(v) > MAX_FIELD_CHARS for v in fields.values()):
        problems.append("compact handoff must point to files, not paste logs (no code fences, short field values)")
    if fields["owner"] != agent:
        problems.append(f"owner {fields['owner']!r} is not {agent}")
    stage = fields["stage"]
    if stage not in ROLE_STAGES.get(agent, ()):
        problems.append(f"{agent} does not own stage {stage!r} (owns {', '.join(ROLE_STAGES.get(agent, ()))})")
    plan = run / "execution_plan.json"
    expected = visual_gate.sha256_file(plan) if plan.is_file() else "NONE"
    if fields["plan_hash"] != expected:
        problems.append("plan_hash does not match the current execution_plan.json (stale or missing plan)")
    if fields["unresolved_blockers"].strip().lower() not in ("none", "[]", "0"):
        problems.append("a DONE handoff cannot carry unresolved_blockers; return STATUS: BLOCKED instead")
    pointers = [p.strip() for p in fields["artifact_path"].split(";") if p.strip()]
    if not pointers:
        problems.append("artifact_path names no '<run-relative path> sha256:<hex>' pointer")
    for pointer in pointers:
        m = POINTER.match(pointer)
        if not m:
            problems.append(f"artifact_path entry {pointer[:80]!r} must be '<run-relative path> sha256:<hex>'")
            continue
        try:
            path = visual_gate.safe_path(run, m.group(1))
        except ValueError as exc:
            problems.append(f"artifact_path {exc}")
            continue
        if not path.is_file() or visual_gate.sha256_file(path) != m.group(2):
            problems.append(f"stale artifact pointer: {m.group(1)} is missing or its sha256 changed")
    if stage in ROLE_STAGES.get(agent, ()):
        problems.extend(upstream_problems(run, stage))


def check_bio_interpreter(run, problems):
    _nonempty(run, "04_results/scientific_interpretation.md", problems)
    if _nonempty(run, "04_results/scientific_claims.csv", problems):
        with open(run / "04_results/scientific_claims.csv", encoding="utf-8-sig", newline="") as fh:
            header = fh.readline().rstrip("\r\n").split(",")
        if header not in (AUDIT_HEADER, CLAIMS_HEADER):
            problems.append("04_results/scientific_claims.csv header must be exactly " + ",".join(AUDIT_HEADER))


def check_qc_analyst(run, problems):
    q = run / "02_qc_and_prep"
    _nonempty(run, "02_qc_and_prep/qc_empirical.json", problems)
    if not ((q / "qc_thresholds.json").exists() or (q / "threshold_gate.json").exists()):
        return                                     # phase 1 (empirical pass) ends before any decision
    decision = _json(q / "qc_decision.json")
    if not isinstance(decision, dict):
        problems.append("thresholds were committed without a readable 02_qc_and_prep/qc_decision.json")
        return
    try:
        datetime.fromisoformat(str(decision.get("timestamp_utc", "")).replace("Z", "+00:00"))
    except ValueError:
        problems.append("02_qc_and_prep/qc_decision.json lacks an ISO timestamp_utc (the decision must be dated)")
    if len(str(decision.get("reason", "")).strip()) < 20:
        problems.append("02_qc_and_prep/qc_decision.json reason must cite the observed QC numbers")
    for rel in ("02_qc_and_prep/qc_thresholds.json", "02_qc_and_prep/threshold_gate.json"):
        _nonempty(run, rel, problems)


def check_scout(run, problems):
    if not any((run / rel).is_file() for rel in ("01_download/design_gate.json", "01_download/feasibility_report.json",
                                                 "feasibility_report.json")):
        problems.append("missing 01_download/design_gate.json (or a feasibility report for a REJECT)")


def check_stat_modeler(run, problems):
    _nonempty(run, "05_review/stage2_proposal.md", problems)
    _nonempty(run, "02_qc_and_prep/matrix_registry.json", problems)


def check_integration(run, problems):
    if not isinstance(_json(run / "04_results/harmonization_manifest.json"), dict):
        problems.append("missing or invalid 04_results/harmonization_manifest.json")


CLAIM_VALUES = {"release_status": ("APPROVED",), "visual_inspection": ("PASS",), "status": ("APPROVED",)}


def release_claims(handoff: dict) -> list[str]:
    return [f"{k} {handoff.get(k)}" for k, values in CLAIM_VALUES.items() if handoff.get(k) in values]


def check_report(run, rel, media, problems):
    """A declared primary report must exist inside final_handoff/ and look like its media type."""
    try:
        path = visual_gate.safe_path(run, rel, under="final_handoff")
    except ValueError as exc:
        problems.append(f"primary report {rel!r}: {exc}")
        return
    if not path.is_file() or path.stat().st_size == 0:
        problems.append(f"missing or empty primary report {rel}")
    elif media == "pdf" and path.read_bytes()[:5] != b"%PDF-":
        problems.append(f"primary report {rel} is not a PDF")


def check_handoff(run, problems, notes):
    handoff = _json(run / "final_handoff/HANDOFF.json")
    if not isinstance(handoff, dict):
        problems.append("missing or invalid final_handoff/HANDOFF.json")
        return
    claims = release_claims(handoff)
    package = handoff.get("package")
    if package is None:
        # Legacy reporter (not yet migrated to the visual gate): check the report it declares, and refuse any
        # release claim, because nothing binds a visual inspection to its pages.
        check_report(run, f"final_handoff/{handoff.get('qc_report') or 'QC_Report.pdf'}", "pdf", problems)
        if claims:
            problems.append(f"HANDOFF.json claims {', '.join(claims)} but has no visual-gate package record (legacy "
                            "reporter): it cannot be released until its reporter is migrated to scripts/visual_gate.py")
        else:
            notes.append("legacy package without a visual-gate record: release is not approved by the visual gate")
        return
    reports = package.get("reports") if isinstance(package, dict) else None
    if not isinstance(reports, list) or not reports:
        problems.append("HANDOFF.json package record has no reports inventory")
    else:
        for item in reports:
            if isinstance(item, dict):
                check_report(run, item.get("path"), item.get("media_type"), problems)
    missing = [f for f in RELEASE_FIELDS if not handoff.get(f)]
    if missing:
        problems.append(f"HANDOFF.json must state {', '.join(missing)} explicitly (visual_inspection starts PENDING)")
    if not isinstance(package, dict) or not package.get("agent_instructions_sha256"):
        problems.append("HANDOFF.json package lacks agent_instructions_sha256 (the frozen .claude/agents/*.md used)")
    manifest = _json(run / "final_handoff" / visual_gate.FIGURE_MANIFEST_REL)
    figures = manifest.get("figures") if isinstance(manifest, dict) else None
    if not isinstance(figures, list) or not figures:
        problems.append(f"missing or empty final_handoff/{visual_gate.FIGURE_MANIFEST_REL}")
    else:
        gaps = sorted({f for item in figures for f in FIGURE_FIELDS if not isinstance(item, dict) or f not in item})
        if gaps:
            problems.append(f"figure_manifest.json entries lack {', '.join(gaps)}")
    try:
        state = visual_gate.evaluate(run)
    except (ValueError, OSError, KeyError, TypeError, AttributeError) as exc:
        problems.append(f"the visual-gate package record cannot be evaluated: {exc}")
        return
    if state["release_status"] in ("BLOCKED_PACKAGE_INVALID", "BLOCKED_ARTIFACT_CHANGED", "BLOCKED_RENDER_FAILED"):
        problems.append(f"{state['release_status']}: " + "; ".join(state["visual_receipt"]["reasons"]))
        return
    wrong = [c for c in claims if state.get(c.split(" ", 1)[0]) != c.split(" ", 1)[1]]
    if wrong:
        problems.append(f"HANDOFF.json claims {', '.join(wrong)}, but the receipt and rendered pages give "
                        f"release_status {state['release_status']} / visual_inspection {state['visual_inspection']}; "
                        "run scripts/visual_gate.py verify")
    elif state["release_status"] not in visual_gate.RELEASED:
        notes.append(f"release deferred: {state['release_status']} (receipt {state['visual_receipt']['status']}); "
                     "awaiting human or vision-critic sign-off on the rendered pages")


CHECKS = {"bio-interpreter": check_bio_interpreter, "qc-analyst": check_qc_analyst, "gatekeeper-scout": check_scout,
          "stat-modeler": check_stat_modeler, "integration-specialist": check_integration,
          "handoff-compiler": check_handoff}


def evaluate(payload: dict) -> dict | None:
    agent = payload.get("agent_type")
    if agent not in PIPELINE_ROLES:
        return None
    problems, notes = [], []
    status = final_status(payload)
    text = final_text(payload)
    lines = handoff_fields(text)[1]
    if status is None:
        problems.append(f"the final message must begin with STATUS: DONE|BLOCKED|NEEDS_USER (at most "
                        f"{MAX_RETURN_LINES} lines)")
    elif lines > MAX_RETURN_LINES:
        problems.append(f"the return has {lines} non-empty lines; the limit is {MAX_RETURN_LINES} (point to files)")
    elif status == "DONE":
        run = resolve_run_dir(payload, project_root(payload))
        if run is None:
            return {"systemMessage": f"{agent} stop contract skipped: no run folder could be resolved from its brief"}
        check_compact_handoff(agent, run, text, problems)
        if agent == "handoff-compiler":
            check_handoff(run, problems, notes)
        elif agent in CHECKS:
            CHECKS[agent](run, problems)
    if not problems:
        return {"systemMessage": f"{agent}: " + "; ".join(notes)} if notes else None
    summary = "; ".join(problems)
    if payload.get("stop_hook_active"):
        return {"systemMessage": f"{agent} stopped with its stop contract still unmet: {summary}"}
    return {"decision": "block", "reason": f"Stop contract for {agent} not met: {summary}. Fix the outputs or the "
                                           "compact handoff (owner, stage, plan_hash, artifact_path with sha256, "
                                           "unresolved_blockers, next_permitted_action, stop_reason), or return "
                                           "STATUS: BLOCKED / NEEDS_USER explaining why."}


def main() -> int:
    payload = read_payload()
    if payload is not None:
        out = evaluate(payload)
        if out:
            emit(out)
    return 0


if __name__ == "__main__":
    sys.exit(main())
