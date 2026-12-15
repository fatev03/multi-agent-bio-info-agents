#!/usr/bin/env python3
"""SubagentStop contract: a pipeline subagent may stop only with its STATUS line and required outputs.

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
import sys
from datetime import datetime

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _common import CODE_ROOT, PIPELINE_ROLES, emit, final_status, project_root, read_payload, resolve_run_dir  # noqa: E402

sys.path.insert(0, str(CODE_ROOT / "scripts"))
import visual_gate  # noqa: E402  (stdlib only)

CLAIMS_HEADER = ["claim_id", "statement", "evidence_tier", "source_table", "feature_id", "effect_size", "fdr",
                 "loso_stable", "caveats"]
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


def check_bio_interpreter(run, problems):
    _nonempty(run, "04_results/scientific_interpretation.md", problems)
    if _nonempty(run, "04_results/scientific_claims.csv", problems):
        with open(run / "04_results/scientific_claims.csv", encoding="utf-8-sig", newline="") as fh:
            header = fh.readline().rstrip("\r\n").split(",")
        if header != CLAIMS_HEADER:
            problems.append("04_results/scientific_claims.csv header must be exactly " + ",".join(CLAIMS_HEADER))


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
    if status is None:
        problems.append("the final message must begin with STATUS: DONE|BLOCKED|NEEDS_USER (at most 15 lines)")
    elif status == "DONE" and agent in CHECKS:
        run = resolve_run_dir(payload, project_root(payload))
        if run is None:
            return {"systemMessage": f"{agent} stop contract skipped: no run folder could be resolved from its brief"}
        if agent == "handoff-compiler":
            check_handoff(run, problems, notes)
        else:
            CHECKS[agent](run, problems)
    if not problems:
        return {"systemMessage": f"{agent}: " + "; ".join(notes)} if notes else None
    summary = "; ".join(problems)
    if payload.get("stop_hook_active"):
        return {"systemMessage": f"{agent} stopped with its stop contract still unmet: {summary}"}
    return {"decision": "block", "reason": f"Stop contract for {agent} not met: {summary}. Produce the missing "
                                           "outputs, or return STATUS: BLOCKED / NEEDS_USER explaining why."}


def main() -> int:
    payload = read_payload()
    if payload is not None:
        out = evaluate(payload)
        if out:
            emit(out)
    return 0


if __name__ == "__main__":
    sys.exit(main())
