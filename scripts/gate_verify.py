#!/usr/bin/env python3
"""Shared scientific gate verifier (standard library only).

verify_gate() re-checks the latest Gate A / Gate B record and everything it approved: the canonical
05_review/critic_gate_<stage>_r<N>.json path and latest round, both required reviewers (mock adapters only for
fixtures, with an explicit Boolean fixture flag), the evidence manifest hash, the bytes of every reviewed evidence
file, the Tier A deterministic reports and, for a Stage 3 integration run, every parent's Gate A approval.

verify_claims() does the same for Stage 4: once a run holds interpreted claims, release needs a passing claim audit
receipt (scripts/audit_claims.py) that still matches every input, the audit itself is run again from the files, and
its report files, receipt and auditor script hashes must equal what that run and the real scripts give. Claims that rest
on database files also need a hash-bound review of the selectors behind them (selector_review_errors).

scripts/run_critic.py (which writes the records) and scripts/visual_gate.py (which re-checks them at final visual
release) both import it, so neither imports the other's heavier dependencies.
"""
from __future__ import annotations

import hashlib
import json
import shutil
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT / "scripts") not in sys.path:
    sys.path.insert(0, str(ROOT / "scripts"))

MAX_ROUNDS = 2
AIRWAY_AUDIT_INPUTS = {
    "source", "metadata", "manifest", "estimates", "tpm", "lengths", "unfiltered",
    "counts", "thresholds", "results", "claims", "fdr_audit", "summary",
}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def load_tier_a_blockers(run_dir: Path, stage: str, report_paths: list[str]) -> list[dict]:
    run_dir = run_dir.resolve()
    required = (
        {"01_download/design_gate.json": "design", "02_qc_and_prep/threshold_gate.json": "thresholds"}
        if stage == "stage2" else {"04_results/integration_gate.json": "integration"}
    )
    if stage == "stage2" and (run_dir / "04_results/airway_audit.json").exists():
        required["04_results/airway_audit.json"] = "airway_audit"
    if stage == "stage2" and (run_dir / "01_download/study_config.json").exists():
        required["04_results/geo_audit.json"] = "geo_audit"
    reports = {run_dir / path: kind for path, kind in required.items()}
    for path in report_paths:
        reports.setdefault(Path(path).resolve(), None)
    blockers = []
    for path, kind in reports.items():
        try:
            path.resolve().relative_to(run_dir)
            report = json.loads(path.read_text())
            if (not isinstance(report, dict) or report.get("tier") != "A" or
                    report.get("verified") is not True or report.get("status") != "PASS" or
                    report.get("errors") != [] or (kind and report.get("kind") != kind)):
                raise ValueError("Missing or non-passing deterministic report")
            inputs = report["inputs"]
            required_inputs = {"design": {"counts", "metadata"}, "thresholds": {"thresholds"},
                               "integration": {"harmonization"}, "airway_audit": AIRWAY_AUDIT_INPUTS,
                               "geo_audit": {"source", "configuration", "manifest", "source_headers",
                                             "qc_decision", "qc_empirical", "feature_qc", "metadata", "selected",
                                             "counts", "thresholds", "results", "claims", "fdr_audit", "summary"}}
            expected = required_inputs.get(kind or report.get("kind"))
            if kind == "geo_audit":
                config = json.loads((run_dir / "01_download/study_config.json").read_text())
                if config.get("deep_qc"):
                    expected = expected | {"deep_qc_summary.json", "sample_qc_scorecard.csv",
                                           "sample_pearson.csv", "sample_spearman.csv", "umap_scores.csv",
                                           "edger_results", "edger_environment", "sensitivity",
                                           "method_comparison", "normalization_factors", "sample_influence"}
            if not expected or not isinstance(inputs, dict) or not expected.issubset(inputs):
                raise ValueError("Deterministic report does not bind all required inputs")
            if report.get("kind") == "design" and report.get("contrast_estimable") is not True:
                raise ValueError("Requested contrast was not shown estimable")
            for item in inputs.values():
                source = (path.parent / item["path"]).resolve()
                source.relative_to(run_dir)
                if sha256_file(source) != item["sha256"]:
                    raise ValueError(f"Stale deterministic report for {source.name}")
        except (OSError, ValueError, KeyError, TypeError) as error:
            blockers.append({"tier": "A", "verified": True, "source": str(path),
                             "issue": f"Required deterministic check failed: {error}"})
    return blockers


# bundle name -> repo path. The agent instructions in force are frozen with each review round, so packaging can
# copy the reviewed versions instead of whatever the repository holds at handoff time.
POLICY_FILES = {"CLAUDE.md": "CLAUDE.md", "learnings.md": ".claude/learnings.md",
                **{f"agents/{p.name}": f".claude/agents/{p.name}" for p in sorted((ROOT / ".claude/agents").glob("*.md"))}}


def policy_snapshot_dir(run_dir: Path, stage: str, round_num: int) -> Path:
    """Frozen copy of the policy files a review round was judged against."""
    return run_dir / "05_review" / "policy_snapshot" / f"{stage}_r{round_num}"


def latest_round(review_dir: Path, stage: str) -> int:
    for round_num in range(MAX_ROUNDS, 0, -1):
        if (review_dir / f"critic_gate_{stage}_r{round_num}.json").is_file():
            return round_num
    raise FileNotFoundError(f"No gate record for {stage}")


HARMONIZATION_REL = "04_results/harmonization_manifest.json"
UPSTREAM_FILES = ("01_download/samples.csv", "01_download/design_gate.json", "04_results/analysis_summary.json",
                  "04_results/claims_table.csv")


def upstream_runs(run_dir: Path) -> list[dict]:
    """Parents declared by a multi-parent integration run (empty for an in-place Stage 3)."""
    path = run_dir / HARMONIZATION_REL
    if not path.is_file():
        return []
    try:
        runs = json.loads(path.read_text(encoding="utf-8")).get("upstream_runs")
    except (json.JSONDecodeError, AttributeError):
        return []
    return runs if isinstance(runs, list) else []


def upstream_dir(entry: dict, project_root: Path) -> Path:
    path = Path(str(entry.get("run_dir", "")))
    return (path if path.is_absolute() else project_root / path).resolve()


def upstream_evidence(entry: dict, project_root: Path) -> list[tuple[Path, str]]:
    """(source, bundle path) pairs that Gate B reviewers see for one parent run. A single-cell donor view adds its
    descriptor and donor ledger; its matrix is the primary table."""
    parent = upstream_dir(entry, project_root)
    aid = entry.get("assay_id", "unknown")
    rels = [str(entry.get("primary_table", "")), str(entry.get("stage2_gate_file", "")), *UPSTREAM_FILES]
    view = entry.get("donor_view")
    if isinstance(view, dict) and view.get("path"):
        rels += [str(view["path"]), str(Path(str(view["path"])).parent / "donors.csv")]
    gate_file = str(entry.get("stage2_gate_file", ""))
    if gate_file.startswith("05_review/critic_gate_"):
        rels.append(gate_file.replace("critic_gate_", "evidence_manifest_"))
    return [(parent / rel, f"upstream/{aid}/{rel}") for rel in dict.fromkeys(rels) if rel]


def reviewed_evidence(run_dir: Path, stage: str, *, fixture=False) -> dict[str, str]:
    """{bundle path: sha256} approved by the latest passing gate of a stage; empty when there is no such approval."""
    review = run_dir / "05_review"
    try:
        n = latest_round(review, stage)
        gate = json.loads((review / f"critic_gate_{stage}_r{n}.json").read_text(encoding="utf-8"))
        files = json.loads((review / f"evidence_manifest_{stage}_r{n}.json").read_text(encoding="utf-8"))["files"]
        canonical = json.dumps(files, sort_keys=True, separators=(",", ":")).encode()
        if gate.get("gate_status") != ("TEST_PASS" if fixture else "PASS") or gate.get("fixture") is not fixture or \
                hashlib.sha256(canonical).hexdigest() != gate.get("bundle_sha256"):
            return {}
        return {item["path"]: item["sha256"] for item in files}
    except (OSError, ValueError, KeyError, TypeError, AttributeError):
        return {}


CLAIMS_REL = "04_results/scientific_claims.csv"
INTERPRETATION_REL = "04_results/scientific_interpretation.md"
CLAIM_AUDIT_DIR = "05_review/claim_audit"
CLAIM_RECEIPT_REL = f"{CLAIM_AUDIT_DIR}/claim_audit_receipt.json"
CLAIM_RECEIPT_SCHEMA = "claim_audit_receipt/1"
PACKAGED_CLAIMS = "claim_audit"                          # folder inside final_handoff/
CLAIM_OUTPUTS = ("claim_audit.csv", "claim_audit_summary.json", "trace.md")
DERIVATIONS_REL = "04_results/db_queries/derivations.json"
SELECTOR_REVIEW_REL = f"{CLAIM_AUDIT_DIR}/selector_review.json"
SELECTOR_REVIEW_SCHEMA = "selector_review/1"
CLAIM_AUTHORS = ("bio-interpreter", "handoff-compiler")  # they write or package the claims, so they cannot review them
# The scripts that decide a claim audit. Every model run freezes them with its evidence (data_forensics.complete).
AUDITOR_SCRIPTS = ("audit_claims.py", "count_claims.py", "db_proxy.py", "gate_verify.py")


def has_claims(run_dir: Path) -> bool:
    """True once Stage 4 left anything behind. A leftover receipt counts, so deleting the claims does not pass."""
    return any((run_dir / rel).exists() or (run_dir / rel).is_symlink()
               for rel in (CLAIMS_REL, INTERPRETATION_REL, CLAIM_RECEIPT_REL))


def auditor_sha256() -> dict[str, str]:
    return {name: sha256_file(ROOT / "scripts" / name) for name in AUDITOR_SCRIPTS}


def frozen_auditors(run_dir: Path, *, fixture=False) -> list[dict[str, str]]:
    """Auditor hashes frozen by each approval that still verifies in full. verify_gate() re-hashes every reviewed file, so
    a hash counts only while the frozen script itself has it; it never calls verify_claims(). Gate B applies only to a
    run that declares an integration."""
    import data_forensics
    import visual_gate
    frozen = []
    for stage in ("stage2", "stage3"):
        if stage == "stage3" and not (run_dir / HARMONIZATION_REL).is_file():
            continue
        try:
            verify_gate(run_dir, stage, fixture=fixture, project_root=visual_gate.project_root_of(run_dir))
            files = reviewed_evidence(run_dir, stage, fixture=fixture)
            frozen.append({n: files[rel] for n in AUDITOR_SCRIPTS if (rel := f"run/04_results/scripts/{n}") in files
                           and sha256_file(run_dir / rel.removeprefix("run/")) == files[rel]})
        except data_forensics.ERRORS:
            continue
    return frozen


def auditor_errors(run_dir: Path, recorded: dict, *, fixture=False) -> list[str]:
    """Each recorded auditor hash must be the repository script or the copy frozen with a verified approval. The frozen
    copy keeps an approved run valid after a repository update: the audit is still regenerated with today's scripts."""
    current = auditor_sha256()
    other = [name for name in AUDITOR_SCRIPTS if recorded[name] != current[name]]
    frozen = frozen_auditors(run_dir, fixture=fixture) if other else []
    return [f"the claim audit was not made by the repository's {name}, nor by its copy frozen in a verified approval: run "
            "scripts/audit_claims.py again" for name in other if all(f.get(name) != recorded[name] for f in frozen)]


def selector_review_errors(run_dir: Path, subject: dict | None, *, fixture=False, record=None) -> list[str]:
    """Why the database selectors behind the claims count as unreviewed. subject is audit_claims.selector_subject() of the
    files as they are now; the review must repeat all of it, so a changed selector, response or claim needs a new one."""
    import visual_gate
    if subject is None:
        return []
    if record is None:
        path = visual_gate.safe_path(run_dir, SELECTOR_REVIEW_REL)
        if not path.is_file():
            return ["claims rest on database lookups whose selectors nobody reviewed: run scripts/audit_claims.py "
                    "--selectors, then --attest-selectors"]
        record = visual_gate.load_receipt_file(path)
    digest = visual_gate.canonical_sha256(subject)
    body = {k: v for k, v in record.items() if k != "review_sha256"}
    if record.get("schema") != SELECTOR_REVIEW_SCHEMA or visual_gate.canonical_sha256(body) != record.get("review_sha256") \
            or visual_gate.parse_utc(record.get("reviewed_at_utc")) is None:
        return ["the selector review is malformed or was edited"]
    if record.get("run_id") != run_dir.name or record.get("fixture") is not fixture:
        return ["the selector review belongs to another run or mode"]
    reviewer = record.get("reviewer")
    if not isinstance(reviewer, str) or not reviewer.strip() or reviewer.strip().casefold() in CLAIM_AUTHORS:
        return [f"the selector review needs a named reviewer other than {' or '.join(CLAIM_AUTHORS)}"]
    if record.get("subject_sha256") != digest or any(record.get(k) != v for k, v in subject.items()):
        return ["the selector review is stale (derivations.json, a receipt or a database claim changed): review again"]
    return [] if record.get("verdict") == "PASS" else ["the selector review did not pass"]


def verify_claims(run_dir: Path, *, fixture=False) -> list[str]:
    """Why the interpreted claims of this run may not be released (empty when they may, or when there are none)."""
    import audit_claims
    import visual_gate

    run_dir = run_dir.resolve()
    if not has_claims(run_dir):
        return []
    try:
        if not visual_gate.safe_path(run_dir, CLAIMS_REL).is_file():
            return [f"{CLAIMS_REL} is missing, but this run has an interpretation or a claim audit"]
        path = visual_gate.safe_path(run_dir, CLAIM_RECEIPT_REL)
        if not path.is_file():
            return ["interpreted claims have no audit receipt: run scripts/audit_claims.py --run-dir <run>"]
        receipt = visual_gate.load_receipt_file(path)
        body = {k: v for k, v in receipt.items() if k != "receipt_sha256"}
        if receipt.get("schema") != CLAIM_RECEIPT_SCHEMA or \
                visual_gate.canonical_sha256(body) != receipt.get("receipt_sha256"):
            return ["the claim audit receipt is malformed or was edited"]
        if receipt["run_id"] != run_dir.name:
            return [f"the claim audit receipt belongs to run {receipt['run_id']!r}"]
        if receipt["fixture"] is not fixture:
            return [f"a {'fixture' if receipt['fixture'] else 'live'} claim audit cannot support a "
                    f"{'fixture' if fixture else 'live'} release"]
        for key, names in (("outputs_sha256", CLAIM_OUTPUTS), ("auditor_sha256", AUDITOR_SCRIPTS)):
            if not isinstance(receipt.get(key), dict) or set(receipt[key]) != set(names):
                return [f"the claim audit receipt must record {key} for exactly {', '.join(names)}"]
        if visual_gate.parse_utc(receipt["checked_at_utc"]) is None:
            return ["the claim audit receipt has no valid checked_at_utc"]
        saved = {name: visual_gate.safe_path(run_dir, f"{CLAIM_AUDIT_DIR}/{name}").read_bytes() for name in CLAIM_OUTPUTS}
        tampered = [f"{CLAIM_AUDIT_DIR}/{name} changed since the claim audit" for name, body in saved.items()
                    if hashlib.sha256(body).hexdigest() != receipt["outputs_sha256"][name]]
        tampered += auditor_errors(run_dir, receipt["auditor_sha256"], fixture=fixture)
        audit, summary, ctx, rows4 = audit_claims.compute_audit(run_dir, fixture)
        summary["checked_at_utc"] = receipt["checked_at_utc"]
        outputs = audit_claims.audit_outputs(run_dir, audit, summary, ctx, rows4)
        expected = audit_claims.audit_receipt(run_dir, fixture, summary, outputs, receipt["auditor_sha256"])
    except (OSError, ValueError, KeyError, TypeError, AttributeError) as exc:
        return [f"claim audit cannot be verified: {exc}"]
    errors = [f"claim audit: {r['claim_id'] or r['source_file']} {r['check']}: {r['detail'] or r['observed']}"
              for r in audit.fails()[:8]] + tampered
    if receipt["status"] != "PASS" and not errors:
        errors.append("the recorded claim audit did not pass")
    errors += [f"the claim audit is stale ({key} changed): run scripts/audit_claims.py again"
               for key in sorted(set(expected) | set(receipt)) if key not in ("outputs_sha256", "receipt_sha256")
               and receipt.get(key) != expected.get(key)]
    errors += [f"{CLAIM_AUDIT_DIR}/{name} differs from the regenerated audit" for name in CLAIM_OUTPUTS
               if saved[name] != outputs[name]]
    try:
        errors += selector_review_errors(run_dir, audit_claims.selector_subject(run_dir, ctx, rows4), fixture=fixture)
    except (OSError, ValueError, KeyError, TypeError, AttributeError) as exc:
        errors.append(f"the selector review cannot be verified: {exc}")
    return errors


def packaged_claim_files(run_dir: Path) -> list[str]:
    """Run files that final_handoff/claim_audit/ repeats: the claims, their audit and, if any, the reviewed selectors."""
    return [CLAIMS_REL, CLAIM_RECEIPT_REL, f"{CLAIM_AUDIT_DIR}/claim_audit.csv",
            *(rel for rel in (DERIVATIONS_REL, SELECTOR_REVIEW_REL) if (run_dir / rel).is_file())]


def freeze_claims(run_dir: Path, folder: Path, *, fixture=False) -> None:
    """Copy the verified claims and their audit into a package under construction, so the package hashes bind them."""
    errors = verify_claims(run_dir, fixture=fixture)
    if errors:
        raise ValueError(f"Interpreted claims do not verify: {errors}")
    if not has_claims(run_dir):
        return
    dest = folder / PACKAGED_CLAIMS
    dest.mkdir()
    for rel in packaged_claim_files(run_dir):
        shutil.copyfile(run_dir / rel, dest / Path(rel).name)


def release_claim_errors(run_dir: Path, *, fixture=False, approved=()) -> list[str]:
    """verify_claims() plus the packaged copy: the released claims are exactly the audited ones."""
    errors = verify_claims(run_dir, fixture=fixture)
    if errors:
        return errors
    packaged = run_dir / "final_handoff" / PACKAGED_CLAIMS
    if has_claims(run_dir) != packaged.is_dir():
        return ["interpreted claims were added or removed since packaging: re-package"]
    audited = set()
    if packaged.is_dir():
        rels = packaged_claim_files(run_dir)
        if {p.name for p in packaged.iterdir()} != {Path(rel).name for rel in rels}:
            return [f"final_handoff/{PACKAGED_CLAIMS}/ must hold exactly {', '.join(Path(r).name for r in rels)}: re-package"]
        for rel in rels:
            if sha256_file(run_dir / rel) != sha256_file(packaged / Path(rel).name):
                return [f"{rel} differs from the packaged copy: re-package"]
        audited = set(json.loads((run_dir / CLAIM_RECEIPT_REL).read_text(encoding="utf-8"))["claim_ids"])
    for item in approved if isinstance(approved, (list, tuple)) else [approved]:
        cid = item.get("claim_id") if isinstance(item, dict) else item
        if fixture or not isinstance(cid, str) or cid not in audited:
            errors.append(f"HANDOFF.json approves claim {cid!r}, which has no live audited claim behind it")
    return errors


def check_upstream(run_dir: Path, project_root: Path, fixture: bool) -> list[str]:
    from validate_integration import verify_upstream

    manifest = json.loads((run_dir / HARMONIZATION_REL).read_text(encoding="utf-8"))
    return verify_upstream(manifest, project_root, fixture)[0]


def verify_gate(run_dir: Path, stage: str, *, fixture=False, project_root=None,
                strict_current_policy=False, policy_warnings: list | None = None) -> dict:
    """Verify the latest gate and its exact reviewed files before publishing.

    Policy files (CLAUDE.md, learnings.md) are checked against the frozen copy in
    05_review/policy_snapshot/<stage>_r<N>/, so later edits to the repository policy do not
    invalidate a historical approval. A drift from the live repository copy is reported in
    policy_warnings, or raised when strict_current_policy is set.
    """
    run_dir = run_dir.resolve()
    review_dir = run_dir / "05_review"
    round_num = latest_round(review_dir, stage)
    path = review_dir / f"critic_gate_{stage}_r{round_num}.json"
    gate = json.loads(path.read_text())
    target = "TEST_PASS" if fixture else "PASS"
    if (gate.get("gate_status") != target or gate.get("stage") != stage or
            gate.get("round") != round_num or gate.get("fixture") is not fixture):
        raise ValueError(f"No valid {target} record for {stage}")
    reviewers = gate.get("reviewers", {})
    if set(reviewers) != {"gemini", "codex"} or any(
        item.get("effective_status") != "PASS" or (item.get("adapter") == "mock") != fixture
        for item in reviewers.values()
    ):
        raise ValueError("Required reviewers did not pass")
    manifest = json.loads((review_dir / f"evidence_manifest_{stage}_r{round_num}.json").read_text())
    files = manifest["files"]
    import data_forensics
    try:
        data_forensics.review(run_dir, fixture, gate, files)
    except data_forensics.ERRORS as exc:
        raise ValueError(f"Numeric gate blocked (SANITY_FAIL) {exc}") from exc
    canonical = json.dumps(files, sort_keys=True, separators=(",", ":")).encode()
    if hashlib.sha256(canonical).hexdigest() != gate["bundle_sha256"]:
        raise ValueError("Approved evidence manifest changed")
    snapshot = policy_snapshot_dir(run_dir, stage, round_num)
    drift = []
    for item in files:
        name = item["path"]
        if name.startswith("run/"):
            source = run_dir / name.removeprefix("run/")
        elif name.startswith("proposal/"):
            source = review_dir / name.removeprefix("proposal/")
        elif name.startswith("upstream/"):
            aid, _, rel = name.removeprefix("upstream/").partition("/")
            parents = {e.get("assay_id"): e for e in upstream_runs(run_dir)}
            if aid not in parents:
                raise ValueError(f"Reviewed upstream run {aid} is no longer declared")
            source = upstream_dir(parents[aid], project_root or ROOT) / rel
        elif name in POLICY_FILES and (snapshot / name).is_file():
            source = snapshot / name
            live = project_root / POLICY_FILES[name] if project_root is not None else None
            if live is not None and (not live.is_file() or sha256_file(live) != item["sha256"]):
                drift.append(POLICY_FILES[name])
        elif project_root is not None:
            # Legacy approvals made before policy snapshots: compare against the live repository.
            source = project_root / POLICY_FILES.get(name, name)
        else:
            continue
        if not source.is_file() or sha256_file(source) != item["sha256"]:
            raise ValueError(f"Reviewed evidence changed: {name}")
    if drift:
        message = (f"Repository policy changed since {stage} round {round_num} was approved: {', '.join(drift)}. "
                   f"The approval was verified against {snapshot.relative_to(run_dir).as_posix()}/.")
        if strict_current_policy:
            raise ValueError(message + " Rerun the review under the current policy (--strict-current-policy).")
        if policy_warnings is not None:
            policy_warnings.append(message)
    blockers = load_tier_a_blockers(run_dir, stage, [])
    if blockers:
        raise ValueError(f"Deterministic evidence no longer passes: {blockers}")
    if stage == "stage3" and upstream_runs(run_dir):
        errors = check_upstream(run_dir, project_root or ROOT, fixture)
        if errors:
            raise ValueError(f"Upstream Stage 2 approvals no longer verify: {errors}")
    return gate
