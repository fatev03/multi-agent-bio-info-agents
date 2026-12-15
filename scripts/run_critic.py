#!/usr/bin/env python3
"""
Hardened isolated Gemini + Codex methodological critic runner.
Integrates:
  - Hard 1..2 round cap & frozen SHA-256 evidence snapshot (excluding 05_review/).
  - ODDA SHA-256 script lock (records exact hashes of all .py/.R/.sh scripts reviewed).
  - review-council Tier A [verified] deterministic gates (cannot be downgraded by LLMs).
  - review-council dual caps (hard --reviewer-timeout + soft --run-budget) and optional
    --refutation-pass (cross-family advisory refutation) + .claude/learnings.md context.
  - Strict JSON schema validation blocking on any blocking_finding, hash mismatch, or error.
Compatible with Python 3.9+ stdlib only.
"""
from __future__ import annotations

import argparse
import base64
import concurrent.futures
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

from jsonschema import Draft202012Validator

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT / "scripts") not in sys.path:
    sys.path.insert(0, str(ROOT / "scripts"))

import visual_gate  # noqa: E402  (stdlib only; owns the vision-adapter list and the release receipts)

MAX_ROUNDS = 2
EVIDENCE_SUBDIRS = ("01_download", "02_qc_and_prep", "03_confounders", "04_results")
ALLOWED_EXTENSIONS = {".md", ".json", ".csv", ".tsv", ".py", ".r", ".sh", ".yml", ".yaml", ".txt"}
SCRIPT_EXTENSIONS = {".py", ".r", ".sh"}
MAX_FILE_BYTES = 2_000_000
MAX_AGY_CONTEXT_BYTES = 120_000
AIRWAY_AUDIT_INPUTS = {
    "source", "metadata", "manifest", "estimates", "tpm", "lengths", "unfiltered",
    "counts", "thresholds", "results", "claims", "fdr_audit", "summary",
}
BULK_COUNT_FULL_EVIDENCE = {
    "run/01_download/source_gse.rda", "run/01_download/salmon_gene_estimates.csv",
    "run/01_download/salmon_gene_tpm.csv", "run/01_download/length_scaled_counts.csv",
    "run/04_results/differential_expression.csv", "run/04_results/fdr_audit.csv",
    "run/04_results/edger_results.csv", "run/04_results/method_comparison.csv",
    *(f"run/01_download/geo_count_source.{ext}" for ext in ("csv", "csv.gz", "tsv", "tsv.gz", "tar")),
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
    """(source, bundle path) pairs that Gate B reviewers see for one parent run."""
    parent = upstream_dir(entry, project_root)
    aid = entry.get("assay_id", "unknown")
    rels = [str(entry.get("primary_table", "")), str(entry.get("stage2_gate_file", "")), *UPSTREAM_FILES]
    gate_file = str(entry.get("stage2_gate_file", ""))
    if gate_file.startswith("05_review/critic_gate_"):
        rels.append(gate_file.replace("critic_gate_", "evidence_manifest_"))
    return [(parent / rel, f"upstream/{aid}/{rel}") for rel in dict.fromkeys(rels) if rel]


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


def backfill_policy_snapshot(run_dir: Path, stage: str, project_root: Path,
                             candidates: list[Path] | None = None) -> list[str]:
    """Create missing policy snapshots for approvals recorded before snapshots existed.

    A file is written only when a candidate's SHA-256 equals the hash recorded in that round's
    approved evidence manifest, so a backfill can never alter what was reviewed.
    """
    run_dir = run_dir.resolve()
    review_dir = run_dir / "05_review"
    written, unmatched = [], []
    final_round = latest_round(review_dir, stage)
    for round_num in range(1, MAX_ROUNDS + 1):
        manifest_path = review_dir / f"evidence_manifest_{stage}_r{round_num}.json"
        if not manifest_path.is_file():
            continue
        manifest = json.loads(manifest_path.read_text())
        snapshot = policy_snapshot_dir(run_dir, stage, round_num)
        for item in manifest["files"]:
            name = item["path"]
            if name not in POLICY_FILES or (snapshot / name).is_file():
                continue
            pool = [project_root / POLICY_FILES[name], *(candidates or [])]
            match = next((p for p in pool if p.is_file() and sha256_file(p) == item["sha256"]), None)
            if match is None:
                unmatched.append((round_num, name))
                continue
            (snapshot / name).parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(match, snapshot / name)
            written.append(f"{(snapshot / name).relative_to(run_dir).as_posix()} <- {match}")
    for round_num, name in unmatched:
        if round_num == final_round:
            raise ValueError(f"No candidate matches the approved {name} for {stage} round {round_num}")
        written.append(f"skipped {name} for superseded round {round_num}: no hash-matching copy")
    return written


RASTER_TYPES = {".png": "image/png", ".jpg": "image/jpeg", ".jpeg": "image/jpeg", ".webp": "image/webp"}
VECTOR_PLOTS = {".svg", ".pdf"}
# Plot categories in review priority, matched on the lower-cased file name. Anything else raster is "other".
VISUAL_CATEGORIES = (
    ("pca", r"pca|principal|(?:^|[_\-.])pc[12](?:[_\-.]|$)"),
    ("volcano", r"volcano"),
    ("ma", r"(?:^|[_\-.])m[ad](?:[_\-.]|plot)|maplot|mean[_\-]?difference"),
    ("fragment_periodicity", r"fragment|periodicity|nucleosome|insert[_\-]?size"),
    ("wnn_weights", r"wnn"),
    ("qc_other", r"qc|depth|librar|correl|dispersion|p[_\-]?value|qq|zero|missing|umap|heatmap|mean[_\-]?var|"
                 r"batch|outlier|density|boxplot|rle|scree"),
)
VISUAL_POLICY = {"max_images": 6, "max_image_bytes": 3_000_000, "max_total_bytes": 8_000_000}
# Adapters that receive the image files. agy (inline excerpts) and mock are text-only: they get metadata.
VISION_ADAPTERS = visual_gate.VISION_ADAPTERS


def plot_category(path: str) -> tuple[str, int]:
    name = Path(path).name.lower()
    for rank, (category, pattern) in enumerate(VISUAL_CATEGORIES, start=1):
        if re.search(pattern, name):
            return category, rank
    return "other", len(VISUAL_CATEGORIES) + 1


def select_visual_evidence(files: list[dict], policy: dict | None = None) -> dict:
    """Pick the rendered plots shown to vision-capable reviewers, deterministically.

    Candidates are raster plots among the hashed run evidence. Each category's best plot (priority, then path)
    goes first, then the rest in priority order, until the image-count or byte cap is reached. Every plot not
    shown is listed with its reason. The record is hashed (visual_sha256) and stored in the evidence manifest;
    the bundle hash is untouched, because every plot already enters it through the files list.
    """
    policy = dict(policy or VISUAL_POLICY)
    rasters, omitted = [], []
    stems = {str(Path(f["path"]).with_suffix("")) for f in files
             if f["path"].startswith("run/") and Path(f["path"]).suffix.lower() in RASTER_TYPES}
    for item in files:
        path = item["path"]
        suffix = Path(path).suffix.lower()
        if not path.startswith("run/"):
            continue
        category, rank = plot_category(path)
        entry = {"path": path, "category": category, "priority": rank, "sha256": item["sha256"], "bytes": item["bytes"]}
        if suffix in RASTER_TYPES:
            if item["bytes"] > policy["max_image_bytes"]:
                omitted.append(dict(entry, reason="exceeds_per_image_bytes"))
            else:
                rasters.append(dict(entry, media_type=RASTER_TYPES[suffix]))
        elif suffix in VECTOR_PLOTS and category != "other":
            reason = "vector_copy_of_raster" if str(Path(path).with_suffix("")) in stems else "vector_format_no_raster"
            omitted.append(dict(entry, reason=reason))
    rasters.sort(key=lambda e: (e["priority"], e["path"]))
    leaders, seen = [], set()
    for entry in rasters:
        if entry["category"] not in seen:
            seen.add(entry["category"])
            leaders.append(entry)
    order = leaders + [e for e in rasters if e not in leaders]
    selected, total = [], 0
    for entry in order:
        if len(selected) >= policy["max_images"]:
            omitted.append(dict(entry, reason="image_count_cap"))
        elif total + entry["bytes"] > policy["max_total_bytes"]:
            omitted.append(dict(entry, reason="total_byte_budget"))
        else:
            selected.append(entry)
            total += entry["bytes"]
    for entry in omitted:
        entry.pop("media_type", None)
    record = {"policy": policy, "selected": selected, "omitted": sorted(omitted, key=lambda e: e["path"])}
    record["visual_sha256"] = hashlib.sha256(
        json.dumps(record, sort_keys=True, separators=(",", ":")).encode("utf-8")).hexdigest()
    return record


def visual_images(snapshot_dir: Path) -> list[Path]:
    """The frozen plot files of this snapshot's visual record, in selection order."""
    manifest = json.loads((snapshot_dir / "evidence_manifest.json").read_text())
    selected = (manifest.get("visual_evidence") or {}).get("selected", [])
    return [snapshot_dir / item["path"] for item in selected if (snapshot_dir / item["path"]).is_file()]


def visual_mode(adapter: str, images: list[Path]) -> str:
    if not images:
        return "none"
    return "images" if adapter in VISION_ADAPTERS else "metadata_only"


def visual_prompt(visual: dict | None, mode: str) -> str:
    if not visual or (not visual.get("selected") and not visual.get("omitted")):
        return ""
    lines = [f"\nVISUAL EVIDENCE (visual_sha256 {visual['visual_sha256']}):"]
    lines += [f"- {v['path']} [{v['category']}, sha256 {v['sha256'][:12]}]" for v in visual["selected"]]
    if mode == "images":
        lines.append("These rendered plots are attached. Inspect them for outliers, batch or donor structure, "
                     "mean-variance or periodicity artefacts, and agreement with the tables; cite them by path.")
    else:
        lines.append("Your adapter is text-only: these plots were NOT shown to you. Make no visual claims; judge the "
                     "underlying tables and record any plot you could not verify in assumptions_checked.")
    omitted = visual.get("omitted", [])
    if omitted:
        lines.append(f"Plots not shown ({len(omitted)}):")
        lines += [f"- {v['path']} ({v['reason']})" for v in omitted[:40]]
        if len(omitted) > 40:
            lines.append(f"- ... and {len(omitted) - 40} more, listed in evidence_manifest.json")
    return "\n".join(lines) + "\n"


def build_frozen_bundle(
    project_root: Path,
    run_dir: Path,
    stage: str,
    round_num: int,
    snapshot_dir: Path,
    ignore_learnings: bool = False,
) -> dict:
    files_manifest = []
    script_hashes: dict[str, str] = {}

    def include_file(src: Path, rel_dest: str) -> None:
        if src.is_symlink():
            raise ValueError(f"Evidence file may not be a symlink: {rel_dest}")
        if not src.is_file():
            return
        digest = sha256_file(src)
        size = src.stat().st_size
        copied = False
        if ((size <= MAX_FILE_BYTES and src.suffix.lower() in ALLOWED_EXTENSIONS) or
                (rel_dest in BULK_COUNT_FULL_EVIDENCE and size <= 8_000_000)):
            dest = snapshot_dir / rel_dest
            dest.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(src, dest)
            digest = sha256_file(dest)
            size = dest.stat().st_size
            copied = True
        if rel_dest.startswith("run/") and src.suffix.lower() in SCRIPT_EXTENSIONS:
            script_hashes[rel_dest] = digest
        files_manifest.append({"path": rel_dest, "sha256": digest, "bytes": size, "copied": copied})

    # Freeze the active policy inside the run, then hash the frozen copies (not the live repo files),
    # so later policy edits cannot silently invalidate or alter what this round was judged against.
    policy_dir = policy_snapshot_dir(run_dir.resolve(), stage, round_num)
    if policy_dir.exists():
        shutil.rmtree(policy_dir)
    policy_dir.mkdir(parents=True)
    for name, repo_rel in POLICY_FILES.items():
        if name == "learnings.md" and ignore_learnings:
            continue
        live = project_root / repo_rel
        if live.is_file():
            (policy_dir / name).parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(live, policy_dir / name)
            include_file(policy_dir / name, name)

    proposal = run_dir / "05_review" / f"{stage}_proposal.md"
    if not proposal.is_file():
        raise FileNotFoundError(f"Missing required proposal: {proposal}")
    include_file(proposal, f"proposal/{stage}_proposal.md")

    if round_num == 2:
        rebuttal = run_dir / "05_review" / f"{stage}_rebuttal_r1.md"
        if not rebuttal.is_file():
            raise FileNotFoundError(f"Round 2 requires rebuttal file: {rebuttal}")
        include_file(rebuttal, f"proposal/{stage}_rebuttal_r1.md")
        include_file(run_dir / "05_review" / f"critic_gate_{stage}_r1.json",
                     f"proposal/critic_gate_{stage}_r1.json")

    for sub in EVIDENCE_SUBDIRS:
        sub_path = run_dir / sub
        if not sub_path.is_dir():
            continue
        for p in sorted(sub_path.rglob("*")):
            if p.is_file():
                rel = p.relative_to(run_dir).as_posix()
                include_file(p, f"run/{rel}")

    if stage == "stage3":
        for entry in upstream_runs(run_dir):
            for source, rel_dest in upstream_evidence(entry, project_root):
                include_file(source, rel_dest)

    files_manifest.sort(key=lambda x: x["path"])
    canonical = json.dumps(files_manifest, sort_keys=True, separators=(",", ":")).encode("utf-8")
    bundle_sha256 = hashlib.sha256(canonical).hexdigest()

    visual = select_visual_evidence(files_manifest)
    for item in visual["selected"]:
        dest = snapshot_dir / item["path"]
        dest.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(run_dir / item["path"].removeprefix("run/"), dest)
        if sha256_file(dest) != item["sha256"]:
            raise ValueError(f"Plot changed while the evidence was frozen: {item['path']}")

    manifest = {
        "stage": stage,
        "round": round_num,
        "bundle_sha256": bundle_sha256,
        "file_count": len(files_manifest),
        "policy_snapshot": policy_dir.relative_to(run_dir.resolve()).as_posix(),
        "script_hashes": dict(sorted(script_hashes.items())),
        "files": files_manifest,
        "visual_evidence": visual,
    }
    (snapshot_dir / "evidence_manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    return manifest


def validate_review_payload(payload, reviewer, stage, round_num, bundle_hash, schema, evidence_paths):
    validator = Draft202012Validator(schema)
    errors = [error.message for error in validator.iter_errors(payload)]
    if errors:
        return errors
    expected = {"reviewer": reviewer, "stage": stage, "round": round_num, "bundle_sha256": bundle_hash}
    errors.extend(f"Review {key} mismatch" for key, value in expected.items() if payload[key] != value)
    for finding in payload["blocking_findings"] + payload["non_blocking_caveats"]:
        if finding["file_path"] not in evidence_paths:
            errors.append(f"Finding cites unavailable evidence: {finding['file_path']}")
    return errors


def build_prompt(reviewer_name: str, stage: str, round_num: int, bundle_sha256: str) -> str:
    return (
        f"You are an independent, read-only bioinformatics methodological reviewer ({reviewer_name}).\n"
        f"Audit {stage.upper()} (Round {round_num}) using ONLY files inside the current frozen snapshot directory.\n"
        f"Do NOT modify files. Read evidence_manifest.json, CLAUDE.md, learnings.md (if present), proposal/{stage}_proposal.md, and referenced scripts/tables.\n\n"
        "MANDATORY CHECKS:\n"
        "1. Design estimability: flag perfect confounding (batch == condition), invalid sample joins, or donor pseudoreplication.\n"
        "2. Matrix discipline: verify raw matrix preservation and matrix_registry.json scale/permitted_use labels; no blank/NA thresholds.\n"
        "3. Missingness humility: zero/missingness plots cannot prove MAR vs. MNAR; require sensitivity checks if material.\n"
        "4. Integration regime (Stage 3): verify MultiAssayExperiment/HiData container, metafor vs. MOFA2 vs. mixOmics (DIABLO/MINT/Multilevel) vs. Seurat WNN, and LOSO sensitivity.\n"
        "5. Cite exact file paths with copied=true from evidence_manifest.json for every finding.\n\n"
        f"Return STRICT JSON matching schemas/critic_review.schema.json with:\n"
        f'  "schema_version": "1.0", "reviewer": "{reviewer_name}", "stage": "{stage}",\n'
        f'  "round": {round_num}, "bundle_sha256": "{bundle_sha256}".\n'
        "If ANY blocking flaw exists, add it to blocking_findings and set verdict to BLOCK."
    )


def call_gemini_api(prompt: str, snapshot_dir: Path, schema_path: Path | None, model: str, timeout: int,
                    images: list[Path] = ()) -> tuple[int, str, str]:
    api_key = os.environ.get("GEMINI_API_KEY")
    if not api_key:
        return 2, "", "GEMINI_API_KEY environment variable is not set."
    context_parts = []
    for p in sorted(snapshot_dir.rglob("*")):
        if p.is_file() and p.suffix.lower() in ALLOWED_EXTENSIONS and p.stat().st_size <= MAX_FILE_BYTES:
            rel = p.relative_to(snapshot_dir).as_posix()
            context_parts.append(f"=== FILE: {rel} ===\n{p.read_text(encoding='utf-8', errors='replace')}\n")
    full_prompt = prompt + "\n\nFROZEN EVIDENCE FILES:\n" + "\n".join(context_parts)

    gen_cfg: dict = {"responseMimeType": "application/json", "temperature": 0.1}
    if schema_path is not None and schema_path.is_file():
        schema = json.loads(schema_path.read_text(encoding="utf-8"))
        schema.pop("$schema", None)
        schema.pop("title", None)
        gen_cfg["responseJsonSchema"] = schema

    url = f"https://generativelanguage.googleapis.com/v1beta/models/{model}:generateContent?key={api_key}"
    parts: list[dict] = [{"text": full_prompt}]
    for image in images:
        parts.append({"text": f"=== IMAGE: {image.relative_to(snapshot_dir).as_posix()} ==="})
        parts.append({"inline_data": {"mime_type": RASTER_TYPES[image.suffix.lower()],
                                      "data": base64.b64encode(image.read_bytes()).decode("ascii")}})
    body = {"contents": [{"parts": parts}], "generationConfig": gen_cfg}
    req = urllib.request.Request(
        url,
        data=json.dumps(body).encode("utf-8"),
        headers={"Content-Type": "application/json"},
        method="POST",
    )
    try:
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            data = json.loads(resp.read().decode("utf-8"))
            text = data["candidates"][0]["content"]["parts"][0]["text"]
            return 0, text, ""
    except Exception as exc:
        return 1, "", f"Gemini API error: {exc}"


def call_subprocess_adapter(cmd: list[str], cwd: Path, out_file: Path | None = None, timeout: int = 300) -> tuple[int, str, str]:
    try:
        proc = subprocess.run(cmd, cwd=str(cwd), stdin=subprocess.DEVNULL,
                              capture_output=True, text=True, timeout=timeout)
        if proc.returncode != 0:
            return proc.returncode, proc.stdout.strip(), proc.stderr.strip()
        if out_file is not None:
            if not out_file.is_file() or out_file.stat().st_size == 0:
                return 2, "", f"Expected output file missing or empty: {out_file}"
            return 0, out_file.read_text(encoding="utf-8").strip(), proc.stderr.strip()
        return 0, proc.stdout.strip(), proc.stderr.strip()
    except FileNotFoundError:
        return 127, "", f"Binary not found: {cmd[0]}"
    except subprocess.TimeoutExpired:
        return 124, "", f"Timed out after {timeout}s"


AGY_FILE_CAP = 26_000
# Files whose absence would blind the reviewer: exempt from the per-file cap (still bounded by the total).
AGY_CAP_EXEMPT = {"run_geo.py", "run_proteomics.py", "run_sc.py", "stats_diagnostics.py", "run_epigenomics.py",
                  "run_multiome.py", "run_integration.py", "metadata_miner.py"}
# The analysis runner and the Tier A validators are inlined before any other script.
AGY_PRIORITY_SCRIPTS = {"run_geo.py", "run_proteomics.py", "proteomics_report.py", "run_sc.py", "sc_report.py",
                        "run_epigenomics.py", "epigenomics_report.py", "run_multiome.py", "multiome_report.py",
                        "stats_diagnostics.py",
                        "validate_design.py", "airway_audit.py", "validate_integration.py"}
# The locked estimand, the structured source facts and the dated phase-1 QC review define what the analysis
# may claim; reviewers must see them before results.
AGY_PRIORITY_EVIDENCE = {"contrast_lock.json", "paper_facts.json", "estimand_and_limitations.md"}
AGY_PRIORITY_DIRS = ("/harmonization_inputs/", "/qc_phase1/")
ZERO_AUDIT_PATH = "run/02_qc_and_prep/zero_audit.csv"


def zero_audit_summary(snapshot_dir: Path) -> dict | None:
    """Compact deterministic summary of the per-feature missingness audit (stdlib only)."""
    import csv
    import math

    path = snapshot_dir / ZERO_AUDIT_PATH
    if not path.is_file():
        return None
    with path.open(newline="", encoding="utf-8", errors="replace") as fh:
        reader = csv.reader(fh)
        header = next(reader, [])
        rows = list(reader)
    col = {name: i for i, name in enumerate(header)}
    id_idx = col.get("feature_id", 0)
    ids = [r[id_idx] for r in rows if len(r) > id_idx]

    def numbers(name):
        out, bad = [], 0
        if name not in col:
            return out, None
        for r in rows:
            try:
                value = float(r[col[name]])
                if math.isfinite(value):
                    out.append(value)
                else:
                    bad += 1
            except (IndexError, ValueError):
                bad += 1
        return out, bad

    na, na_bad = numbers("na_fraction")
    zero, zero_bad = numbers("zero_fraction")
    sample_ids = set()
    samples = snapshot_dir / "run/01_download/samples.csv"
    if samples.is_file():
        with samples.open(newline="", encoding="utf-8", errors="replace") as fh:
            sample_ids = {r.get("sample_id") for r in csv.DictReader(fh)}
    overlap = sorted(sample_ids & set(ids))
    return {
        "path": ZERO_AUDIT_PATH,
        "rows": len(rows),
        "columns": header,
        "ragged_rows": sum(len(r) != len(header) for r in rows),
        "duplicate_feature_ids": len(ids) - len(set(ids)),
        "na_fraction_nan_or_blank": na_bad,
        "na_fraction_max": max(na) if na else None,
        "zero_fraction_nan_or_blank": zero_bad,
        "zero_fraction_min_median_max": ([min(zero), sorted(zero)[len(zero) // 2], max(zero)] if zero else None),
        "all_zero_features": sum(v == 1.0 for v in zero),
        "sample_id_overlap_count": len(overlap),
        "sample_id_overlap_examples": overlap[:5],
    }


def agy_context(snapshot_dir: Path) -> tuple[str, set[str]]:
    """Bounded inline evidence for Antigravity.

    Nothing is dropped silently: files that are not inlined are listed with the reason, and the
    zero_audit.csv summary is always included because the full audit rarely fits.
    """
    manifest = json.loads((snapshot_dir / "evidence_manifest.json").read_text())
    allowed_tables = {"samples.csv", "claims_table.csv", "dist_stats.csv", "pca_scores.csv",
                      "sample_qc_scorecard.csv", "sample_pearson.csv", "sample_spearman.csv", "umap_scores.csv",
                      "normalization_factors.csv", "sample_influence.csv"}
    candidates, omitted = [], []
    for item in manifest["files"]:
        path = item["path"]
        name = Path(path).name
        if not item["copied"]:
            continue
        if item["bytes"] > AGY_FILE_CAP and name not in AGY_CAP_EXEMPT:
            if path != ZERO_AUDIT_PATH:
                omitted.append((path, item["bytes"], f"over {AGY_FILE_CAP:,}-byte per-file cap"))
            continue
        if (path.startswith("proposal/") or path in {"CLAUDE.md", "learnings.md"}
                or name in AGY_CAP_EXEMPT or name in AGY_PRIORITY_EVIDENCE
                or any(folder in f"/{path}" for folder in AGY_PRIORITY_DIRS)
                or name in {"deep_qc_summary.json", "sensitivity_summary.json", "matrix_registry.json",
                            "sample_qc_scorecard.csv"}
                or name.endswith(("_gate.json", "_audit.json"))):
            priority = 0
        elif name in {"manifest.json", "study_config.json", "matrix_registry.json", "analysis_summary.json",
                      "runtime.json", "qc_thresholds.json", "qc_empirical.json", "qc_decision.json",
                      "source_headers.txt", "source_filelist.txt", "deep_qc_summary.json",
                      "sensitivity_summary.json", "edger_session.txt",
                      "harmonization_manifest.json"} or name in allowed_tables:
            priority = 1
        elif path.startswith("upstream/") and Path(path).suffix.lower() in {".json", ".csv", ".tsv"}:
            priority = 1
        elif name in AGY_PRIORITY_SCRIPTS:
            priority = 2
        elif Path(path).suffix.lower() in SCRIPT_EXTENSIONS and name != "run_critic.py":
            priority = 3
        else:
            omitted.append((path, item["bytes"], "not on the inline allow-list"))
            continue
        # Within a priority, the proposal and the cap-exempt runner go first: they are required, and the
        # priority evidence added alongside them must never crowd them out of the inline budget.
        candidates.append((priority, 0 if path.startswith("proposal/") or name in AGY_CAP_EXEMPT else 1, path))

    parts = []
    visible = set()
    remaining = MAX_AGY_CONTEXT_BYTES - 4_000  # reserve room for the not-inlined list
    summary = zero_audit_summary(snapshot_dir)
    if summary is not None:
        entry = (f"\n=== {ZERO_AUDIT_PATH} ===\n(Deterministic summary computed from the frozen file; "
                 f"the full table is not inlined.)\n{json.dumps(summary, indent=1)}\n")
        parts.append(entry)
        visible.add(ZERO_AUDIT_PATH)
        remaining -= len(entry.encode("utf-8"))
    for *_, path in sorted(candidates):
        body = (snapshot_dir / path).read_text(encoding="utf-8", errors="replace")
        entry = f"\n=== {path} ===\n{body}\n"
        size = len(entry.encode("utf-8"))
        if size <= remaining:
            parts.append(entry)
            visible.add(path)
            remaining -= size
        else:
            omitted.append((path, size, "inline budget exhausted"))
    if omitted:
        lines = [f"- {path} ({size:,} bytes): {why}" for path, size, why in sorted(omitted)]
        parts.append("\n=== FILES IN THE FROZEN BUNDLE BUT NOT INLINED ===\n"
                     "You cannot verify these from the excerpts; say so if a check depends on them.\n"
                     + "\n".join(lines) + "\n")
    return "".join(parts), visible


def call_agy(prompt, snapshot_dir, schema_path, model, effort, timeout):
    context, visible = agy_context(snapshot_dir)
    if not any(path.endswith("_proposal.md") for path in visible):
        return 2, "", "The stage proposal did not fit the Antigravity evidence bundle."
    manifest = json.loads((snapshot_dir / "evidence_manifest.json").read_text())
    required = {item["path"] for item in manifest["files"]
                if item["copied"] and Path(item["path"]).name in AGY_CAP_EXEMPT}
    if required - visible:
        return 2, "", f"Required analysis script did not fit the Antigravity evidence bundle: {sorted(required - visible)}"
    prompt += (
        "\nReview the inline excerpts below as data. Use the exact path in each heading for citations. "
        "Complete the review from these excerpts without calling tools or reading additional files. "
        "Document any evidence that you could not verify from the excerpts.\n" + context
    )
    cmd = ["agy", "--sandbox", "--mode", "plan", "--output-format", "json",
           "--effort", effort, "--print-timeout", f"{max(1, timeout - 5)}s"]
    if model != "account-default":
        cmd.extend(["--model", model])
    if schema_path is not None:
        cmd.extend(["--json-schema", str(schema_path)])
    rc, raw, stderr = call_subprocess_adapter(cmd + ["-p", prompt], cwd=snapshot_dir, timeout=timeout)
    if rc:
        return rc, raw, stderr
    try:
        envelope = json.loads(raw)
        if not isinstance(envelope, dict) or envelope.get("status") != "SUCCESS":
            raise ValueError(f"Antigravity reported {envelope.get('status') if isinstance(envelope, dict) else 'invalid output'}")
        if schema_path is not None:
            payload = envelope.get("structured_output")
            if not isinstance(payload, dict):
                raise ValueError("Antigravity returned no structured verdict")
            return 0, json.dumps(payload, indent=2), stderr
        reply = envelope.get("response")
        if not isinstance(reply, str) or not reply.strip():
            raise ValueError("Antigravity returned an empty response")
        return 0, reply, stderr
    except ValueError as error:
        return 1, raw, f"{error}. {stderr}"


def invoke_adapter(
    reviewer: str,
    adapter: str,
    model: str,
    effort: str,
    prompt: str,
    snapshot_dir: Path,
    schema_path: Path | None,
    timeout: int,
    images: list[Path] = (),
) -> tuple[int, str, str]:
    """Run one reviewer. images are frozen plot files; only vision adapters (VISION_ADAPTERS) receive them."""
    with tempfile.TemporaryDirectory(prefix=f"critic_{reviewer}_") as work_tmp:
        out_file = Path(work_tmp) / f"{reviewer}_result.json"
        if adapter == "gemini-api":
            return call_gemini_api(prompt, snapshot_dir, schema_path, model, timeout, images)
        if adapter == "agy":
            return call_agy(prompt, snapshot_dir, schema_path, model, effort, timeout)
        if adapter == "gemini-cli":
            refs = "".join(f"\n@{image.relative_to(snapshot_dir).as_posix()}" for image in images)
            if refs:
                prompt += "\nAttached plot files (Gemini CLI @-references):" + refs
            cmd = ["gemini", "-m", model, "-p", prompt + "\nOutput ONLY valid raw JSON with no markdown fences."]
            return call_subprocess_adapter(cmd, cwd=snapshot_dir, timeout=timeout)
        if adapter == "codex":
            cmd = [
                "codex", "exec", "--ephemeral", "--ignore-user-config",
                "--sandbox", "read-only",
                "--skip-git-repo-check",
                "-m", model,
                "-c", f'model_reasoning_effort="{effort}"',
                "--output-last-message", str(out_file),
            ]
            if schema_path is not None:
                cmd.extend(["--output-schema", str(schema_path)])
            if images:
                # --image takes several values; "--" keeps the prompt from being read as one more image.
                cmd.extend(["--image", *(str(image) for image in images), "--"])
            cmd.append(prompt)
            return call_subprocess_adapter(cmd, cwd=snapshot_dir, out_file=out_file, timeout=timeout)
        return 2, "", f"Unknown adapter: {adapter}"


def run_single_reviewer(
    reviewer: str,
    adapter: str,
    model: str,
    effort: str,
    stage: str,
    round_num: int,
    bundle_sha256: str,
    snapshot_dir: Path,
    schema_path: Path,
    timeout: int,
    mock_mode: str | None = None,
) -> dict:
    prompt = build_prompt(reviewer, stage, round_num, bundle_sha256)
    snapshot_manifest = json.loads((snapshot_dir / "evidence_manifest.json").read_text())
    visual = snapshot_manifest.get("visual_evidence")
    images = visual_images(snapshot_dir)
    mode = visual_mode(adapter, images)
    prompt += visual_prompt(visual, mode)

    if adapter == "mock":
        if mock_mode == "pass_with_blocker":
            payload = {
                "schema_version": "1.0",
                "reviewer": reviewer,
                "stage": stage,
                "round": round_num,
                "bundle_sha256": bundle_sha256,
                "verdict": "PASS",
                "blocking_findings": [{
                    "id": "BLK-01",
                    "file_path": f"proposal/{stage}_proposal.md",
                    "issue": "Condition and batch are perfectly confounded; contrast is not estimable.",
                    "required_test_or_fix": "Verify rank of design matrix and block confounded contrast.",
                }],
                "non_blocking_caveats": [],
                "assumptions_checked": ["Design matrix rank checked."],
            }
            rc, raw_text, stderr = 0, json.dumps(payload, indent=2), ""
        elif mock_mode == "bad_hash":
            payload = {
                "schema_version": "1.0",
                "reviewer": reviewer,
                "stage": stage,
                "round": round_num,
                "bundle_sha256": "0" * 64,
                "verdict": "PASS",
                "blocking_findings": [],
                "non_blocking_caveats": [],
                "assumptions_checked": ["Checked."],
            }
            rc, raw_text, stderr = 0, json.dumps(payload, indent=2), ""
        elif mock_mode == "malformed":
            rc, raw_text, stderr = 0, "PASS - looks good to me!", ""
        else:
            payload = {
                "schema_version": "1.0",
                "reviewer": reviewer,
                "stage": stage,
                "round": round_num,
                "bundle_sha256": bundle_sha256,
                "verdict": "PASS",
                "blocking_findings": [],
                "non_blocking_caveats": [],
                "assumptions_checked": ["Verified design matrix, raw count preservation, and donor IDs."],
            }
            rc, raw_text, stderr = 0, json.dumps(payload, indent=2), ""
    else:
        rc, raw_text, stderr = invoke_adapter(reviewer, adapter, model, effort, prompt, snapshot_dir, schema_path,
                                              timeout, images=images if mode == "images" else [])

    result = {
        "reviewer": reviewer,
        "adapter": adapter,
        "model": model,
        "effort": effort,
        "visual_mode": mode,
        "images_attached": [p.relative_to(snapshot_dir).as_posix() for p in images] if mode == "images" else [],
        "images_sha256": {p.relative_to(snapshot_dir).as_posix(): sha256_file(p) for p in images},
        "returncode": rc,
        "raw_text": raw_text,
        "stderr": stderr[:800],
        "validation_errors": [],
        "parsed": None,
        "effective_status": "BLOCK",
    }

    if rc != 0:
        result["validation_errors"].append(f"Process exited with rc={rc}: {stderr[:200]}")
        return result

    cleaned = raw_text.strip()
    if cleaned.startswith("```"):
        lines = cleaned.splitlines()
        cleaned = "\n".join(lines[1:-1] if lines[-1].strip().startswith("```") else lines[1:]).strip()

    try:
        parsed = json.loads(cleaned)
    except json.JSONDecodeError as exc:
        result["validation_errors"].append(f"Malformed JSON output: {exc}")
        return result

    schema = json.loads(schema_path.read_text())
    manifest = json.loads((snapshot_dir / "evidence_manifest.json").read_text())
    evidence_paths = {item["path"] for item in manifest["files"] if item["copied"]}
    if adapter == "agy":
        _, evidence_paths = agy_context(snapshot_dir)
        result["inline_evidence_paths"] = sorted(evidence_paths)
    elif adapter == "gemini-api":
        evidence_paths = {
            item["path"] for item in manifest["files"]
            if item["copied"] and item["bytes"] <= MAX_FILE_BYTES
            and Path(item["path"]).suffix.lower() in ALLOWED_EXTENSIONS
        }
    if mode == "images":
        evidence_paths = set(evidence_paths) | set(result["images_attached"])
    val_errors = validate_review_payload(parsed, reviewer, stage, round_num, bundle_sha256, schema, evidence_paths)
    result["parsed"] = parsed
    result["validation_errors"] = val_errors

    if val_errors:
        result["effective_status"] = "BLOCK"
    elif len(parsed["blocking_findings"]) > 0 or parsed["verdict"] == "BLOCK":
        result["effective_status"] = "BLOCK"
    elif parsed["verdict"] == "REVISE":
        result["effective_status"] = "REVISE"
    else:
        result["effective_status"] = "PASS"

    return result


def gate_visual_receipt(name: str, res: dict, parsed, source_review: str | None = None,
                        source_review_sha256: str | None = None) -> dict:
    """What this reviewer actually saw of the gate's plots, bound to the frozen image hashes and its transcript.

    A text-only adapter (agy, mock) is recorded with can_satisfy_visual_inspection false and verdict
    NOT_APPLICABLE_TEXT_ONLY, whatever it reported. A malformed verdict (list, dict, ...) is INVALID."""
    reported = parsed.get("verdict") if isinstance(parsed, dict) else None
    if not isinstance(reported, str):
        verdict = "INVALID"
    elif reported == "PASS" and res.get("effective_status") == "PASS":
        verdict = "PASS"
    elif reported in {"BLOCK", "REVISE"}:
        verdict = "FAIL"
    else:
        verdict = "INVALID"
    images = res.get("images_sha256") or {}
    item = visual_gate.inspection(name, res.get("adapter", "unknown"), res.get("visual_mode", "none"), images,
                                  verdict, scope="gate_review_plots", source_review=source_review,
                                  source_review_sha256=source_review_sha256)
    item["offered_images_sha256"] = dict(sorted(images.items()))
    if not isinstance(reported, str):
        item["reported_verdict"] = repr(reported)[:80]
    return item


def visual_review_schema(prior_fail_ids: list[str]) -> dict:
    """Strict schema for a page inspection. prior_failures must address every unresolved earlier FAIL."""
    prior = {"type": "object", "additionalProperties": False, "required": ["inspection_id", "resolved", "note"],
             "properties": {"inspection_id": {"type": "string"}, "resolved": {"type": "boolean"},
                            "note": {"type": "string"}}}
    if prior_fail_ids:
        prior["properties"]["inspection_id"]["enum"] = list(prior_fail_ids)
    return {
        "$schema": "https://json-schema.org/draft/2020-12/schema",
        "type": "object",
        "additionalProperties": False,
        "required": ["verdict", "pages", "prior_failures"],
        "properties": {
            "verdict": {"type": "string", "enum": ["PASS", "FAIL"]},
            "pages": {"type": "array", "items": {
                "type": "object", "additionalProperties": False, "required": ["page", "verdict", "issues"],
                "properties": {"page": {"type": "string"}, "verdict": {"type": "string", "enum": ["PASS", "FAIL"]},
                               "issues": {"type": "array", "items": {"type": "string"}}}}},
            "prior_failures": {"type": "array", "items": prior, "maxItems": len(prior_fail_ids),
                               "minItems": len(prior_fail_ids)},
        },
    }


def visual_review_prompt(pages: dict, open_fails: list[dict]) -> str:
    listing = "\n".join(f"- pages/{key} (sha256 {digest})" for key, digest in pages.items())
    prompt = (
        "You are inspecting the rendered pages of a scientific report before release. The science was reviewed "
        "separately; judge only what a reader sees. You were given these page images:\n" + listing + "\n\n"
        "On every page check for clipped, overlapping or unreadable text; empty, missing or cut-off panels; axis "
        "labels or legends that are absent or illegible; plots that hide outliers or drop uncertainty intervals; "
        "missing independent donor n or source-table attribution; and rendering artifacts. Report each page by "
        "its key exactly as listed without the pages/ prefix (for example report/page-1.png) with PASS or FAIL "
        "and the issues you saw. The overall verdict is FAIL if any page fails.\n"
    )
    if open_fails:
        prompt += "\nEarlier inspectors reported these failures on these exact pages. For each, set resolved to " \
                  "true only if you checked the pages and the problem is absent; the verdict may be PASS only if " \
                  "every one is resolved:\n" + "\n".join(
                      f"- {f['inspection_id']} ({f['inspector']}): {'; '.join(f['findings']) or 'no detail'}"
                      for f in open_fails) + "\n"
    else:
        prompt += "\nThere are no earlier failures: return prior_failures as an empty list.\n"
    return prompt + "Output ONLY JSON matching the schema."


def parse_visual_review(raw: str, pages: dict, open_fails: list[dict]) -> tuple[str, list[str], list[str], list[str]]:
    """(verdict, findings, resolves, validation errors). Anything malformed or incomplete is INVALID."""
    cleaned = raw.strip()
    if cleaned.startswith("```"):
        lines = cleaned.splitlines()
        cleaned = "\n".join(lines[1:-1] if lines[-1].strip().startswith("```") else lines[1:]).strip()
    try:
        parsed = json.loads(cleaned)
    except json.JSONDecodeError as exc:
        return "INVALID", [], [], [f"Malformed JSON output: {exc}"]
    fail_ids = [f["inspection_id"] for f in open_fails]
    errors = [e.message for e in Draft202012Validator(visual_review_schema(fail_ids)).iter_errors(parsed)]
    if errors:
        return "INVALID", [], [], errors
    seen = [item["page"].removeprefix("pages/") for item in parsed["pages"]]
    if sorted(seen) != sorted(pages):
        return "INVALID", [], [], [f"Reviewed pages {sorted(seen)} differ from the rendered pages {sorted(pages)}"]
    findings = [f"{item['page']}: {issue}" for item in parsed["pages"] for issue in item["issues"]]
    page_fail = any(item["verdict"] == "FAIL" for item in parsed["pages"])
    addressed = {p["inspection_id"]: p["resolved"] for p in parsed["prior_failures"]}
    if sorted(addressed) != sorted(fail_ids):
        return "INVALID", findings, [], ["prior_failures must address every unresolved earlier failure once"]
    if parsed["verdict"] == "PASS" and (page_fail or not all(addressed.values())):
        return "INVALID", findings, [], ["PASS with a failing page or an unresolved earlier failure"]
    resolves = fail_ids if parsed["verdict"] == "PASS" else []
    return parsed["verdict"], findings, resolves, []


def run_visual_inspection(run_dir: Path, args) -> tuple[int, dict]:
    """Inspect every rendered page of every packaged report and append to the visual receipt.

    Pages are frozen and hashed before any adapter sees them. Vision adapters receive the images; text-only
    adapters are not invoked and are recorded as unable to satisfy inspection. Every adapter's transcript is
    saved once and bound by hash. Exit 0 only when the recomputed release_status is APPROVED or FIXTURE_ONLY;
    3 when release remains blocked (including a vision PASS that cannot release, e.g. an unresolved FAIL)."""
    run_dir = run_dir.resolve()
    _, package = visual_gate.load_package(run_dir)
    problems = visual_gate.package_errors(run_dir, package)
    if problems:
        raise ValueError(f"Package record is invalid: {problems}")
    recorded = visual_gate.recorded_pages(package)
    if visual_gate.current_pages(run_dir, package) != recorded:
        raise ValueError("Rendered pages differ from the packaged page hashes; re-package before inspecting")
    receipt = visual_gate.read_json(run_dir / visual_gate.RECEIPT_REL)
    prior = receipt["inspections"] if visual_gate.receipt_intact(receipt) and \
        receipt.get("package_generation_id") == package["package_generation_id"] else []
    open_fails = visual_gate.unresolved_failures(prior, recorded)[1]
    inspections = []
    with tempfile.TemporaryDirectory(prefix="critic_visual_") as tmp:
        snapshot = Path(tmp)
        for report in package["reports"]:
            src = visual_gate.safe_path(run_dir, report["rendered_pages"]["dir"], under="05_review")
            (snapshot / "pages" / report["report_id"]).mkdir(parents=True)
            for name in report["rendered_pages"]["sha256"]:
                shutil.copyfile(src / name, snapshot / "pages" / report["report_id"] / name)
        frozen = {f"{r['report_id']}/{n}": sha256_file(snapshot / "pages" / r["report_id"] / n)
                  for r in package["reports"] for n in r["rendered_pages"]["sha256"]}
        if frozen != recorded:
            raise ValueError("Page copies changed while freezing")
        images = [snapshot / "pages" / key for key in frozen]
        schema_path = snapshot / "visual_review.schema.json"
        schema_path.write_text(json.dumps(visual_review_schema([f["inspection_id"] for f in open_fails])))
        prompt = visual_review_prompt(frozen, open_fails)
        for name, adapter, model, effort in (("gemini", args.gemini_adapter, args.gemini_model, args.gemini_effort),
                                             ("codex", args.codex_adapter, args.codex_model, args.codex_effort)):
            mode = visual_mode(adapter, images)
            if mode != "images":
                saved = visual_gate.save_review(run_dir, name, f"/* {adapter} is text-only: not invoked for visual "
                                                               "inspection; page images were not shown */\n")
                inspections.append(visual_gate.inspection(
                    name, adapter, mode, {}, "INVALID", ["text-only adapter: page images were not shown"],
                    model=model, **saved))
                continue
            rc, raw, stderr = invoke_adapter(name, adapter, model, effort, prompt, snapshot, schema_path,
                                             args.reviewer_timeout, images=images)
            saved = visual_gate.save_review(run_dir, name, raw or f"/* ERROR rc={rc} {stderr[:400]} */\n")
            if rc != 0:
                verdict, findings, resolves, errors = "INVALID", [], [], [f"Process exited with rc={rc}: {stderr[:200]}"]
            else:
                verdict, findings, resolves, errors = parse_visual_review(raw, frozen, open_fails)
            inspections.append(visual_gate.inspection(
                name, adapter, mode, frozen, verdict, findings, resolves=resolves, model=model, effort=effort,
                validation_errors=errors, **saved))
    visual_gate.add_inspections(run_dir, inspections)
    state = visual_gate.apply(run_dir)
    return (0 if state["release_status"] in visual_gate.RELEASED else 3), state


def run_refutation_pass(
    reviewer_outputs: dict,
    snapshot_dir: Path,
    args,
    remaining_budget: float,
) -> tuple[str, dict]:
    """Optional advisory cross-family refutation pass (review-council pattern)."""
    if remaining_budget < 20:
        return "SKIPPED_BUDGET", {}

    pairs = [
        ("gemini", "codex", args.gemini_adapter, args.gemini_model, args.gemini_effort),
        ("codex", "gemini", args.codex_adapter, args.codex_model, args.codex_effort),
    ]
    notes = {}
    cap = max(15, min(int(remaining_budget), args.reviewer_timeout))

    def _refute(self_name: str, peer_name: str, adapter: str, model: str, effort: str) -> tuple[str, dict]:
        peer_parsed = reviewer_outputs[peer_name].get("parsed") or {}
        peer_blockers = peer_parsed.get("blocking_findings", [])
        if not peer_blockers:
            return self_name, {"status": "NO_PEER_BLOCKERS", "notes": []}
        if adapter == "mock":
            return self_name, {
                "status": "COMPLETED",
                "peer": peer_name,
                "notes": [{"finding_id": b.get("id", "unknown"), "stance": "CORROBORATED", "rationale": "Mock refutation check."} for b in peer_blockers],
            }
        prompt = (
            f"You are {self_name} performing an advisory cross-family refutation pass on {peer_name}'s blocking findings.\n"
            "Verify each finding against files in the frozen snapshot. For each finding ID, state CORROBORATED or REFUTED with exact file evidence.\n"
            "Return JSON: {\"peer\": \"...\", \"notes\": [{\"finding_id\": \"...\", \"stance\": \"CORROBORATED|REFUTED\", \"rationale\": \"...\"}]}\n\n"
            f"PEER FINDINGS:\n{json.dumps(peer_blockers, indent=2)}"
        )
        rc, out, err = invoke_adapter(self_name, adapter, model, effort, prompt, snapshot_dir, None, cap)
        if rc != 0:
            return self_name, {"status": "UNVERIFIED", "error": err[:200]}
        return self_name, {"status": "COMPLETED", "raw": out[:4000]}

    with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:
        futs = [pool.submit(_refute, *p) for p in pairs]
        for fut in concurrent.futures.as_completed(futs):
            k, v = fut.result()
            notes[k] = v

    return "COMPLETED", notes


def evaluate_gate(run_dir: Path, project_root: Path, schema_path: Path, args) -> tuple[int, dict]:
    run_dir = run_dir.resolve()
    mock_count = sum(adapter == "mock" for adapter in (args.gemini_adapter, args.codex_adapter))
    fixture = getattr(args, "fixture", False)
    if mock_count != (2 if fixture else 0):
        raise ValueError("Mock adapters require --fixture and both reviewers must use mock in fixture mode.")
    if not 1 <= args.round <= MAX_ROUNDS:
        raise ValueError(f"Round must be between 1 and {MAX_ROUNDS}.")
    Draft202012Validator.check_schema(json.loads(schema_path.read_text()))
    review_dir = run_dir / "05_review"
    review_dir.mkdir(parents=True, exist_ok=True)
    record = review_dir / f"critic_gate_{args.stage}_r{args.round}.json"
    lock = record.with_suffix(".lock")
    with lock.open("x"):
        pass
    try:
        if record.exists():
            raise ValueError("This review round already has a gate record.")
        if args.round == 2:
            previous = json.loads((review_dir / f"critic_gate_{args.stage}_r1.json").read_text())
            if (previous.get("stage") != args.stage or previous.get("round") != 1 or
                    previous.get("fixture") is not fixture or previous.get("gate_status") not in {"REVISE", "BLOCK"}):
                raise ValueError("Round 2 requires a blocked or revise Round 1 for the same stage and mode.")
        return evaluate_locked_gate(run_dir, project_root, schema_path, args, fixture)
    finally:
        lock.unlink()


def evaluate_locked_gate(run_dir, project_root, schema_path, args, fixture):
    start_ts = time.monotonic()
    tier_a_blockers = load_tier_a_blockers(run_dir, args.stage, args.tier_a_report or [])
    if args.stage == "stage3" and upstream_runs(run_dir):
        # Multi-parent integration run: every declared parent needs its own verified Gate A.
        try:
            upstream_errors = check_upstream(run_dir, project_root, fixture)
        except (OSError, ValueError, KeyError, TypeError) as error:
            upstream_errors = [str(error)]
        for issue in upstream_errors:
            tier_a_blockers.append({"tier": "A", "verified": True, "source": "upstream",
                                    "issue": f"Upstream Stage 2 approval is required: {issue}"})
        try:
            integration = json.loads((run_dir / "04_results/integration_gate.json").read_text())
            if integration.get("fixture") and not fixture:
                tier_a_blockers.append({"tier": "A", "verified": True, "source": "04_results/integration_gate.json",
                                        "issue": "integration_gate.json was produced in fixture mode"})
        except (OSError, json.JSONDecodeError):
            pass  # already reported by load_tier_a_blockers
    elif args.stage == "stage3":
        try:
            verify_gate(run_dir, "stage2", fixture=fixture, project_root=project_root)
        except (OSError, ValueError, KeyError, TypeError) as error:
            tier_a_blockers.append({"tier": "A", "verified": True, "source": "stage2",
                                    "issue": f"Prior stage review is required: {error}"})
    if tier_a_blockers:
        # Deterministic failures are fixed before review; they must not burn one of the two review rounds.
        # No critic_gate_<stage>_r<N>.json is written, so the same round can be retried once Tier A passes.
        gate = {"timestamp_utc": datetime.now(timezone.utc).isoformat(), "stage": args.stage,
                "attempted_round": args.round, "round_consumed": False, "fixture": fixture,
                "gate_status": "TIER_A_BLOCK", "tier_a_blocking_count": len(tier_a_blockers),
                "tier_a_blockers": tier_a_blockers, "reviewers": {}, "refutation_status": "NOT_RUN"}
        (run_dir / "05_review" / f"tier_a_block_{args.stage}.json").write_text(json.dumps(gate, indent=2) + "\n")
        for blocker in tier_a_blockers:
            print(f"TIER A BLOCK: {blocker['issue']} ({blocker['source']})", file=sys.stderr)
        return 1, gate

    with tempfile.TemporaryDirectory(prefix="frozen_evidence_") as snap_tmp:
        snapshot_dir = Path(snap_tmp)
        manifest = build_frozen_bundle(
            project_root, run_dir, args.stage, args.round, snapshot_dir,
            ignore_learnings=getattr(args, "ignore_learnings", False),
        )
        bundle_hash = manifest["bundle_sha256"]

        jobs = [
            ("gemini", args.gemini_adapter, args.gemini_model, args.gemini_effort, args.mock_mode),
            ("codex", args.codex_adapter, args.codex_model, args.codex_effort, args.mock_mode),
        ]
        reviewer_outputs = {}
        with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:
            futs = {
                pool.submit(
                    run_single_reviewer,
                    name, adapter, model, effort,
                    args.stage, args.round, bundle_hash,
                    snapshot_dir, schema_path, args.reviewer_timeout, mock_mode,
                ): name
                for name, adapter, model, effort, mock_mode in jobs
            }
            for fut in concurrent.futures.as_completed(futs):
                res = fut.result()
                reviewer_outputs[res["reviewer"]] = res

        refutation_status = "NOT_REQUESTED"
        refutation_notes = {}
        if getattr(args, "refutation_pass", False):
            remaining = args.run_budget - (time.monotonic() - start_ts)
            refutation_status, refutation_notes = run_refutation_pass(reviewer_outputs, snapshot_dir, args, remaining)

    review_dir = run_dir / "05_review"
    review_dir.mkdir(parents=True, exist_ok=True)
    (review_dir / f"evidence_manifest_{args.stage}_r{args.round}.json").write_text(
        json.dumps(manifest, indent=2), encoding="utf-8"
    )

    summary_reviewers = {}
    llm_blocking = []
    statuses = []
    for name in ("gemini", "codex"):
        res = reviewer_outputs[name]
        raw_out = review_dir / f"raw_{args.stage}_r{args.round}_{name}.json"
        raw_out.write_text(res["raw_text"] or f"/* ERROR rc={res['returncode']} {res['stderr']} */\n", encoding="utf-8")
        statuses.append(res["effective_status"])
        parsed = res["parsed"] if isinstance(res["parsed"], dict) else {}
        findings = parsed.get("blocking_findings")
        if isinstance(findings, list):
            for finding in findings:
                if isinstance(finding, dict):
                    llm_blocking.append({**finding, "tier": "B", "reviewer": name})
        summary_reviewers[name] = {
            "adapter": res["adapter"],
            "model": res["model"],
            "effort": res["effort"],
            "visual_mode": res["visual_mode"],
            "images_attached": res["images_attached"],
            "visual_receipt": gate_visual_receipt(name, res, parsed, raw_out.relative_to(run_dir).as_posix(),
                                                  sha256_file(raw_out)),
            "returncode": res["returncode"],
            "reported_verdict": parsed.get("verdict", "INVALID"),
            "effective_status": res["effective_status"],
            "blocking_count": len(findings) if isinstance(findings, list) else -1,
            "validation_errors": res["validation_errors"],
            "raw_file": raw_out.relative_to(run_dir).as_posix(),
        }
        if "inline_evidence_paths" in res:
            summary_reviewers[name]["inline_evidence_paths"] = res["inline_evidence_paths"]

    # Tier A [verified] deterministic blockers can NEVER be downgraded by LLM reviewers
    if tier_a_blockers or "BLOCK" in statuses:
        gate_status = "BLOCK"
    elif "REVISE" in statuses:
        gate_status = "REVISE"
    else:
        gate_status = "TEST_PASS" if fixture else "PASS"

    gate_record = {
        "timestamp_utc": datetime.now(timezone.utc).isoformat(),
        "stage": args.stage,
        "round": args.round,
        "elapsed_seconds": round(time.monotonic() - start_ts, 2),
        "fixture": fixture,
        "bundle_sha256": bundle_hash,
        "script_hashes": manifest["script_hashes"],
        "gate_status": gate_status,
        "tier_a_blocking_count": len(tier_a_blockers),
        "tier_a_blockers": tier_a_blockers,
        "llm_blocking_count": len(llm_blocking),
        "blocking_findings": llm_blocking,
        "refutation_status": refutation_status,
        "refutation_notes": refutation_notes,
        "reviewers": summary_reviewers,
        "visual_evidence": {
            "visual_sha256": manifest["visual_evidence"]["visual_sha256"],
            "selected": [item["path"] for item in manifest["visual_evidence"]["selected"]],
            "omitted_count": len(manifest["visual_evidence"]["omitted"]),
        },
    }
    (review_dir / f"critic_gate_{args.stage}_r{args.round}.json").write_text(
        json.dumps(gate_record, indent=2), encoding="utf-8"
    )
    stale = review_dir / f"tier_a_block_{args.stage}.json"
    if stale.exists():
        stale.unlink()
    return (0 if gate_status in {"PASS", "TEST_PASS"} else 1), gate_record


def run_self_test(schema_path: Path) -> int:
    from unittest.mock import patch

    with tempfile.TemporaryDirectory(prefix="critic_selftest_") as tmp:
        root = Path(tmp)
        (root / "CLAUDE.md").write_text("# Test Rules\n")
        def make_case(name, mock_mode="clean_pass", **changes):
            run = root / name
            paths = ("01_download", "02_qc_and_prep", "03_confounders", "05_review")
            for folder in paths:
                (run / folder).mkdir(parents=True)
            (run / "05_review/stage2_proposal.md").write_text("# Test proposal\n")
            (run / "03_confounders/stats.py").write_text("print(42)\n")
            for folder, kind, inputs in (("01_download", "design", {"counts": "counts.csv", "metadata": "samples.csv"}),
                                        ("02_qc_and_prep", "thresholds", {"thresholds": "qc_thresholds.json"})):
                report = {"kind": kind, "tier": "A", "verified": True, "status": "PASS", "errors": [],
                          "contrast_estimable": True, "inputs": {}}
                for key, filename in inputs.items():
                    source = run / folder / filename
                    source.write_text("test\n")
                    report["inputs"][key] = {"path": filename, "sha256": sha256_file(source)}
                name = "threshold_gate" if kind == "thresholds" else "design_gate"
                (run / folder / f"{name}.json").write_text(json.dumps(report))
            options = dict(stage="stage2", round=1, gemini_adapter="mock", gemini_model="mock",
                           gemini_effort="high", codex_adapter="mock", codex_model="mock", codex_effort="high",
                           mock_mode=mock_mode, tier_a_report=[], reviewer_timeout=60, run_budget=180,
                           refutation_pass=False, ignore_learnings=False, fixture=True)
            options.update(changes)
            return run, argparse.Namespace(**options)

        for mode in ("pass_with_blocker", "bad_hash", "malformed"):
            run, args = make_case(mode, mode)
            assert evaluate_gate(run, root, schema_path, args)[1]["gate_status"] == "BLOCK"
        run, args = make_case("missing")
        (run / "01_download/design_gate.json").unlink()
        rc_, record = evaluate_gate(run, root, schema_path, args)
        assert rc_ == 1 and record["gate_status"] == "TIER_A_BLOCK" and record["round_consumed"] is False
        assert not (run / "05_review/critic_gate_stage2_r1.json").exists(), "Tier A block burned a review round"
        assert (run / "05_review/tier_a_block_stage2.json").exists()
        run, args = make_case("stale")
        counts = run / "01_download/counts.csv"
        counts.write_text("changed")
        assert evaluate_gate(run, root, schema_path, args)[1]["gate_status"] == "TIER_A_BLOCK"
        assert not (run / "05_review/critic_gate_stage2_r1.json").exists()
        counts.write_text("test\n")  # fix the deterministic input; round 1 is still available
        assert evaluate_gate(run, root, schema_path, args)[1]["gate_status"] == "TEST_PASS"
        assert not (run / "05_review/tier_a_block_stage2.json").exists(), "stale Tier A record kept after PASS"
        for name, changes in (("round99", {"round": 99}), ("round2", {"round": 2}),
                              ("production-mock", {"fixture": False})):
            run, args = make_case(name, **changes)
            try:
                evaluate_gate(run, root, schema_path, args)
            except (ValueError, FileNotFoundError):
                pass
            else:
                raise AssertionError(f"{name} unexpectedly passed")
        run, args = make_case("clean")
        assert evaluate_gate(run, root, schema_path, args)[1]["gate_status"] == "TEST_PASS"
        verify_gate(run, "stage2", fixture=True, project_root=root)
        (run / "03_confounders/stats.py").write_text("print(43)\n")
        try:
            verify_gate(run, "stage2", fixture=True, project_root=root)
        except ValueError:
            pass
        else:
            raise AssertionError("Changed evidence retained approval")
        schema = json.loads(schema_path.read_text())
        payload = {"schema_version": "1.0", "reviewer": "codex", "stage": "stage2", "round": 1,
                   "bundle_sha256": "0"*64, "verdict": "PASS", "blocking_findings": [],
                   "non_blocking_caveats": [{"file_path": "proposal/stage2_proposal.md"}],
                   "assumptions_checked": [None]}
        assert validate_review_payload(payload, "gemini", "stage2", 1, "0"*64, schema, set())
        payload["non_blocking_caveats"] = []
        payload["assumptions_checked"] = ["Design checked"]
        assert validate_review_payload(payload, "gemini", "stage2", 1, "0"*64, schema, set())
        snapshot = root / "agy_snapshot"
        snapshot.mkdir()
        build_frozen_bundle(root, run, "stage2", 1, snapshot)
        with patch(__name__ + ".call_subprocess_adapter") as launcher:
            response = {"status": "SUCCESS", "structured_output": {"verdict": "PASS"}}
            launcher.return_value = (0, json.dumps(response), "")
            rc, raw, _ = call_agy("Review", snapshot, schema_path, "account-default", "high", 60)
            assert rc == 0 and json.loads(raw) == response["structured_output"]
            command = launcher.call_args.args[0]
            assert "--json-schema" in command and "--sandbox" in command
            assert "=== proposal/stage2_proposal.md ===" in command[-1]
            launcher.return_value = (0, '{"status":"ERROR","response":"PASS"}', "")
            assert call_agy("Review", snapshot, schema_path, "account-default", "high", 60)[0] != 0

        # Policy snapshot: editing the repository CLAUDE.md must not invalidate a historical approval.
        run, args = make_case("policy")
        assert evaluate_gate(run, root, schema_path, args)[1]["gate_status"] == "TEST_PASS"
        frozen = run / "05_review/policy_snapshot/stage2_r1/CLAUDE.md"
        assert frozen.read_text() == "# Test Rules\n"
        (root / "CLAUDE.md").write_text("# Test Rules\nA newer rule.\n")
        notes: list[str] = []
        verify_gate(run, "stage2", fixture=True, project_root=root, policy_warnings=notes)
        assert notes and "CLAUDE.md" in notes[0], "policy drift must be reported"
        try:
            verify_gate(run, "stage2", fixture=True, project_root=root, strict_current_policy=True)
        except ValueError:
            pass
        else:
            raise AssertionError("--strict-current-policy accepted a changed policy")
        frozen.write_text("# Tampered\n")
        try:
            verify_gate(run, "stage2", fixture=True, project_root=root)
        except ValueError:
            pass
        else:
            raise AssertionError("Tampered policy snapshot retained approval")
        # Legacy approval (no snapshot): backfill only from a hash-matching candidate.
        shutil.rmtree(run / "05_review/policy_snapshot")
        original = root / "original_CLAUDE.md"
        original.write_text("# Test Rules\n")
        try:
            backfill_policy_snapshot(run, "stage2", root, [root / "CLAUDE.md"])
        except ValueError:
            pass
        else:
            raise AssertionError("Backfill accepted a non-matching policy file")
        assert backfill_policy_snapshot(run, "stage2", root, [original])
        verify_gate(run, "stage2", fixture=True, project_root=root)
        (root / "CLAUDE.md").write_text("# Test Rules\n")

        # Antigravity context: zero_audit summary always present; nothing silently dropped.
        agy = root / "agy_caps"
        (agy / "run/02_qc_and_prep").mkdir(parents=True)
        (agy / "run/01_download").mkdir(parents=True)
        (agy / "run/04_results/scripts").mkdir(parents=True)
        (agy / "proposal").mkdir()
        (agy / "proposal/stage2_proposal.md").write_text("# proposal\n")
        (agy / "run/01_download/samples.csv").write_text("sample_id\nS1\nS2\n")
        rows = "".join(f"G{i},1.0,0.5,\n" for i in range(3000)) + "S1,0,1,0\n"
        (agy / ZERO_AUDIT_PATH).write_text("feature_id,mean,zero_fraction,na_fraction\n" + rows)
        (agy / "run/04_results/scripts/run_geo.py").write_text("# " + "x" * 30_000 + "\n")
        (agy / "run/04_results/scripts/helper.py").write_text("# " + "y" * 30_000 + "\n")
        # The proteomics runner exceeds the per-file cap too and must still be inlined (PXD079891 Gate A r1).
        (agy / "run/04_results/scripts/run_proteomics.py").write_text("# " + "p" * 30_000 + "\n")
        files = [{"path": p.relative_to(agy).as_posix(), "sha256": sha256_file(p), "bytes": p.stat().st_size,
                  "copied": True} for p in sorted(agy.rglob("*")) if p.is_file()]
        (agy / "evidence_manifest.json").write_text(json.dumps({"files": files}))
        context, visible = agy_context(agy)
        summary = zero_audit_summary(agy)
        assert summary["na_fraction_nan_or_blank"] == 3000 and summary["sample_id_overlap_count"] == 1
        assert ZERO_AUDIT_PATH in visible and "run/04_results/scripts/run_geo.py" in visible
        assert "run/04_results/scripts/run_proteomics.py" in visible
        assert "run/04_results/scripts/helper.py" not in visible
        assert "NOT INLINED" in context and "helper.py" in context

        # Wave 2A: the single-cell runner and the statistical audit also exceed the per-file cap and must be inlined.
        agy_sc = root / "agy_caps_sc"
        (agy_sc / "run/04_results/scripts").mkdir(parents=True)
        (agy_sc / "run/03_confounders").mkdir(parents=True)
        (agy_sc / "proposal").mkdir()
        (agy_sc / "proposal/stage2_proposal.md").write_text("# proposal\n")
        (agy_sc / "run/04_results/scripts/run_sc.py").write_text("# " + "s" * 30_000 + "\n")
        (agy_sc / "run/03_confounders/stats_diagnostics.py").write_text("# " + "d" * 30_000 + "\n")
        (agy_sc / "run/04_results/scripts/helper.py").write_text("# " + "y" * 30_000 + "\n")
        files = [{"path": p.relative_to(agy_sc).as_posix(), "sha256": sha256_file(p), "bytes": p.stat().st_size,
                  "copied": True} for p in sorted(agy_sc.rglob("*")) if p.is_file()]
        (agy_sc / "evidence_manifest.json").write_text(json.dumps({"files": files}))
        _, visible = agy_context(agy_sc)
        assert {"run/04_results/scripts/run_sc.py", "run/03_confounders/stats_diagnostics.py"} <= visible
        assert "run/04_results/scripts/helper.py" not in visible

        # Wave 1B runner, the estimand lock, source facts and phase-1 QC review are inlined ahead of bulky
        # priority-1 tables; files outside the allow-list are listed as not inlined, never dropped silently.
        agy_lock = root / "agy_lock"
        for rel, body in {
            "proposal/stage2_proposal.md": "# proposal\n",
            "run/04_results/scripts/run_epigenomics.py": "# " + "e" * 30_000 + "\n",
            "run/04_results/scripts/epigenomics_report.py": "# report\n",
            "run/01_download/harmonization_inputs/contrast_lock.json": '{"contrast": "luminal vs basal"}\n',
            "run/01_download/harmonization_inputs/paper_facts.json": '{"gates": "CD29lo CD24+"}\n',
            "run/03_confounders/qc_phase1/phase1_review.md": "# phase 1 review\n",
            "run/03_confounders/qc_phase1/phase1_numbers.json": "{}\n",
            "run/04_results/estimand_and_limitations.md": "# estimand\n",
            "run/02_qc_and_prep/sample_pearson.csv": "s," + "1," * 12_000 + "\n",
            "run/02_qc_and_prep/sample_spearman.csv": "s," + "1," * 12_000 + "\n",
            "run/02_qc_and_prep/umap_scores.csv": "s," + "1," * 12_000 + "\n",
            "run/02_qc_and_prep/pca_scores.csv": "s," + "1," * 12_000 + "\n",
            "run/02_qc_and_prep/dist_stats.csv": "s," + "1," * 12_000 + "\n",
            "run/03_confounders/notes/free_text.md": "unlisted\n",
        }.items():
            (agy_lock / rel).parent.mkdir(parents=True, exist_ok=True)
            (agy_lock / rel).write_text(body)
        files = [{"path": p.relative_to(agy_lock).as_posix(), "sha256": sha256_file(p), "bytes": p.stat().st_size,
                  "copied": True} for p in sorted(agy_lock.rglob("*")) if p.is_file()]
        (agy_lock / "evidence_manifest.json").write_text(json.dumps({"files": files}))
        context, visible = agy_context(agy_lock)
        must = {"run/04_results/scripts/run_epigenomics.py", "run/04_results/scripts/epigenomics_report.py",
                "run/01_download/harmonization_inputs/contrast_lock.json",
                "run/01_download/harmonization_inputs/paper_facts.json",
                "run/03_confounders/qc_phase1/phase1_review.md", "run/03_confounders/qc_phase1/phase1_numbers.json",
                "run/04_results/estimand_and_limitations.md"}
        assert must <= visible, must - visible
        # The budget is spent on priority evidence first; the last priority-1 table no longer fits.
        assert "run/02_qc_and_prep/umap_scores.csv" not in visible and "inline budget exhausted" in context
        assert "run/03_confounders/notes/free_text.md (" in context and "not on the inline allow-list" in context

        # Wave 3A: the multiome runner is cap-exempt and, with its report, inlined before generic helpers.
        agy_mo = root / "agy_multiome"
        for rel, body in {"proposal/stage2_proposal.md": "# proposal\n",
                          "run/04_results/scripts/run_multiome.py": "# " + "m" * 30_000 + "\n",
                          "run/04_results/scripts/multiome_report.py": "# report\n",
                          "run/04_results/scripts/helper.py": "# " + "h" * 30_000 + "\n"}.items():
            (agy_mo / rel).parent.mkdir(parents=True, exist_ok=True)
            (agy_mo / rel).write_text(body)
        files = [{"path": p.relative_to(agy_mo).as_posix(), "sha256": sha256_file(p), "bytes": p.stat().st_size,
                  "copied": True} for p in sorted(agy_mo.rglob("*")) if p.is_file()]
        (agy_mo / "evidence_manifest.json").write_text(json.dumps({"files": files}))
        _, visible = agy_context(agy_mo)
        assert {"run/04_results/scripts/run_multiome.py", "run/04_results/scripts/multiome_report.py"} <= visible
        assert "run/04_results/scripts/helper.py" not in visible

        # Priority-0 evidence larger than the whole budget: the proposal and the cap-exempt runner (which
        # sorts last by path) are still inlined; the overflow is listed as not inlined.
        agy_full = root / "agy_full"
        bodies = {"proposal/stage2_proposal.md": "# proposal\n" + "p" * 20_000,
                  "run/04_results/scripts/run_geo.py": "# " + "r" * 48_000 + "\n",
                  "run/01_download/harmonization_inputs/contrast_lock.json": "{}" + " " * 6_000,
                  **{f"run/03_confounders/qc_phase1/part{i}.md": "q" * 15_000 for i in range(5)}}
        for rel, body in bodies.items():
            (agy_full / rel).parent.mkdir(parents=True, exist_ok=True)
            (agy_full / rel).write_text(body)
        files = [{"path": p.relative_to(agy_full).as_posix(), "sha256": sha256_file(p), "bytes": p.stat().st_size,
                  "copied": True} for p in sorted(agy_full.rglob("*")) if p.is_file()]
        (agy_full / "evidence_manifest.json").write_text(json.dumps({"files": files}))
        context, visible = agy_context(agy_full)
        assert {"proposal/stage2_proposal.md", "run/04_results/scripts/run_geo.py"} <= visible, visible
        assert "run/03_confounders/qc_phase1/part4.md (" in context and "inline budget exhausted" in context

        # Visual evidence: deterministic plot selection, cap accounting and manifest hashing.
        def fake(path, size=1000):
            return {"path": path, "sha256": hashlib.sha256(path.encode()).hexdigest(), "bytes": size, "copied": False}
        catalog = [fake("run/02_qc_and_prep/plots/pca_samples.png"), fake("run/02_qc_and_prep/plots/pca_samples.pdf"),
                   fake("run/04_results/plots/volcano_LP.png"), fake("run/04_results/plots/volcano_ML.png"),
                   fake("run/04_results/plots/LP_vs_basal_MA.png"), fake("run/03_confounders/fragment_periodicity.png"),
                   fake("run/04_results/plots/wnn_weights.png"), fake("run/02_qc_and_prep/plots/library_depth.png"),
                   fake("run/02_qc_and_prep/plots/huge_pca.png", 5_000_000),
                   fake("run/04_results/plots/mammary_overview.png"), fake("run/04_results/plots/umap.svg"),
                   fake("run/04_results/differential_expression.csv"), fake("proposal/stage2_proposal.md")]
        visual = select_visual_evidence(catalog)
        assert [(v["category"], v["path"].rsplit("/", 1)[1]) for v in visual["selected"]] == [
            ("pca", "pca_samples.png"), ("volcano", "volcano_LP.png"), ("ma", "LP_vs_basal_MA.png"),
            ("fragment_periodicity", "fragment_periodicity.png"), ("wnn_weights", "wnn_weights.png"),
            ("qc_other", "library_depth.png")], visual["selected"]
        reasons = {v["path"].rsplit("/", 1)[1]: v["reason"] for v in visual["omitted"]}
        assert reasons == {"volcano_ML.png": "image_count_cap", "mammary_overview.png": "image_count_cap",
                           "huge_pca.png": "exceeds_per_image_bytes", "pca_samples.pdf": "vector_copy_of_raster",
                           "umap.svg": "vector_format_no_raster"}, reasons
        assert len(visual["selected"]) == VISUAL_POLICY["max_images"]
        assert sum(v["bytes"] for v in visual["selected"]) <= VISUAL_POLICY["max_total_bytes"]
        assert select_visual_evidence(list(reversed(catalog))) == visual, "selection depends on input order"
        body = {k: v for k, v in visual.items() if k != "visual_sha256"}
        assert visual["visual_sha256"] == hashlib.sha256(
            json.dumps(body, sort_keys=True, separators=(",", ":")).encode()).hexdigest()
        tweaked = [dict(item, sha256="0" * 64) if item["path"].endswith("pca_samples.png") else item for item in catalog]
        assert select_visual_evidence(tweaked)["visual_sha256"] != visual["visual_sha256"]
        tight = select_visual_evidence(catalog, dict(VISUAL_POLICY, max_total_bytes=2500))
        assert len(tight["selected"]) == 2 and "total_byte_budget" in {v["reason"] for v in tight["omitted"]}
        empty = select_visual_evidence([])
        assert select_visual_evidence([fake("run/04_results/notes.csv")]) == empty and not empty["selected"]

        # End to end: plots are frozen into the snapshot, recorded and hashed, the bundle hash is unchanged,
        # and text-only (mock) reviewers are told the plots were not shown.
        run, args = make_case("visual")
        png = b"\x89PNG\r\n\x1a\n" + b"\x00" * 64
        (run / "02_qc_and_prep/plots").mkdir()
        (run / "02_qc_and_prep/plots/pca_samples.png").write_bytes(png)
        (run / "02_qc_and_prep/plots/pca_samples.pdf").write_bytes(b"%PDF-1.4\n")
        rc_, record = evaluate_gate(run, root, schema_path, args)
        assert record["gate_status"] == "TEST_PASS", record
        saved = json.loads((run / "05_review/evidence_manifest_stage2_r1.json").read_text())
        vis = saved["visual_evidence"]
        assert [v["path"] for v in vis["selected"]] == ["run/02_qc_and_prep/plots/pca_samples.png"]
        assert vis["selected"][0]["sha256"] == sha256_file(run / "02_qc_and_prep/plots/pca_samples.png")
        assert record["visual_evidence"]["visual_sha256"] == vis["visual_sha256"]
        assert {r["visual_mode"] for r in record["reviewers"].values()} == {"metadata_only"}
        canonical = json.dumps(saved["files"], sort_keys=True, separators=(",", ":")).encode()
        assert hashlib.sha256(canonical).hexdigest() == record["bundle_sha256"]
        verify_gate(run, "stage2", fixture=True, project_root=root)

        # Adapters: vision reviewers receive the image files; text-only ones receive metadata only.
        snap = root / "visual_snapshot"
        (snap / "run/04_results/plots").mkdir(parents=True)
        (snap / "run/04_results/plots/volcano_LP.png").write_bytes(png)
        img_files = [{"path": "run/04_results/plots/volcano_LP.png", "sha256": hashlib.sha256(png).hexdigest(),
                      "bytes": len(png), "copied": False}]
        (snap / "evidence_manifest.json").write_text(json.dumps(
            {"files": img_files, "visual_evidence": select_visual_evidence(img_files)}))
        images = visual_images(snap)
        assert images == [snap / "run/04_results/plots/volcano_LP.png"]
        seen = {}

        def capture(cmd, cwd, out_file=None, timeout=300):
            seen["cmd"] = cmd
            return 0, "{}", ""
        with patch(f"{__name__}.call_subprocess_adapter", side_effect=capture):
            invoke_adapter("codex", "codex", "m", "high", "PROMPT", snap, None, 30, images=images)
            cmd = seen["cmd"]
            assert cmd[cmd.index("--image") + 1] == str(images[0]) and cmd[-2:] == ["--", "PROMPT"], cmd
            invoke_adapter("gemini", "gemini-cli", "m", "high", "PROMPT", snap, None, 30, images=images)
            assert "@run/04_results/plots/volcano_LP.png" in seen["cmd"][-1]
            invoke_adapter("codex", "codex", "m", "high", "PROMPT", snap, None, 30)
            assert "--image" not in seen["cmd"] and seen["cmd"][-1] == "PROMPT"

        class Reply:
            def __enter__(self):
                return self

            def __exit__(self, *exc):
                return False

            def read(self):
                return json.dumps({"candidates": [{"content": {"parts": [{"text": "{}"}]}}]}).encode()

        def fake_urlopen(req, timeout=None):
            seen["body"] = json.loads(req.data.decode())
            return Reply()
        with patch.dict(os.environ, {"GEMINI_API_KEY": "test-key"}), \
                patch(f"{__name__}.urllib.request.urlopen", side_effect=fake_urlopen):
            assert invoke_adapter("gemini", "gemini-api", "m", "high", "PROMPT", snap, None, 30, images=images)[0] == 0
        parts = seen["body"]["contents"][0]["parts"]
        inline = [p["inline_data"] for p in parts if "inline_data" in p]
        assert len(inline) == 1 and inline[0]["mime_type"] == "image/png"
        assert base64.b64decode(inline[0]["data"]) == png
        note = visual_prompt(json.loads((snap / "evidence_manifest.json").read_text())["visual_evidence"],
                             "metadata_only")
        assert "NOT shown" in note and "run/04_results/plots/volcano_LP.png" in note
        assert "attached" in visual_prompt(select_visual_evidence(img_files), "images")
        assert visual_prompt(empty, "images") == ""
        assert visual_mode("agy", images) == "metadata_only" and visual_mode("codex", images) == "images"
        assert visual_mode("codex", []) == "none"

        # Gate records carry a per-adapter visual receipt bound to the saved transcript; text-only reviewers can
        # never satisfy inspection.
        for item in record["reviewers"].values():
            receipt = item["visual_receipt"]
            assert receipt["can_satisfy_visual_inspection"] is False and receipt["images_sha256"] == {}
            assert receipt["verdict"] == visual_gate.TEXT_ONLY and receipt["reported_verdict"] == "PASS"
            assert receipt["source_review"] == item["raw_file"]
            assert receipt["source_review_sha256"] == sha256_file(run / item["raw_file"])
        shown = {"adapter": "codex", "visual_mode": "images", "effective_status": "PASS",
                 "images_sha256": {"run/04_results/plots/volcano_LP.png": hashlib.sha256(png).hexdigest()}}
        receipt = gate_visual_receipt("codex", shown, {"verdict": "PASS"})
        assert receipt["can_satisfy_visual_inspection"] and receipt["images_sha256"] == shown["images_sha256"]
        # Malformed verdicts are a deterministic INVALID record, never a TypeError.
        for odd in (["PASS"], {"verdict": "PASS"}, None, 7):
            receipt = gate_visual_receipt("codex", shown, {"verdict": odd})
            assert receipt["verdict"] == "INVALID" and receipt["resolves"] == [], (odd, receipt)
        assert gate_visual_receipt("codex", shown, ["not", "a", "dict"])["verdict"] == "INVALID"

        # Each review round freezes the agent instructions in force, alongside CLAUDE.md.
        frozen_run, _ = make_case("frozen_agents")
        bundle = build_frozen_bundle(ROOT, frozen_run, "stage2", 1, root / "frozen_agents_snapshot")
        names = {item["path"] for item in bundle["files"]}
        agents = {f"agents/{p.name}" for p in (ROOT / ".claude/agents").glob("*.md")}
        assert agents and agents | {"CLAUDE.md"} <= names, agents - names
        frozen = frozen_run / "05_review/policy_snapshot/stage2_r1/agents/handoff-compiler.md"
        assert sha256_file(frozen) == next(i["sha256"] for i in bundle["files"]
                                           if i["path"] == "agents/handoff-compiler.md")

        # Rendered-page inspection (--visual-pages): append-only receipt bound to the exact page hashes.
        pkg = root / "runs" / "2026-12-15_PKG"
        visual_gate.make_demo_package(pkg)
        pages = visual_gate.recorded_pages(visual_gate.load_package(pkg)[1])
        text_only = argparse.Namespace(gemini_adapter="agy", gemini_model="m", gemini_effort="high",
                                       codex_adapter="mock", codex_model="m", codex_effort="high", reviewer_timeout=30)
        rc_, state = run_visual_inspection(pkg, text_only)
        assert rc_ == 3 and state["release_status"] == visual_gate.BLOCKED, state
        saved = json.loads((pkg / visual_gate.RECEIPT_REL).read_text())
        assert not any(item["can_satisfy_visual_inspection"] for item in saved["inspections"])
        assert all((pkg / item["source_review"]).is_file() for item in saved["inspections"])

        def reply(verdict="PASS", prior=(), keys=pages):
            return json.dumps({"verdict": verdict, "prior_failures": list(prior),
                               "pages": [{"page": k, "verdict": verdict, "issues": [] if verdict == "PASS" else
                                          ["legend clipped"]} for k in keys]})
        vision = argparse.Namespace(**{**vars(text_only), "codex_adapter": "codex"})
        both = argparse.Namespace(**{**vars(vision), "gemini_adapter": "gemini-cli"})
        for answer, expect in ((reply(keys=[k.replace("page-2", "page-9") for k in pages]), visual_gate.BLOCKED),
                               ("looks fine", visual_gate.BLOCKED)):
            with patch(f"{__name__}.invoke_adapter", return_value=(0, answer, "")) as call:
                rc_, state = run_visual_inspection(pkg, vision)
            assert call.call_args.kwargs["images"], "vision adapter was not shown the pages"
            assert rc_ == 3 and state["release_status"] == expect, (answer, state)
        # Gemini (vision) fails, Codex passes in the same round: the FAIL blocks.
        with patch(f"{__name__}.invoke_adapter", side_effect=[(0, reply("FAIL"), ""), (0, reply(), "")]):
            rc_, state = run_visual_inspection(pkg, both)
        assert rc_ == 3 and state["visual_inspection"] == visual_gate.FAIL, state
        fail_id = next(e for e in json.loads((pkg / visual_gate.RECEIPT_REL).read_text())["inspections"]
                       if e["verdict"] == "FAIL")["inspection_id"]
        # Text-only reruns never clear it; a vision PASS that ignores it is INVALID; one that resolves it releases.
        assert run_visual_inspection(pkg, text_only)[1]["visual_inspection"] == visual_gate.FAIL
        with patch(f"{__name__}.invoke_adapter", return_value=(0, reply(), "")):
            rc_, state = run_visual_inspection(pkg, vision)
        assert rc_ == 3 and state["visual_inspection"] == visual_gate.FAIL, state
        resolved = reply(prior=[{"inspection_id": fail_id, "resolved": True, "note": "legend fits on recheck"}])
        with patch(f"{__name__}.invoke_adapter", return_value=(0, resolved, "")):
            rc_, state = run_visual_inspection(pkg, vision)
        assert rc_ == 0 and state["release_status"] == visual_gate.APPROVED, state
        history = json.loads((pkg / visual_gate.RECEIPT_REL).read_text())["inspections"]
        assert [e["seq"] for e in history] == list(range(1, len(history) + 1)) and len(history) == 14
        page = pkg / "05_review/report_pages/page-1.png"
        page.write_bytes(page.read_bytes() + b"\x09")
        assert visual_gate.apply(pkg)["release_status"] == visual_gate.BLOCKED
    print("Critic gate regression checks passed.")
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(description="Hardened isolated Gemini + Codex critic runner.")
    parser.add_argument("--run-dir", help="Path to runs/YYYY-MM-DD_<study_id>")
    parser.add_argument("--stage", choices=["stage2", "stage3"], default="stage2")
    parser.add_argument("--round", type=int, default=1)
    parser.add_argument("--schema", default="schemas/critic_review.schema.json")
    parser.add_argument("--tier-a-report", action="append", default=[], help="Path(s) to Tier A deterministic gate JSON reports.")
    parser.add_argument("--gemini-adapter", choices=["gemini-api", "agy", "gemini-cli", "mock"], default="agy")
    parser.add_argument("--gemini-model", help="Override the model used by the selected Google adapter.")
    parser.add_argument("--gemini-effort", default="high")
    parser.add_argument("--codex-adapter", choices=["codex", "mock"], default="codex")
    parser.add_argument("--codex-model", default="gpt-6.2-sol")
    parser.add_argument("--codex-effort", default="high")
    parser.add_argument("--reviewer-timeout", type=int, default=300, help="Hard per-reviewer timeout in seconds.")
    parser.add_argument("--run-budget", type=int, default=480, help="Soft whole-run budget in seconds.")
    parser.add_argument("--refutation-pass", action="store_true", help="Run advisory cross-family refutation pass.")
    parser.add_argument("--ignore-learnings", action="store_true", help="Exclude .claude/learnings.md from frozen bundle.")
    parser.add_argument("--mock-mode", choices=["clean_pass", "pass_with_blocker", "malformed", "bad_hash"], default="clean_pass")
    parser.add_argument("--fixture", action="store_true", help="Allow two mock reviewers, yielding TEST_PASS only.")
    parser.add_argument("--verify-approved", action="store_true", help="Recheck the approval and reviewed file hashes.")
    parser.add_argument("--visual-pages", action="store_true",
                        help="Inspect the packaged report's rendered pages and write the visual release receipt.")
    parser.add_argument("--strict-current-policy", action="store_true",
                        help="With --verify-approved: fail if the repository CLAUDE.md/learnings.md changed since approval.")
    parser.add_argument("--backfill-policy-snapshot", action="store_true",
                        help="Create 05_review/policy_snapshot/ for approvals made before snapshots existed (hash-matched only).")
    parser.add_argument("--policy-source", action="append", default=[], type=Path,
                        help="Extra candidate policy file for --backfill-policy-snapshot (used only if its SHA-256 matches).")
    parser.add_argument("--self-test", action="store_true", help="Run gate regression checks.")
    args = parser.parse_args()
    if args.gemini_model is None:
        args.gemini_model = "account-default" if args.gemini_adapter == "agy" else "gemini-2.5-pro"

    schema_path = Path(args.schema).resolve()
    if args.self_test:
        return run_self_test(schema_path)

    if not args.run_dir:
        print("ERROR: --run-dir is required unless --self-test is set.", file=sys.stderr)
        return 2

    try:
        if args.backfill_policy_snapshot:
            written = backfill_policy_snapshot(Path(args.run_dir), args.stage, Path.cwd(), args.policy_source)
            print("\n".join(written) if written else f"Policy snapshots already present for {args.stage}")
            return 0
        if args.visual_pages:
            rc, state = run_visual_inspection(Path(args.run_dir).resolve(), args)
            print(json.dumps(state, indent=2))
            return rc
        if args.verify_approved:
            warnings_out: list[str] = []
            record = verify_gate(Path(args.run_dir), args.stage, fixture=args.fixture, project_root=Path.cwd(),
                                 strict_current_policy=args.strict_current_policy, policy_warnings=warnings_out)
            for message in warnings_out:
                print(f"WARNING: {message}", file=sys.stderr)
            print(f"Verified {record['gate_status']} evidence for {args.stage}")
            return 0
        rc, record = evaluate_gate(Path(args.run_dir).resolve(), Path.cwd(), schema_path, args)
        print(json.dumps(record, indent=2))
        return rc
    except Exception as exc:
        print(f"GATE ERROR: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())
