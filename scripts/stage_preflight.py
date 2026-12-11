#!/usr/bin/env python3
"""Tier A stage preflight: refuse to start a stage unless its upstream evidence exists and is current.

Checks are cumulative: --stage stage2 also re-runs the stage1 checks. The report is written to
<run_dir>/.preflight/<stage>.json and the exit code is 1 on BLOCK.

    python3 scripts/stage_preflight.py --run-dir runs/2026-12-10_GSE60450 --stage stage2

Each check encodes a failure observed in an earlier run (see AGENT_REVIEW.md):
  * thresholds applied in the same pass as empirical QC (no dated QC decision)
  * zero_audit.csv computed along the wrong axis (blank na_fraction, sample rows mixed in)
  * deposited source matrix missing from matrix_registry.json
  * manifest sample IDs that do not exactly match samples.csv
  * missing execution_plan.json / ncbi_taxon_id before Stage 4
  * mock TEST_PASS reviews being treated as authorisation for downstream science

Multi-parent Stage 3: when 04_results/harmonization_manifest.json declares upstream_runs, stage3, gate_b,
stage4 and stage5 re-verify every parent's Gate A (scripts/validate_integration.py) instead of looking for
Stage 1/2 files inside the integration directory. A single run that integrates in place is unchanged.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import re
import sys
from datetime import datetime, timezone
from pathlib import Path

ORDER = ["stage1", "stage2", "gate_a", "stage3", "gate_b", "stage4", "stage5"]
ROOT = Path(__file__).resolve().parents[1]
HARMONIZATION_REL = "04_results/harmonization_manifest.json"


class Report:
    def __init__(self, fixture: bool, project_root: Path = ROOT):
        self.errors: list[str] = []
        self.warnings: list[str] = []
        self.fixture = fixture
        self.project_root = project_root

    def err(self, msg: str, fixture_ok: bool = False) -> None:
        (self.warnings if (fixture_ok and self.fixture) else self.errors).append(msg)

    def warn(self, msg: str) -> None:
        self.warnings.append(msg)


def load(path: Path, rep: Report, label: str | None = None) -> dict | None:
    label = label or path.name
    if not path.exists():
        rep.err(f"missing {label}")
        return None
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except json.JSONDecodeError as exc:
        rep.err(f"{label} is not valid JSON: {exc}")
        return None
    if not isinstance(data, dict):
        rep.err(f"{label} must be a JSON object")
        return None
    return data


def tier_a_pass(gate: dict | None, label: str, rep: Report) -> None:
    if gate is None:
        return
    if gate.get("tier") != "A" or gate.get("verified") is not True:
        rep.err(f"{label} is not a verified Tier A record")
    if gate.get("status") != "PASS":
        rep.err(f"{label} status is {gate.get('status')!r}, expected PASS")
    if gate.get("errors"):
        rep.err(f"{label} carries errors: {gate['errors']}")


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def latest_gate(run: Path, stage: str) -> tuple[Path | None, dict | None]:
    gates = []
    for p in (run / "05_review").glob(f"critic_gate_{stage}_r*.json"):
        m = re.search(r"_r(\d+)\.json$", p.name)
        if m:
            gates.append((int(m.group(1)), p))
    if not gates:
        return None, None
    _, path = max(gates)
    try:
        return path, json.loads(path.read_text(encoding="utf-8"))
    except json.JSONDecodeError:
        return path, None


def parse_ts(value: object) -> datetime | None:
    if not isinstance(value, str):
        return None
    try:
        ts = datetime.fromisoformat(value.replace("Z", "+00:00"))
    except ValueError:
        return None
    return ts if ts.tzinfo else ts.replace(tzinfo=timezone.utc)


def mtime(path: Path) -> datetime:
    return datetime.fromtimestamp(path.stat().st_mtime, tz=timezone.utc)


def harmonization(run: Path) -> dict:
    try:
        data = json.loads((run / HARMONIZATION_REL).read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
        return {}
    return data if isinstance(data, dict) else {}


def multi_parent(run: Path) -> bool:
    """An integration run directory whose Stage 1/2 evidence lives in declared upstream runs."""
    return bool(harmonization(run).get("upstream_runs"))


def taxon_id(run: Path) -> object:
    for candidate in (run / "execution_plan.json", run / "01_download" / "study_config.json", run / HARMONIZATION_REL):
        if candidate.exists():
            try:
                value = json.loads(candidate.read_text(encoding="utf-8")).get("ncbi_taxon_id")
            except (json.JSONDecodeError, AttributeError):
                continue
            if value is not None:
                return value
    return None


# ---------------------------------------------------------------- stage checks

def check_stage1(run: Path, rep: Report) -> None:
    d = run / "01_download"
    feas = load(d / "feasibility_report.json", rep, "01_download/feasibility_report.json")
    if feas and feas.get("verdict") not in ("GO", "GO_WITH_CAVEATS"):
        rep.err(f"feasibility verdict is {feas.get('verdict')!r}; the run must stop")
    tier_a_pass(load(d / "design_gate.json", rep, "01_download/design_gate.json"), "design_gate.json", rep)
    manifest = load(d / "manifest.json", rep, "01_download/manifest.json")
    if manifest is not None:
        mode = json.dumps(manifest).lower()
        if "md5-verified" in mode or "md5_verified" in mode:
            rep.err("manifest claims MD5 verification; GEO publishes no MD5, use size_verified + pinned SHA-256")

    samples_csv = d / "samples.csv"
    meta_ids: list[str] = []
    if not samples_csv.exists():
        rep.err("missing 01_download/samples.csv")
    else:
        with open(samples_csv, newline="", encoding="utf-8") as fh:
            rows = list(csv.DictReader(fh))
        if not rows or "sample_id" not in rows[0]:
            rep.err("samples.csv needs a sample_id column")
        else:
            meta_ids = [r["sample_id"] for r in rows]
            if len(set(meta_ids)) != len(meta_ids):
                rep.err("samples.csv has duplicate sample_id values")
    if manifest is not None and meta_ids:
        included = manifest.get("included") or manifest.get("included_samples") or []
        entries = [s for s in included if isinstance(s, dict)]
        if any("sample_id" not in s for s in entries):
            rep.err("manifest included entries lack a sample_id field")
        man_ids = [s["sample_id"] for s in entries if "sample_id" in s]
        dirty = [i for i in man_ids if not isinstance(i, str) or i != i.strip() or re.search(r"[\"'`]", i)]
        if dirty:
            rep.err(f"manifest sample IDs contain quotes or whitespace: {dirty[:3]}")
        if man_ids and set(man_ids) != set(meta_ids):
            only_m = sorted(set(man_ids) - set(meta_ids))[:3]
            only_s = sorted(set(meta_ids) - set(man_ids))[:3]
            rep.err(f"manifest included IDs != samples.csv IDs (manifest-only {only_m}, samples-only {only_s})")
    if taxon_id(run) is None:
        rep.warn("no ncbi_taxon_id in execution_plan.json or study_config.json (required before stage4)")


def check_stage2(run: Path, rep: Report) -> None:
    q = run / "02_qc_and_prep"
    emp_path = q / "qc_empirical.json"
    empirical = load(emp_path, rep, "02_qc_and_prep/qc_empirical.json")
    thresholds = load(q / "qc_thresholds.json", rep, "02_qc_and_prep/qc_thresholds.json")
    if thresholds is not None:
        for key, value in thresholds.items():
            if value is None or value == "" or (isinstance(value, float) and math.isnan(value)):
                rep.err(f"qc_thresholds.json has blank value for {key!r}")
    tier_a_pass(load(q / "threshold_gate.json", rep, "02_qc_and_prep/threshold_gate.json"), "threshold_gate.json", rep)

    decision_path = q / "qc_decision.json"
    if not decision_path.exists():
        rep.err("missing 02_qc_and_prep/qc_decision.json: thresholds were not committed after an empirical review",
                fixture_ok=True)
    else:
        decision = load(decision_path, rep)
        if decision is not None:
            ts = parse_ts(decision.get("timestamp_utc"))
            if ts is None:
                rep.err("qc_decision.json lacks an ISO timestamp_utc")
            elif emp_path.exists() and ts < mtime(emp_path):
                rep.err("qc_decision.json predates qc_empirical.json: decision cannot rest on that evidence")
            if len(str(decision.get("reason", "")).strip()) < 40:
                rep.err("qc_decision.json reason is empty or too short to cite the observed QC")

    registry = load(q / "matrix_registry.json", rep, "02_qc_and_prep/matrix_registry.json")
    if registry is not None:
        mats = registry.get("matrices", [])
        if not mats:
            rep.err("matrix_registry.json has no matrices")
        for m in mats:
            if not m.get("scale") or not m.get("permitted_use"):
                rep.err(f"registry entry {m.get('path')!r} lacks scale or permitted_use")
            elif not (run / str(m.get("path", ""))).exists():
                rep.err(f"registry entry {m.get('path')!r} does not exist on disk")
        if mats and not any(str(m.get("path", "")).startswith("01_download/") for m in mats):
            rep.err("deposited/source matrix from 01_download/ is not registered in matrix_registry.json")

    za = q / "zero_audit.csv"
    if not za.exists():
        rep.err("missing 02_qc_and_prep/zero_audit.csv")
    else:
        with open(za, newline="", encoding="utf-8") as fh:
            rows = list(csv.DictReader(fh))
        cols = rows[0].keys() if rows else []
        if "feature_id" not in cols or "na_fraction" not in cols:
            rep.err("zero_audit.csv must be per-feature with feature_id and na_fraction columns")
        else:
            blank = 0
            for r in rows:
                try:
                    if not math.isfinite(float(r["na_fraction"])):
                        blank += 1
                except (TypeError, ValueError):
                    blank += 1
            if blank:
                rep.err(f"zero_audit.csv has {blank} rows with blank/non-finite na_fraction (wrong axis?)")
            ids = [r["feature_id"] for r in rows]
            if len(set(ids)) != len(ids):
                rep.err("zero_audit.csv has duplicate feature_id rows")
            sample_ids = set()
            sc = run / "01_download" / "samples.csv"
            if sc.exists():
                with open(sc, newline="", encoding="utf-8") as fh:
                    sample_ids = {r.get("sample_id") for r in csv.DictReader(fh)}
            leaked = sample_ids & set(ids)
            if leaked:
                rep.err(f"zero_audit.csv contains sample IDs as feature rows: {sorted(leaked)[:3]}")
            n_src = (empirical or {}).get("source_feature_count")
            if isinstance(n_src, int) and n_src != len(rows):
                rep.err(f"zero_audit.csv has {len(rows)} rows but qc_empirical reports {n_src} source features")
    if not (q / "counts_qced.csv").exists():
        rep.err("missing 02_qc_and_prep/counts_qced.csv")


def check_gate_a(run: Path, rep: Report) -> None:
    proposal = run / "05_review" / "stage2_proposal.md"
    if not proposal.exists():
        rep.err("missing 05_review/stage2_proposal.md")
    de = run / "04_results" / "differential_expression.csv"
    if not de.exists():
        rep.err("missing 04_results/differential_expression.csv")
    else:
        with open(de, newline="", encoding="utf-8") as fh:
            header = next(csv.reader(fh), [])
        if "padj" not in header:
            rep.err("differential_expression.csv lacks a padj column")
    scripts = run / "04_results" / "scripts"
    if not scripts.is_dir() or not any(scripts.iterdir()):
        rep.err("04_results/scripts/ is empty: nothing to hash-lock")

    design = {}
    try:
        design = json.loads((run / "01_download" / "design_gate.json").read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
        pass
    runtime = {}
    try:
        runtime = json.loads((run / "04_results" / "runtime.json").read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
        pass
    reasons = small_sample_reasons(run, design)
    if any("residual degrees of freedom" in str(w) for w in runtime.get("model_warnings", [])):
        reasons.append("the model reported poorly estimated dispersion")
    if reasons and proposal.exists():
        text = proposal.read_text(encoding="utf-8").lower()
        if "small-sample caveat" not in text or ("residual" not in text and "degrees of freedom" not in text):
            rep.err(f"small-sample design ({'; '.join(reasons)}) but stage2_proposal.md lacks a "
                    "'Small-sample caveat' naming the residual degrees of freedom")


def units_per_condition(run: Path) -> dict:
    for rel in ("01_download/feasibility_report.json", "04_results/analysis_summary.json"):
        try:
            units = json.loads((run / rel).read_text(encoding="utf-8")).get("biological_units_per_condition")
        except (OSError, json.JSONDecodeError, AttributeError):
            continue
        if isinstance(units, dict) and units:
            return units
    return {}


def small_sample_reasons(run: Path, design: dict) -> list[str]:
    """Deterministic triggers; does not rely on a modelling library's warning text."""
    reasons = []
    df = design.get("residual_df")
    if isinstance(df, int) and df <= 3:
        reasons.append(f"residual_df {df} <= 3")
    units = {k: v for k, v in units_per_condition(run).items() if isinstance(v, int)}
    if units and min(units.values()) <= 2:
        reasons.append(f"min biological units per condition {min(units.values())} <= 2")
    return reasons


def require_live_pass(run: Path, stage: str, rep: Report, label: str) -> None:
    path, gate = latest_gate(run, stage)
    if path is None:
        rep.err(f"no 05_review/critic_gate_{stage}_r*.json ({label} has not run)")
        return
    if gate is None:
        rep.err(f"{path.name} is unreadable")
        return
    status = gate.get("gate_status")
    if status == "TEST_PASS" or gate.get("fixture"):
        rep.err(f"{path.name} is a mock TEST_PASS: it cannot authorise downstream science", fixture_ok=True)
    elif status != "PASS":
        rep.err(f"{path.name} gate_status is {status!r}, expected PASS")
    # stale-evidence heuristic: results edited after approval
    stamp = parse_ts(gate.get("timestamp_utc"))
    if stamp:
        for rel in ("04_results/differential_expression.csv", "02_qc_and_prep/counts_qced.csv"):
            p = run / rel
            if p.exists() and mtime(p) > stamp:
                rep.warn(f"{rel} modified after {path.name}; run run_critic.py --verify-approved")


def check_upstream(run: Path, rep: Report) -> None:
    """Multi-parent Stage 3: every declared parent must carry its own verified Gate A approval."""
    sys.path.insert(0, str(ROOT / "scripts"))
    from validate_integration import verify_upstream

    try:
        errors, records = verify_upstream(harmonization(run), rep.project_root, rep.fixture)
    except (OSError, ValueError, KeyError, TypeError) as exc:
        errors, records = [f"cannot verify upstream runs: {exc}"], []
    for error in errors:
        rep.err(f"upstream {error}")
    for record in records:
        if record.get("gate_status") == "TEST_PASS":
            rep.warn(f"upstream {record['assay_id']} is a mock TEST_PASS: it cannot authorise downstream science")


def check_stage3(run: Path, rep: Report) -> None:
    if not multi_parent(run):
        require_live_pass(run, "stage2", rep, "Gate A")
    loops = run / "05_review" / "feedback_loops.json"
    if loops.exists():
        try:
            n = int(json.loads(loops.read_text(encoding="utf-8")).get("count", 0))
        except (json.JSONDecodeError, ValueError, TypeError):
            n = 0
        if n > 2:
            rep.err(f"feedback loop count {n} exceeds the hard cap of 2")


def check_gate_b(run: Path, rep: Report) -> None:
    gate_path = run / "04_results" / "integration_gate.json"
    gate = load(gate_path, rep, "04_results/integration_gate.json")
    if gate is not None:
        tier_a_pass(gate, "integration_gate.json", rep)
        if gate.get("kind") != "integration":
            rep.err("integration_gate.json kind must be 'integration'")
        if gate.get("fixture"):
            rep.err("integration_gate.json was produced in fixture mode", fixture_ok=True)
        harm = (gate.get("inputs") or {}).get("harmonization") or {}
        hp = gate_path.parent / str(harm.get("path", ""))
        if not harm.get("path") or not hp.is_file():
            rep.err("integration_gate.json inputs.harmonization.path missing or not found")
        elif harm.get("sha256") != sha256(hp):
            rep.err("harmonization manifest SHA-256 does not match integration_gate.json")
    if not (run / "05_review" / "stage3_proposal.md").exists():
        rep.err("missing 05_review/stage3_proposal.md")


def integrated(run: Path) -> bool:
    return (run / "04_results" / "harmonization_manifest.json").exists()


def check_stage4(run: Path, rep: Report) -> None:
    if not multi_parent(run):
        require_live_pass(run, "stage2", rep, "Gate A")
    if integrated(run):
        require_live_pass(run, "stage3", rep, "Gate B")
    if taxon_id(run) is None:
        rep.err("ncbi_taxon_id not found in execution_plan.json or 01_download/study_config.json")


def check_stage5(run: Path, rep: Report) -> None:
    if not multi_parent(run):
        require_live_pass(run, "stage2", rep, "Gate A")
    if integrated(run):
        require_live_pass(run, "stage3", rep, "Gate B")
    sc = run / "04_results" / "scientific_claims.csv"
    if sc.exists():
        with open(sc, newline="", encoding="utf-8") as fh:
            header = next(csv.reader(fh), [])
        need = {"claim_id", "statement", "evidence_tier", "source_table"}
        if not need.issubset(header):
            rep.err(f"scientific_claims.csv missing columns {sorted(need - set(header))}")
    else:
        rep.warn("no 04_results/scientific_claims.csv: Stage 4 interpretation absent, handoff carries no interpreted claims")


def check_integration_dir(run: Path, rep: Report) -> None:
    rep.err("this is a multi-parent integration run: Stage 1, Stage 2 and Gate A run in each upstream run directory")


CHECKS = {
    "upstream": check_upstream,
    "not_upstream_stage": check_integration_dir,
    "stage1": check_stage1,
    "stage2": check_stage2,
    "gate_a": check_gate_a,
    "stage3": check_stage3,
    "gate_b": check_gate_b,
    "stage4": check_stage4,
    "stage5": check_stage5,
}
# gate_b and stage3 only apply to integrated runs; stage4/5 do not inherit them otherwise.
INHERIT = {
    "stage1": [],
    "stage2": ["stage1"],
    "gate_a": ["stage1", "stage2"],
    "stage3": ["stage1", "stage2", "gate_a"],
    "gate_b": ["stage1", "stage2", "gate_a", "stage3"],
    "stage4": ["stage1", "stage2", "gate_a"],
    "stage5": ["stage1", "stage2", "gate_a"],
}


def run_preflight(run: Path, stage: str, fixture: bool, project_root: Path | None = None) -> dict:
    rep = Report(fixture, (project_root or ROOT).resolve())
    stages = INHERIT[stage] + [stage]
    if stage in ("stage4", "stage5") and integrated(run):
        stages = INHERIT["gate_b"] + ["gate_b", stage]
    if multi_parent(run):
        # Integration run directory: Stage 1/2 evidence lives in the parents, which are re-verified here.
        stages = ["not_upstream_stage"] if stage in ("stage1", "stage2", "gate_a") else (
            ["upstream"] + [s for s in stages if s not in ("stage1", "stage2", "gate_a")])
    for s in stages:
        CHECKS[s](run, rep)
    # de-duplicate while preserving order
    errors = list(dict.fromkeys(rep.errors))
    warnings = [w for w in dict.fromkeys(rep.warnings)
                if not ("ncbi_taxon_id" in w and any("ncbi_taxon_id" in e for e in errors))]
    return {
        "kind": "preflight",
        "stage": stage,
        "checked_stages": stages,
        "tier": "A",
        "verified": True,
        "fixture": fixture,
        "status": "BLOCK" if errors else "PASS",
        "errors": errors,
        "warnings": warnings,
        "checked_at_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
    }


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--run-dir", required=True, type=Path)
    ap.add_argument("--stage", required=True, choices=ORDER, help="The stage about to start.")
    ap.add_argument("--fixture", action="store_true",
                    help="Fixture runs: downgrade missing QC decision and mock TEST_PASS to warnings.")
    ap.add_argument("--out", type=Path, help="Default: <run_dir>/.preflight/<stage>.json")
    ap.add_argument("--project-root", type=Path, default=ROOT,
                    help="Root that relative upstream run_dir values resolve against (multi-parent Stage 3)")
    args = ap.parse_args()
    if not args.run_dir.is_dir():
        print(f"run directory not found: {args.run_dir}", file=sys.stderr)
        return 2
    report = run_preflight(args.run_dir, args.stage, args.fixture, args.project_root)
    out = args.out or args.run_dir / ".preflight" / f"{args.stage}.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(f"{args.stage}: {report['status']} ({len(report['errors'])} errors, {len(report['warnings'])} warnings) -> {out}")
    for e in report["errors"][:8]:
        print(f"  ERROR {e}")
    for w in report["warnings"][:5]:
        print(f"  warn  {w}")
    return 1 if report["errors"] else 0


if __name__ == "__main__":
    sys.exit(main())
