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

Multi-modal containers: a matrix_registry.json without "modality" is a legacy bulk RNA-seq registry and keeps
the original checks. A registry that declares modality (schemas/matrix_registry.schema.json) must state
unit_level, and every 02_qc_and_prep/ matrix must be a csv/tsv/h5ad/h5mu/rds/parquet file whose signature bytes
match its format. Non-bulk-RNA-seq registries mark one canonical Stage 2 input instead of counts_qced.csv. For
single-cell modalities Gate A also requires a design gate fit on biological units (validate_design.py
--modality ... --unit-col), never on cells.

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

sys.path.insert(0, str(Path(__file__).resolve().parent))
from validate_design import (MODALITIES, SINGLE_CELL_MODALITIES, UNIT_LEVELS,  # noqa: E402
                             format_problem)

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
    modality = check_registry(run, registry, rep) if registry is not None else "bulk_rnaseq"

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
    if modality == "bulk_rnaseq" and not (q / "counts_qced.csv").exists():
        rep.err("missing 02_qc_and_prep/counts_qced.csv")


def registry_modality(run: Path) -> tuple[str, dict]:
    try:
        registry = json.loads((run / "02_qc_and_prep" / "matrix_registry.json").read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
        return "bulk_rnaseq", {}
    if not isinstance(registry, dict):
        return "bulk_rnaseq", {}
    return registry.get("modality") or "bulk_rnaseq", registry


def registry_schema_errors(registry: dict, project_root: Path) -> list[str] | None:
    try:
        from jsonschema import Draft202012Validator
    except ImportError:
        return None
    for root in (project_root, ROOT):
        path = root / "schemas" / "matrix_registry.schema.json"
        if path.is_file():
            schema = json.loads(path.read_text(encoding="utf-8"))
            return [f"matrix_registry.json schema: {'/'.join(map(str, e.path)) or '<root>'}: {e.message}"
                    for e in Draft202012Validator(schema).iter_errors(registry)]
    return None


def check_registry(run: Path, registry: dict, rep: Report) -> str:
    """Legacy bulk checks for every registry; container, modality and canonical checks when modality is declared."""
    mats = [m for m in registry.get("matrices", []) if isinstance(m, dict)]
    if not mats:
        rep.err("matrix_registry.json has no matrices")
    for m in mats:
        if not m.get("scale") or not m.get("permitted_use"):
            rep.err(f"registry entry {m.get('path')!r} lacks scale or permitted_use")
        elif not (run / str(m.get("path", ""))).exists():
            rep.err(f"registry entry {m.get('path')!r} does not exist on disk")
    if mats and not any(str(m.get("path", "")).startswith("01_download/") for m in mats):
        rep.err("deposited/source matrix from 01_download/ is not registered in matrix_registry.json")
    if "modality" not in registry:
        return "bulk_rnaseq"  # legacy registry: original checks only

    modality = registry.get("modality")
    if modality not in MODALITIES:
        rep.err(f"matrix_registry.json modality {modality!r} is not one of {', '.join(MODALITIES)}")
        return "bulk_rnaseq"
    schema = registry_schema_errors(registry, rep.project_root)
    if schema is None:
        rep.warn("jsonschema unavailable: matrix_registry.json structure checked by preflight rules only")
    for error in schema or []:
        rep.err(error)
    unit_level = registry.get("unit_level")
    if unit_level not in UNIT_LEVELS:
        rep.err(f"matrix_registry.json must state unit_level ('donor' or 'cell') for modality {modality}")
    elif unit_level == "cell" and modality not in SINGLE_CELL_MODALITIES:
        rep.err(f"unit_level 'cell' is only valid for single-cell modalities, not {modality}")
    for m in mats:
        rel = str(m.get("path", ""))
        level = m.get("unit_level")
        if level == "cell" and (m.get("modality") or modality) not in SINGLE_CELL_MODALITIES:
            rep.err(f"registry entry {rel!r}: unit_level 'cell' on a bulk modality")
        if not rel.startswith("01_download/") and (run / rel).exists():
            # deposited sources may be any archive; derived and canonical matrices must be readable containers
            problem = format_problem(run / rel, m.get("format"))
            if problem:
                rep.err(f"registry entry {rel!r}: {problem}")
        if m.get("sha256") and (run / rel).is_file() and sha256(run / rel) != m["sha256"]:
            rep.err(f"registry entry {rel!r}: SHA-256 differs from the registry")
    canonical = [m for m in mats if m.get("canonical") is True]
    if modality != "bulk_rnaseq":
        if len(canonical) != 1:
            rep.err(f"modality {modality} needs exactly one canonical Stage 2 matrix (canonical: true), "
                    f"found {len(canonical)}")
        elif not str(canonical[0].get("path", "")).startswith("02_qc_and_prep/"):
            rep.err("the canonical Stage 2 matrix must live under 02_qc_and_prep/")
    return modality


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
    check_design_modality(run, design, rep)
    reasons = small_sample_reasons(run, design)
    if any("residual degrees of freedom" in str(w) for w in runtime.get("model_warnings", [])):
        reasons.append("the model reported poorly estimated dispersion")
    if reasons and proposal.exists():
        text = proposal.read_text(encoding="utf-8").lower()
        if "small-sample caveat" not in text or ("residual" not in text and "degrees of freedom" not in text):
            rep.err(f"small-sample design ({'; '.join(reasons)}) but stage2_proposal.md lacks a "
                    "'Small-sample caveat' naming the residual degrees of freedom")


def check_design_modality(run: Path, design: dict, rep: Report) -> None:
    """Single-cell registries need a design gate fit on biological units, never on cells."""
    modality, registry = registry_modality(run)
    declared = design.get("modality")
    if declared and declared != modality and "modality" in registry:
        rep.err(f"design_gate.json modality {declared!r} differs from matrix_registry.json ({modality!r})")
    if modality not in SINGLE_CELL_MODALITIES:
        if design.get("unit_level") == "cell":
            rep.err(f"design_gate.json is cell-level but modality {modality} is not single-cell")
        return
    if design.get("model_fit_on") != "biological_units" or declared not in SINGLE_CELL_MODALITIES:
        rep.err(f"single-cell modality {modality}: design_gate.json was not fit on biological units; rerun "
                "validate_design.py --modality <modality> --unit-col <donor/sample column> on the per-cell obs table")
        return
    units, rank, df = design.get("biological_units"), design.get("model_rank"), design.get("residual_df")
    cells = design.get("cell_count")
    if not all(isinstance(v, int) for v in (units, rank, df, cells)):
        rep.err("design_gate.json lacks integer biological_units, model_rank, residual_df or cell_count")
    elif df != units - rank:
        rep.err(f"design_gate.json residual_df {df} != biological_units {units} - model_rank {rank} "
                "(pseudoreplication: degrees of freedom must come from units, not cells)")
    if registry.get("unit_col") and design.get("unit_col") != registry.get("unit_col"):
        rep.err(f"design_gate.json unit_col {design.get('unit_col')!r} differs from the registry "
                f"unit_col {registry.get('unit_col')!r}")


def units_per_condition(run: Path) -> dict:
    for rel in ("01_download/design_gate.json", "01_download/feasibility_report.json",
                "04_results/analysis_summary.json"):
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
    """Multi-modal containers: a matrix_registry.json without "modality" is a legacy bulk RNA-seq registry and keeps
the original checks. A registry that declares modality (schemas/matrix_registry.schema.json) must state
unit_level, and every 02_qc_and_prep/ matrix must be a csv/tsv/h5ad/h5mu/rds/parquet file whose signature bytes
match its format. Non-bulk-RNA-seq registries mark one canonical Stage 2 input instead of counts_qced.csv. For
single-cell modalities Gate A also requires a design gate fit on biological units (validate_design.py
--modality ... --unit-col), never on cells.

Multi-parent Stage 3: every declared parent must carry its own verified Gate A approval."""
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


# ---------------------------------------------------------------- self-test

def _self_test() -> int:
    import tempfile

    from validate_design import _HDF5, validate as validate_design

    def write(path: Path, text) -> Path:
        path.parent.mkdir(parents=True, exist_ok=True)
        if isinstance(text, bytes):
            path.write_bytes(text)
        else:
            path.write_text(text if isinstance(text, str) else json.dumps(text, indent=2), encoding="utf-8")
        return path

    def tier_a(path: Path, **extra) -> None:
        write(path, {"kind": "design", "tier": "A", "verified": True, "status": "PASS", "errors": [], **extra})

    def make_run(root: Path, name: str, registry: dict | None, files: dict) -> Path:
        run = root / name
        d, q = run / "01_download", run / "02_qc_and_prep"
        write(d / "feasibility_report.json", {"verdict": "GO"})
        write(d / "manifest.json", {"included": [{"sample_id": s} for s in ("S1", "S2", "S3", "S4")]})
        write(d / "samples.csv", "sample_id,condition,donor\nS1,ctrl,D1\nS2,stim,D2\nS3,ctrl,D3\nS4,stim,D4\n")
        tier_a(d / "design_gate.json", residual_df=2)
        write(run / "execution_plan.json", {"ncbi_taxon_id": 9606})
        write(q / "qc_empirical.json", {"source_feature_count": 2})
        write(q / "qc_thresholds.json", {"min_cells": 10})
        tier_a(q / "threshold_gate.json", kind="thresholds")
        write(q / "qc_decision.json", {"timestamp_utc": "2999-01-01T00:00:00Z",
                                       "reason": "observed median 2,400 genes per cell; cut at 200 as in qc_empirical"})
        write(q / "zero_audit.csv", "feature_id,na_fraction\nG1,0.1\nG2,0.0\n")
        write(d / "source.tar", b"deposited archive")
        for rel, content in files.items():
            write(run / rel, content)
        if registry is not None:
            write(q / "matrix_registry.json", registry)
        return run

    def entry(path, **extra):
        return {"path": path, "scale": "raw counts", "permitted_use": ["QC"], **extra}

    source = entry("01_download/source.tar")
    h5 = _HDF5 + b"\0" * 64
    parquet = b"PAR1" + b"\0" * 16 + b"PAR1"
    with tempfile.TemporaryDirectory(prefix="preflight_selftest_") as tmp:
        root = Path(tmp)
        check = lambda run, stage="stage2": run_preflight(run, stage, fixture=False, project_root=ROOT)

        # 1. Legacy bulk registry (no modality): unchanged; counts_qced.csv still required.
        legacy = make_run(root, "legacy", {"matrices": [source, entry("02_qc_and_prep/counts_qced.csv")]},
                          {"02_qc_and_prep/counts_qced.csv": "feature_id,S1\nG1,1\n"})
        assert check(legacy)["status"] == "PASS", check(legacy)["errors"]
        (legacy / "02_qc_and_prep/counts_qced.csv").unlink()
        assert "missing 02_qc_and_prep/counts_qced.csv" in check(legacy)["errors"]

        # 2. Multiome .h5mu canonical matrix: no counts_qced.csv needed.
        sc_registry = {"modality": "multiome", "unit_level": "cell", "unit_col": "donor", "matrices": [
            source, entry("02_qc_and_prep/cells_qced.h5mu", canonical=True, container_keys=["rna", "atac"])]}
        sc = make_run(root, "multiome", sc_registry, {"02_qc_and_prep/cells_qced.h5mu": h5})
        rep = check(sc)
        assert rep["status"] == "PASS", rep["errors"]

        # 3. Proteomics .parquet canonical matrix at donor level.
        prot = make_run(root, "prot", {"modality": "proteomics", "unit_level": "donor", "matrices": [
            source, entry("02_qc_and_prep/intensity_qced.parquet", canonical=True, scale="log2 LFQ intensity")]},
            {"02_qc_and_prep/intensity_qced.parquet": parquet})
        assert check(prot)["status"] == "PASS", check(prot)["errors"]

        # 4. Failure modes: renamed CSV posing as h5mu, missing unit_level, cell level on bulk, no canonical,
        #    declared format vs extension, registry hash drift, unknown modality.
        bad = make_run(root, "fake_h5mu", sc_registry, {"02_qc_and_prep/cells_qced.h5mu": "gene,c1\nG1,1\n"})
        assert any("not an HDF5 container" in e for e in check(bad)["errors"])
        cases = [
            ({"modality": "scrna", "matrices": [source, entry("02_qc_and_prep/x.h5ad", canonical=True)]},
             "must state unit_level"),
            ({"modality": "proteomics", "unit_level": "cell",
              "matrices": [source, entry("02_qc_and_prep/x.h5ad", canonical=True)]}, "only valid for single-cell"),
            ({"modality": "scrna", "unit_level": "cell", "matrices": [source, entry("02_qc_and_prep/x.h5ad")]},
             "exactly one canonical"),
            ({"modality": "scrna", "unit_level": "cell",
              "matrices": [source, entry("02_qc_and_prep/x.h5ad", canonical=True, format="parquet")]},
             "does not match the file extension"),
            ({"modality": "scrna", "unit_level": "cell",
              "matrices": [source, entry("02_qc_and_prep/x.h5ad", canonical=True, sha256="0" * 64)]},
             "SHA-256 differs"),
            ({"modality": "rnaseq", "matrices": [source]}, "is not one of"),
        ]
        for i, (registry, needle) in enumerate(cases):
            run = make_run(root, f"bad{i}", registry, {"02_qc_and_prep/x.h5ad": h5})
            errors = check(run)["errors"]
            assert any(needle in e for e in errors), (needle, errors)

        # 5. Gate A on a single-cell registry: a column-level (bulk-style) design gate is refused;
        #    a donor-level gate from validate_design.py --modality multiome passes; tampered df is caught.
        write(sc / "05_review/stage2_proposal.md", "# proposal\nSmall-sample caveat: residual degrees of freedom 2.\n")
        write(sc / "04_results/differential_expression.csv", "feature_id,log2FoldChange,padj\nG1,1,0.01\n")
        write(sc / "04_results/scripts/model.py", "# model\n")
        assert any("not fit on biological units" in e for e in check(sc, "gate_a")["errors"])
        obs = write(root / "obs.csv", "cell_id,donor,condition\n" + "".join(
            f"{d}_c{c},{d},{k}\n" for d, k in (("D1", "ctrl"), ("D2", "stim"), ("D3", "ctrl"), ("D4", "stim"))
            for c in range(2_500)))
        rc, design = validate_design(None, obs, "sample_id", "condition", None, modality="multiome", unit_col="donor")
        assert rc == 0 and design["cell_count"] == 10_000 and design["residual_df"] == 2, design
        write(sc / "01_download/design_gate.json", design)
        rep = check(sc, "gate_a")
        assert rep["status"] == "PASS", rep["errors"]
        write(sc / "01_download/design_gate.json", {**design, "residual_df": 9_998})
        assert any("pseudoreplication" in e for e in check(sc, "gate_a")["errors"])
        write(sc / "01_download/design_gate.json", {**design, "unit_col": "sample"})
        assert any("differs from the registry unit_col" in e for e in check(sc, "gate_a")["errors"])
        write(sc / "01_download/design_gate.json", {**design, "modality": "scrna"})
        assert any("differs from matrix_registry.json" in e for e in check(sc, "gate_a")["errors"])
    print("Stage preflight regression checks passed.")
    return 0


def main() -> int:
    if "--self-test" in sys.argv[1:]:
        from test_anchors import isolated_anchors
        with isolated_anchors():
            return _self_test()
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--run-dir", required=True, type=Path)
    ap.add_argument("--self-test", action="store_true", help="Run the regression checks and exit.")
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
