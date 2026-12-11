#!/usr/bin/env python3
"""Tier A validator for multi-parent Stage 3 integration runs.

An integration run (runs/YYYY-MM-DD_<integration_id>/) declares its parents in
04_results/harmonization_manifest.json (schemas/harmonization_manifest.schema.json). This script
checks, deterministically, that every parent is a reviewed and unchanged Stage 2 result and that
the declared regime is consistent with the data, then writes a hash-bound
04_results/integration_gate.json (kind "integration", tier "A", verified true).

    python3 scripts/validate_integration.py --run-dir runs/2026-12-11_luminal_meta
    python3 scripts/validate_integration.py --run-dir <dir> --fixture        # accept mock TEST_PASS parents
    python3 scripts/validate_integration.py --run-dir <dir> --check-engine   # also confirm the engine is installed
    python3 scripts/validate_integration.py --self-test

Checks
  all regimes  schema; >= 2 parents with unique assay_id; each parent's latest Stage 2 gate verifies via
               run_critic.verify_gate (live PASS only, unless --fixture); declared gate file is the latest
               round and its bundle SHA-256 matches; primary_table matches the declared SHA-256, the disk,
               and the hash approved in that round's evidence manifest; declared contrast matches the
               parent's design gate; engine and container fit the regime.
  regime A     identical contrast direction across parents; effect/SE columns present; parents are
               independent (no shared biological units).
  regimes B*   shared-unit count recomputed from parents' samples.csv must equal the declared audit
               and be > 0; pairing must be matched/partial; B2 also requires identical contrasts.
  regime C     pairing must be unpaired; cross-layer donor correlation must be false and no
               correlation tables may be declared.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))

MANIFEST_REL = "04_results/harmonization_manifest.json"
GATE_REL = "04_results/integration_gate.json"
SCHEMA = ROOT / "schemas" / "harmonization_manifest.schema.json"
ENGINES = {
    "A": {"metafor"},
    "B1": {"MOFA2", "mofapy2"},
    "B2": {"mixOmics"},
    "B3": {"Seurat"},
    "C": {"none", "side-by-side"},
}
CONTAINERS = {
    "A": {"MultiAssayExperiment", "MuData", "HiData", "none"},
    "B1": {"MultiAssayExperiment", "MuData", "HiData"},
    "B2": {"MultiAssayExperiment", "MuData", "HiData"},
    "B3": {"SeuratObject", "MuData", "HiData"},
    "C": {"MultiAssayExperiment", "MuData", "HiData", "none"},
}
R_ENGINES = {"metafor", "MOFA2", "mixOmics", "Seurat"}
FORBIDDEN_C_KEYS = ("donor_correlation", "cross_layer_correlation", "donor_level_correlation")


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def is_multi_parent(run_dir: Path) -> bool:
    path = run_dir / MANIFEST_REL
    if not path.is_file():
        return False
    try:
        return bool(json.loads(path.read_text(encoding="utf-8")).get("upstream_runs"))
    except (json.JSONDecodeError, AttributeError):
        return False


def resolve_run(entry: dict, project_root: Path) -> Path:
    p = Path(entry["run_dir"])
    return (p if p.is_absolute() else project_root / p).resolve()


def schema_errors(manifest: dict) -> list[str]:
    from jsonschema import Draft202012Validator

    schema = json.loads(SCHEMA.read_text(encoding="utf-8"))
    return [f"schema: {'/'.join(map(str, e.path)) or '<root>'}: {e.message}"
            for e in Draft202012Validator(schema).iter_errors(manifest)]


def unit_ids(run: Path, entry: dict) -> tuple[set[str], str | None]:
    samples = run / "01_download" / "samples.csv"
    if not samples.is_file():
        return set(), None
    with samples.open(newline="", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    if not rows:
        return set(), None
    column = entry.get("unit_column")
    if column is None:
        try:
            column = json.loads((run / "01_download/design_gate.json").read_text()).get("donor_col")
        except (OSError, json.JSONDecodeError):
            column = None
    for candidate in (column, "unit", "donor", "sample_id"):
        if candidate and candidate in rows[0]:
            return {r[candidate] for r in rows}, candidate
    return set(), None


def verify_upstream(manifest: dict, project_root: Path, fixture: bool) -> tuple[list[str], list[dict]]:
    """Re-verify every declared parent. Shared by this validator, stage_preflight.py and run_critic.py."""
    from run_critic import latest_round, verify_gate

    errors, records = [], []
    for entry in manifest.get("upstream_runs") or []:
        aid = entry.get("assay_id", "?")
        run = resolve_run(entry, project_root)
        rec = {"assay_id": aid, "run_dir": str(entry.get("run_dir")), "modality": entry.get("modality")}
        records.append(rec)
        if not run.is_dir():
            errors.append(f"{aid}: upstream run directory not found: {entry.get('run_dir')}")
            continue
        try:
            gate = verify_gate(run, "stage2", fixture=False, project_root=project_root)
        except (OSError, ValueError, KeyError, TypeError) as exc:
            gate = None
            live_error = exc
        if gate is None and fixture:
            # Fixture mode also accepts a mock TEST_PASS parent; a live PASS parent is always accepted.
            try:
                gate = verify_gate(run, "stage2", fixture=True, project_root=project_root)
            except (OSError, ValueError, KeyError, TypeError) as exc:
                live_error = exc
        if gate is None:
            errors.append(f"{aid}: Stage 2 approval does not verify (live PASS required"
                          f"{' or mock TEST_PASS' if fixture else ''}): {live_error}")
            continue
        review = run / "05_review"
        latest = latest_round(review, "stage2")
        rec.update(gate_status=gate["gate_status"], round=latest, bundle_sha256=gate["bundle_sha256"])
        if entry.get("stage2_gate_file") != f"05_review/critic_gate_stage2_r{latest}.json":
            errors.append(f"{aid}: stage2_gate_file must be the latest round (05_review/critic_gate_stage2_r{latest}.json)")
        if gate["bundle_sha256"] != entry.get("stage2_bundle_sha256"):
            errors.append(f"{aid}: stage2_bundle_sha256 does not match the approved gate")
        table = run / str(entry.get("primary_table", ""))
        if not table.is_file():
            errors.append(f"{aid}: primary_table not found: {entry.get('primary_table')}")
            continue
        disk = sha256(table)
        rec["primary_table_sha256"] = disk
        if disk != entry.get("primary_table_sha256"):
            errors.append(f"{aid}: primary_table SHA-256 differs from the harmonization manifest")
        evidence = json.loads((review / f"evidence_manifest_stage2_r{latest}.json").read_text())
        approved = {i["path"]: i["sha256"] for i in evidence["files"]}
        if approved.get(f"run/{entry['primary_table']}") != disk:
            errors.append(f"{aid}: primary_table is not the table approved at Gate A")
        try:
            design = json.loads((run / "01_download/design_gate.json").read_text())
        except (OSError, json.JSONDecodeError):
            design = {}
        declared = (entry.get("contrast_numerator"), entry.get("contrast_denominator"))
        actual = (design.get("numerator"), design.get("denominator"))
        if all(actual) and actual != declared:
            errors.append(f"{aid}: declared contrast {declared[0]} vs {declared[1]} differs from the parent's "
                          f"design gate ({actual[0]} vs {actual[1]})")
    return errors, records


def regime_errors(manifest: dict, project_root: Path) -> list[str]:
    errors = []
    regime = manifest["regime"]
    runs = manifest["upstream_runs"]
    ids = [r["assay_id"] for r in runs]
    if len(set(ids)) != len(ids):
        errors.append("assay_id values must be unique")
    if manifest["engine"] not in ENGINES[regime]:
        errors.append(f"regime {regime} requires engine {sorted(ENGINES[regime])}, not {manifest['engine']!r}")
    if manifest["container"] not in CONTAINERS[regime]:
        errors.append(f"regime {regime} requires container {sorted(CONTAINERS[regime])}, not {manifest['container']!r}")
    audit = manifest["donor_overlap_audit"]
    contrasts = {(r["contrast_numerator"], r["contrast_denominator"]) for r in runs}

    units, missing = {}, []
    for r in runs:
        found, _ = unit_ids(resolve_run(r, project_root), r)
        if found:
            units[r["assay_id"]] = found
        else:
            missing.append(r["assay_id"])
    shared = set.intersection(*units.values()) if len(units) == len(runs) and units else set()

    if regime == "A":
        if len(contrasts) != 1:
            errors.append(f"regime A needs one contrast direction across parents, found {sorted(contrasts)}")
        if audit["pairing"] != "independent":
            errors.append("regime A (meta-analysis) requires pairing 'independent'")
        if missing:
            errors.append(f"cannot audit unit independence: no samples.csv units for {missing}")
        elif shared or audit["n_shared_units"]:
            errors.append(f"regime A parents share biological units ({len(shared)} found, "
                          f"{audit['n_shared_units']} declared); random-effects meta-analysis assumes independence")
        for r in runs:
            table = resolve_run(r, project_root) / r["primary_table"]
            if table.is_file():
                with table.open(newline="", encoding="utf-8") as fh:
                    header = next(csv.reader(fh), [])
                for col in (r.get("effect_column", "log2FoldChange"), r.get("se_column", "lfcSE")):
                    if col not in header:
                        errors.append(f"{r['assay_id']}: regime A needs column {col!r} in {r['primary_table']}")
    elif regime in ("B1", "B2", "B3"):
        if audit["pairing"] not in ("matched", "partial"):
            errors.append(f"regime {regime} requires matched or partial pairing")
        if missing:
            errors.append(f"cannot audit pairing: no samples.csv units for {missing}")
        else:
            if len(shared) != audit["n_shared_units"]:
                errors.append(f"donor_overlap_audit declares {audit['n_shared_units']} shared units; parents share {len(shared)}")
            if not shared:
                errors.append(f"regime {regime} needs matched biological units; the parents share none (use regime C)")
            if audit["pairing"] == "matched" and len({frozenset(v) for v in units.values()}) != 1:
                errors.append("pairing 'matched' declared but the parents' unit sets differ (declare 'partial')")
        if regime == "B2" and len(contrasts) != 1:
            errors.append("regime B2 (supervised) requires the same outcome contrast in every parent")
    else:  # C
        if audit["pairing"] != "unpaired":
            errors.append("regime C requires pairing 'unpaired'")
        if audit["cross_layer_donor_correlation"]:
            errors.append("regime C forbids donor-level cross-layer correlation")
        text = json.dumps(manifest).lower()
        for key in FORBIDDEN_C_KEYS:
            if key in text.replace("cross_layer_donor_correlation", ""):
                errors.append(f"regime C manifest must not declare {key} outputs")
    if regime == "A" and audit["cross_layer_donor_correlation"]:
        errors.append("regime A compares study-level effects; donor-level cross-layer correlation is not defined")
    return errors


def engine_version(engine: str) -> str | None:
    if engine in R_ENGINES:
        cmd = ["Rscript", "-e", f'cat(as.character(packageVersion("{engine}")))']
        try:
            out = subprocess.run(cmd, capture_output=True, text=True, timeout=60)
        except (OSError, subprocess.TimeoutExpired):
            return None
        return out.stdout.strip() if out.returncode == 0 else None
    if engine == "mofapy2":
        from importlib.metadata import PackageNotFoundError, version
        try:
            return version("mofapy2")
        except PackageNotFoundError:
            return None
    return "n/a"


def validate(run_dir: Path, project_root: Path, fixture: bool = False, check_engine: bool = False) -> dict:
    run_dir = run_dir.resolve()
    manifest_path = run_dir / MANIFEST_REL
    errors, warnings, upstream = [], [], []
    manifest = None
    try:
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        errors.append(f"cannot read {MANIFEST_REL}: {exc}")
    if manifest is not None:
        errors += schema_errors(manifest)
    if manifest is not None and not errors:
        up_errors, upstream = verify_upstream(manifest, project_root, fixture)
        errors += up_errors
        errors += regime_errors(manifest, project_root)
        if check_engine:
            found = engine_version(manifest["engine"])
            if found is None:
                errors.append(f"engine {manifest['engine']} is not installed")
            elif found != "n/a" and found != manifest["engine_version"]:
                errors.append(f"engine {manifest['engine']} {found} installed, manifest declares {manifest['engine_version']}")
        if fixture:
            warnings.append("fixture mode: mock TEST_PASS parents accepted; this gate cannot authorise science")
    report = {
        "kind": "integration",
        "tier": "A",
        "verified": True,
        "status": "BLOCK" if errors else "PASS",
        "errors": errors,
        "warnings": warnings,
        "fixture": fixture,
        "checked_at_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "regime": (manifest or {}).get("regime"),
        "engine": (manifest or {}).get("engine"),
        "engine_version": (manifest or {}).get("engine_version"),
        "upstream": upstream,
        "inputs": {},
    }
    if manifest_path.is_file():
        report["inputs"]["harmonization"] = {"path": "harmonization_manifest.json", "sha256": sha256(manifest_path)}
    return report


def write_gate(run_dir: Path, report: dict) -> Path:
    out = run_dir / GATE_REL
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    return out


# ---------------------------------------------------------------- self-test

def _self_test() -> int:
    import argparse as ap
    import tempfile

    import run_critic as rc
    import stage_preflight as pf

    schema_path = ROOT / "schemas" / "critic_review.schema.json"
    with tempfile.TemporaryDirectory(prefix="integration_selftest_") as tmp:
        root = Path(tmp)
        (root / "CLAUDE.md").write_text("# Test Rules\n")

        def upstream(name, units, numerator="treated", denominator="control"):
            run = root / "runs" / name
            for folder in ("01_download", "02_qc_and_prep", "04_results", "05_review"):
                (run / folder).mkdir(parents=True)
            with (run / "01_download/samples.csv").open("w", newline="") as fh:
                w = csv.writer(fh)
                w.writerow(["sample_id", "condition", "unit"])
                for i, u in enumerate(units):
                    w.writerow([f"{name}_S{i}", numerator if i % 2 else denominator, u])
            (run / "02_qc_and_prep/counts_qced.csv").write_text("feature_id,a\nG1,1\n")
            (run / "02_qc_and_prep/qc_thresholds.json").write_text('{"min_count": 10, "min_samples": 2}')
            (run / "04_results/differential_expression.csv").write_text(
                "feature_id,baseMean,log2FoldChange,lfcSE,pvalue,padj\nG1,10,1.5,0.3,0.001,0.01\n")
            (run / "05_review/stage2_proposal.md").write_text("# proposal\n")
            for folder, kind, inputs, extra in (
                ("01_download", "design", {"counts": "../02_qc_and_prep/counts_qced.csv", "metadata": "samples.csv"},
                 {"numerator": numerator, "denominator": denominator, "donor_col": "unit"}),
                ("02_qc_and_prep", "thresholds", {"thresholds": "qc_thresholds.json"}, {}),
            ):
                report = {"kind": kind, "tier": "A", "verified": True, "status": "PASS", "errors": [],
                          "contrast_estimable": True, "inputs": {}, **extra}
                for key, rel in inputs.items():
                    report["inputs"][key] = {"path": rel, "sha256": sha256((run / folder / rel).resolve())}
                name_ = "design_gate" if kind == "design" else "threshold_gate"
                (run / folder / f"{name_}.json").write_text(json.dumps(report))
            args = ap.Namespace(stage="stage2", round=1, gemini_adapter="mock", gemini_model="mock",
                                gemini_effort="high", codex_adapter="mock", codex_model="mock", codex_effort="high",
                                mock_mode="clean_pass", tier_a_report=[], reviewer_timeout=60, run_budget=180,
                                refutation_pass=False, ignore_learnings=False, fixture=True)
            assert rc.evaluate_gate(run, root, schema_path, args)[1]["gate_status"] == "TEST_PASS"
            gate = json.loads((run / "05_review/critic_gate_stage2_r1.json").read_text())
            return run, gate

        a, ga = upstream("cohortA", ["d1", "d2", "d3", "d4"])
        b, gb = upstream("cohortB", ["e1", "e2", "e3", "e4"])
        m, gm = upstream("protB", ["e1", "e2", "e3", "e4"])

        def entry(run, gate, aid, modality="bulk_rnaseq", **over):
            e = {"run_dir": f"runs/{run.name}", "modality": modality, "assay_id": aid,
                 "stage2_gate_file": "05_review/critic_gate_stage2_r1.json",
                 "stage2_bundle_sha256": gate["bundle_sha256"],
                 "primary_table": "04_results/differential_expression.csv",
                 "primary_table_sha256": sha256(run / "04_results/differential_expression.csv"),
                 "contrast_numerator": "treated", "contrast_denominator": "control"}
            e.update(over)
            return e

        def integration(name, regime, engine, container, parents, pairing, shared, corr=False):
            run = root / "runs" / name
            (run / "04_results").mkdir(parents=True, exist_ok=True)
            (run / "05_review").mkdir(exist_ok=True)
            manifest = {"schema_version": "1.0", "integration_id": name, "question": "Does treatment shift expression?",
                        "regime": regime, "engine": engine, "engine_version": "4.6-0", "container": container,
                        "ncbi_taxon_id": 9606, "upstream_runs": parents,
                        "donor_overlap_audit": {"pairing": pairing, "n_shared_units": shared,
                                                "cross_layer_donor_correlation": corr}}
            (run / MANIFEST_REL).write_text(json.dumps(manifest, indent=2))
            return run, manifest

        def status(run, fixture=True):
            return validate(run, root, fixture=fixture)

        # 1. Regime A, two independent cohorts: PASS in fixture mode, BLOCK without (TEST_PASS is not science).
        meta, _ = integration("metaA", "A", "metafor", "none", [entry(a, ga, "A"), entry(b, gb, "B")], "independent", 0)
        rep = status(meta)
        assert rep["status"] == "PASS", rep["errors"]
        assert status(meta, fixture=False)["status"] == "BLOCK"
        # 2. Engine/regime mismatch.
        bad, _ = integration("wrongEngine", "A", "MOFA2", "none", [entry(a, ga, "A"), entry(b, gb, "B")], "independent", 0)
        assert any("requires engine" in e for e in status(bad)["errors"])
        # 3. Reversed contrast in one parent (both vs the parent's own design gate and across parents).
        rev, _ = integration("reversed", "A", "metafor", "none",
                             [entry(a, ga, "A"), entry(b, gb, "B", contrast_numerator="control", contrast_denominator="treated")],
                             "independent", 0)
        errs = status(rev)["errors"]
        assert any("differs from the parent's design gate" in e for e in errs) and any("one contrast" in e for e in errs)
        # 4. Shared donors break regime A independence.
        dup, _ = integration("sharedA", "A", "metafor", "none", [entry(b, gb, "B"), entry(m, gm, "P")], "independent", 0)
        assert any("share biological units" in e for e in status(dup)["errors"])
        # 5. Wrong declared table hash, stale bundle hash, non-latest gate file.
        wrong, _ = integration("wrongHash", "A", "metafor", "none",
                               [entry(a, ga, "A", primary_table_sha256="0" * 64),
                                entry(b, gb, "B", stage2_bundle_sha256="1" * 64)], "independent", 0)
        errs = status(wrong)["errors"]
        assert any("differs from the harmonization manifest" in e for e in errs)
        assert any("bundle_sha256" in e for e in errs)
        # 6. Regime B1 matched RNA + protein on the same donors; audit must equal recomputed overlap.
        b1, _ = integration("mofaB1", "B1", "MOFA2", "MultiAssayExperiment",
                            [entry(b, gb, "RNA"), entry(m, gm, "PROT", modality="proteomics")], "matched", 4)
        assert status(b1)["status"] == "PASS", status(b1)["errors"]
        b1bad, _ = integration("mofaB1bad", "B1", "MOFA2", "MultiAssayExperiment",
                               [entry(b, gb, "RNA"), entry(m, gm, "PROT", modality="proteomics")], "matched", 2)
        assert any("declares 2 shared units" in e for e in status(b1bad)["errors"])
        nomatch, _ = integration("mofaNone", "B1", "MOFA2", "MuData", [entry(a, ga, "A"), entry(b, gb, "B")], "matched", 0)
        assert any("share none" in e for e in status(nomatch)["errors"])
        # 7. Regime C forbids donor-level cross-layer correlation.
        c, _ = integration("sideC", "C", "none", "none", [entry(a, ga, "A"), entry(m, gm, "P", modality="proteomics")], "unpaired", 0)
        assert status(c)["status"] == "PASS", status(c)["errors"]
        cbad, _ = integration("sideCbad", "C", "none", "none", [entry(a, ga, "A"), entry(m, gm, "P")], "unpaired", 0, corr=True)
        assert any("forbids donor-level" in e for e in status(cbad)["errors"])
        # 8. Schema violations are reported, not crashed on.
        schema_bad, man = integration("schemaBad", "A", "metafor", "none", [entry(a, ga, "A")], "independent", 0)
        assert any(e.startswith("schema:") for e in status(schema_bad)["errors"])

        # 9. End to end: gate file -> preflight stage3/gate_b -> critic stage3 -> verify; then an upstream edit invalidates it.
        report = validate(meta, root, fixture=True)
        write_gate(meta, report)
        (meta / "05_review/stage3_proposal.md").write_text("# Stage 3 proposal\nRegime A, metafor rma().\n")
        for stage in ("stage3", "gate_b"):
            pre = pf.run_preflight(meta, stage, fixture=True, project_root=root)
            assert pre["status"] == "PASS", (stage, pre["errors"])
            assert pre["checked_stages"][0] == "upstream"
        args = ap.Namespace(stage="stage3", round=1, gemini_adapter="mock", gemini_model="mock", gemini_effort="high",
                            codex_adapter="mock", codex_model="mock", codex_effort="high", mock_mode="clean_pass",
                            tier_a_report=[], reviewer_timeout=60, run_budget=180, refutation_pass=False,
                            ignore_learnings=False, fixture=True)
        rc_, gate3 = rc.evaluate_gate(meta, root, schema_path, args)
        assert gate3["gate_status"] == "TEST_PASS", gate3
        evidence = json.loads((meta / "05_review/evidence_manifest_stage3_r1.json").read_text())
        assert any(i["path"].startswith("upstream/A/") for i in evidence["files"]), "parents missing from bundle"
        rc.verify_gate(meta, "stage3", fixture=True, project_root=root)
        pre4 = pf.run_preflight(meta, "stage4", fixture=True, project_root=root)
        assert pre4["status"] == "PASS", pre4["errors"]
        # An upstream table edited after integration approval must invalidate Stage 3.
        (a / "04_results/differential_expression.csv").write_text("feature_id,log2FoldChange,lfcSE\nG1,9,9\n")
        try:
            rc.verify_gate(meta, "stage3", fixture=True, project_root=root)
        except ValueError:
            pass
        else:
            raise AssertionError("Stage 3 approval survived an upstream table edit")
        assert pf.run_preflight(meta, "stage3", fixture=True, project_root=root)["status"] == "BLOCK"

        # 10. A broken parent is a Tier A block for Gate B and does not consume a Stage 3 review round.
        side, _ = integration("sideC2", "C", "none", "none", [entry(a, ga, "A"), entry(m, gm, "P")], "unpaired", 0)
        write_gate(side, validate(side, root, fixture=True))
        (side / "05_review/stage3_proposal.md").write_text("# Stage 3 proposal\nRegime C.\n")
        rc_, blocked = rc.evaluate_gate(side, root, schema_path, args)
        assert rc_ == 1 and blocked["gate_status"] == "TIER_A_BLOCK", blocked
        assert any(b["source"] == "upstream" for b in blocked["tier_a_blockers"])
        assert not (side / "05_review/critic_gate_stage3_r1.json").exists()

        # 11. Without --fixture, mock parents never pass preflight; stage1/2 refuse to run in an integration dir.
        b1_report = validate(b1, root, fixture=True)
        write_gate(b1, b1_report)
        (b1 / "05_review/stage3_proposal.md").write_text("# Stage 3 proposal\nRegime B1.\n")
        live = pf.run_preflight(b1, "gate_b", fixture=False, project_root=root)
        assert live["status"] == "BLOCK" and any("live PASS required" in e for e in live["errors"]), live
        assert any("fixture mode" in e for e in live["errors"])
        assert pf.run_preflight(b1, "stage2", fixture=True, project_root=root)["status"] == "BLOCK"

        # 12. Backward compatibility: an in-place Stage 3 (no upstream_runs) still requires the local Gate A.
        inplace = root / "runs" / "inplace"
        (inplace / "04_results").mkdir(parents=True)
        (inplace / MANIFEST_REL).write_text(json.dumps({"regime": "A"}))
        assert not is_multi_parent(inplace) and not rc.upstream_runs(inplace)
        pre = pf.run_preflight(inplace, "stage3", fixture=True, project_root=root)
        assert pre["checked_stages"][:3] == ["stage1", "stage2", "gate_a"], pre["checked_stages"]
        assert any("Gate A has not run" in e for e in pre["errors"]), pre["errors"]
    print("Integration validator regression checks passed.")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--run-dir", type=Path, help="Integration run directory")
    ap.add_argument("--project-root", type=Path, default=Path.cwd(),
                    help="Root that relative upstream run_dir values resolve against (default: cwd)")
    ap.add_argument("--fixture", action="store_true", help="Accept mock TEST_PASS parents (cannot authorise science)")
    ap.add_argument("--check-engine", action="store_true", help="Confirm the declared engine version is installed")
    ap.add_argument("--self-test", action="store_true")
    args = ap.parse_args()
    if args.self_test:
        return _self_test()
    if not args.run_dir:
        ap.error("--run-dir is required unless --self-test is given")
    report = validate(args.run_dir, args.project_root.resolve(), args.fixture, args.check_engine)
    out = write_gate(args.run_dir.resolve(), report)
    print(f"integration gate: {report['status']} ({len(report['errors'])} errors) -> {out}")
    for e in report["errors"]:
        print(f"  ERROR {e}")
    return 0 if report["status"] == "PASS" else 1


if __name__ == "__main__":
    sys.exit(main())
