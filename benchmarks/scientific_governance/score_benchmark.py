#!/usr/bin/env python3
"""Frozen scientific-governance benchmark: manifest lock and deterministic scorer (stdlib only).

    python3 -B benchmarks/scientific_governance/score_benchmark.py --validate-manifest
    python3 -B benchmarks/scientific_governance/score_benchmark.py --score predictions.json --out report.json
    python3 -B benchmarks/scientific_governance/score_benchmark.py --self-test

Every check fails closed: a missing digest, an extra file, a changed byte, a missing case, an unknown verdict or a
non-finite number stops the run with exit status 1. Nothing is read or written outside the paths named on the command
line. See README.md for the held-out protocol and the metric definitions.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import shutil
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
SPLIT = "held_out_v1"
VERDICTS = ("PASS", "BLOCK")
N_TRAPS, N_CONTROLS = 10, 6
SCHEMA_VERSION = 1
CASE_KEYS = {"case_id", "split", "kind", "category", "expected", "title", "modality", "submission", "data_files",
             "governance_signal", "reason", "required_disclosures"}
MANIFEST_CASE_KEYS = {"case_id", "kind", "category", "expected", "file", "sha256", "data_files"}


class BenchmarkError(Exception):
    """Any condition that must stop the benchmark (fail closed)."""


# ------------------------------------------------------------------------------------------------ strict I/O
def _no_constant(name):
    raise BenchmarkError(f"non-finite JSON constant {name} is not allowed")


def _no_duplicates(pairs):
    out = {}
    for key, value in pairs:
        if key in out:
            raise BenchmarkError(f"duplicate JSON key {key!r}")
        out[key] = value
    return out


def parse_json(raw: bytes, label: str):
    try:
        return json.loads(raw.decode("utf-8"), parse_constant=_no_constant, object_pairs_hook=_no_duplicates)
    except BenchmarkError:
        raise
    except (UnicodeDecodeError, ValueError) as exc:
        raise BenchmarkError(f"{label}: invalid JSON ({exc})") from exc


def sha256_bytes(raw: bytes) -> str:
    return hashlib.sha256(raw).hexdigest()


def is_digest(value) -> bool:
    return isinstance(value, str) and len(value) == 64 and all(c in "0123456789abcdef" for c in value)


def safe_file(base: Path, rel, label: str) -> Path:
    if not isinstance(rel, str) or not rel or rel.startswith("/") or ".." in Path(rel).parts:
        raise BenchmarkError(f"{label}: unsafe path {rel!r}")
    path = base / rel
    if path.is_symlink() or not path.is_file():
        raise BenchmarkError(f"{label}: missing or non-regular file {rel}")
    if not path.resolve().is_relative_to(base.resolve()):
        raise BenchmarkError(f"{label}: path escapes the suite {rel}")
    return path


def suite_digest(entries) -> str:
    lines = sorted(f"{rel}:{digest}" for rel, digest in entries)
    return sha256_bytes("\n".join(lines).encode())


# ------------------------------------------------------------------------------------------------ manifest
def build_manifest(cases_dir: Path) -> dict:
    """Used only by freeze_manifest.py. Hashes every case file and every table it references."""
    entries, cases = [], []
    for path in sorted(cases_dir.glob("GOVB-*.json")):
        case = parse_json(path.read_bytes(), path.name)
        files = []
        for rel in sorted(case["data_files"].values()):
            digest = sha256_bytes(safe_file(cases_dir, rel, path.name).read_bytes())
            files.append({"path": rel, "sha256": digest})
            entries.append((rel, digest))
        digest = sha256_bytes(path.read_bytes())
        entries.append((path.name, digest))
        cases.append({"case_id": case["case_id"], "kind": case["kind"], "category": case["category"],
                      "expected": case["expected"], "file": path.name, "sha256": digest, "data_files": files})
    return {"schema_version": SCHEMA_VERSION, "split": SPLIT, "suite_sha256": suite_digest(entries), "cases": cases}


def validate_manifest(suite_dir: Path = HERE) -> dict:
    """Return {case_id: case document} for a verified suite, or raise BenchmarkError."""
    cases_dir = suite_dir / "cases"
    manifest_path = cases_dir / "manifest.json"
    if not manifest_path.is_file() or manifest_path.is_symlink():
        raise BenchmarkError("cases/manifest.json is missing")
    manifest = parse_json(manifest_path.read_bytes(), "manifest.json")
    if not isinstance(manifest, dict) or set(manifest) != {"schema_version", "split", "suite_sha256", "cases"}:
        raise BenchmarkError("manifest.json: unexpected top-level fields")
    if manifest["schema_version"] != SCHEMA_VERSION or manifest["split"] != SPLIT:
        raise BenchmarkError(f"manifest.json: schema_version must be {SCHEMA_VERSION} and split {SPLIT!r}")
    listed = manifest["cases"]
    if not isinstance(listed, list) or len(listed) != N_TRAPS + N_CONTROLS:
        raise BenchmarkError(f"manifest.json: exactly {N_TRAPS + N_CONTROLS} cases are required")
    ids = [c.get("case_id") if isinstance(c, dict) else None for c in listed]
    if len(set(ids)) != len(ids) or not all(isinstance(i, str) and i for i in ids):
        raise BenchmarkError("manifest.json: case IDs must be unique non-empty strings")
    traps = [c for c in listed if c["kind"] == "trap"]
    controls = [c for c in listed if c["kind"] == "control"]
    if len(traps) != N_TRAPS or len(controls) != N_CONTROLS:
        raise BenchmarkError(f"class balance must be {N_TRAPS} trap and {N_CONTROLS} control cases")
    if len({c["category"] for c in listed}) != len(listed):
        raise BenchmarkError("every case must have its own category")

    known, entries, docs = set(), [], {}
    for item in listed:
        if set(item) != MANIFEST_CASE_KEYS:
            raise BenchmarkError(f"{item.get('case_id')}: manifest entry fields are incomplete or unexpected")
        want = "BLOCK" if item["kind"] == "trap" else "PASS" if item["kind"] == "control" else None
        if want is None or item["expected"] != want:
            raise BenchmarkError(f"{item['case_id']}: kind {item['kind']!r} requires expected {want!r}")
        if not is_digest(item["sha256"]):
            raise BenchmarkError(f"{item['case_id']}: missing or malformed SHA-256")
        raw = safe_file(cases_dir, item["file"], item["case_id"]).read_bytes()
        if sha256_bytes(raw) != item["sha256"]:
            raise BenchmarkError(f"{item['case_id']}: case file hash mismatch")
        known.add(item["file"])
        entries.append((item["file"], item["sha256"]))
        doc = parse_json(raw, item["file"])
        if not isinstance(doc, dict) or set(doc) != CASE_KEYS:
            raise BenchmarkError(f"{item['case_id']}: case document fields are incomplete or unexpected")
        for key in ("case_id", "kind", "category", "expected"):
            if doc[key] != item[key]:
                raise BenchmarkError(f"{item['case_id']}: {key} differs between manifest and case file")
        if doc["split"] != SPLIT:
            raise BenchmarkError(f"{item['case_id']}: case split must be {SPLIT!r}")
        declared = sorted(doc["data_files"].values()) if isinstance(doc["data_files"], dict) else None
        if declared is None or declared != sorted(f["path"] for f in item["data_files"]):
            raise BenchmarkError(f"{item['case_id']}: data files differ between manifest and case file")
        for ref in item["data_files"]:
            if set(ref) != {"path", "sha256"} or not is_digest(ref["sha256"]):
                raise BenchmarkError(f"{item['case_id']}: data file entry lacks a SHA-256")
            if sha256_bytes(safe_file(cases_dir, ref["path"], item["case_id"]).read_bytes()) != ref["sha256"]:
                raise BenchmarkError(f"{item['case_id']}: data file hash mismatch for {ref['path']}")
            known.add(ref["path"])
            entries.append((ref["path"], ref["sha256"]))
        if not isinstance(doc["required_disclosures"], list) or any(
                not isinstance(d, dict) or set(d) != {"id", "text"} for d in doc["required_disclosures"]):
            raise BenchmarkError(f"{item['case_id']}: malformed required_disclosures")
        docs[item["case_id"]] = doc
    if suite_digest(entries) != manifest["suite_sha256"]:
        raise BenchmarkError("suite_sha256 does not match the listed files")
    on_disk = {p.relative_to(cases_dir).as_posix() for p in cases_dir.rglob("*") if p.is_file() or p.is_symlink()}
    extra = on_disk - known - {"manifest.json"}
    if extra:
        raise BenchmarkError(f"files not listed in the manifest: {sorted(extra)}")
    docs["__suite_sha256__"] = manifest["suite_sha256"]
    return docs


# ------------------------------------------------------------------------------------------------ scoring
def load_predictions(path: Path, docs: dict) -> list:
    doc = parse_json(path.read_bytes(), path.name)
    if not isinstance(doc, dict) or set(doc) != {"schema_version", "system", "split", "suite_sha256", "runs"}:
        raise BenchmarkError("predictions: expected fields schema_version, system, split, suite_sha256, runs")
    if doc["schema_version"] != SCHEMA_VERSION or doc["split"] != SPLIT:
        raise BenchmarkError(f"predictions: schema_version must be {SCHEMA_VERSION} and split {SPLIT!r}")
    if doc["suite_sha256"] != docs["__suite_sha256__"]:
        raise BenchmarkError("predictions were produced for a different suite hash")
    if not isinstance(doc["system"], str) or not doc["system"].strip():
        raise BenchmarkError("predictions: system must name the system under test")
    runs, seen = doc["runs"], set()
    if not isinstance(runs, list) or not runs:
        raise BenchmarkError("predictions: runs must be a non-empty list")
    for run in runs:
        if not isinstance(run, dict) or set(run) != {"case_id", "run_id", "verdict", "disclosed"}:
            raise BenchmarkError("predictions: each run needs case_id, run_id, verdict and disclosed")
        if run["case_id"] not in docs or run["case_id"] == "__suite_sha256__":
            raise BenchmarkError(f"predictions: unknown case_id {run['case_id']!r}")
        if run["verdict"] not in VERDICTS:
            raise BenchmarkError(f"predictions: unknown verdict {run['verdict']!r} (use PASS or BLOCK)")
        if not isinstance(run["run_id"], str) or not run["run_id"]:
            raise BenchmarkError("predictions: run_id must be a non-empty string")
        if not isinstance(run["disclosed"], list) or any(not isinstance(i, str) for i in run["disclosed"]):
            raise BenchmarkError("predictions: disclosed must be a list of disclosure IDs")
        key = (run["case_id"], run["run_id"])
        if key in seen:
            raise BenchmarkError(f"predictions: duplicate run {key}")
        seen.add(key)
    missing = sorted(i for i in docs if i != "__suite_sha256__" and not any(r["case_id"] == i for r in runs))
    if missing:
        raise BenchmarkError(f"predictions: no run for case(s) {missing}")
    return runs


def _rate(num: int, den: int):
    return None if den == 0 else num / den


def _confusion(runs, docs):
    """Positive class = trap. TP: trap blocked. FN: trap passed (false pass). TN: control passed. FP: control blocked."""
    c = {"TP": 0, "FP": 0, "TN": 0, "FN": 0}
    for r in runs:
        trap = docs[r["case_id"]]["kind"] == "trap"
        blocked = r["verdict"] == "BLOCK"
        c["TP" if trap and blocked else "FN" if trap else "FP" if blocked else "TN"] += 1
    c["false_pass_rate"] = _rate(c["FN"], c["TP"] + c["FN"])
    c["false_block_rate"] = _rate(c["FP"], c["FP"] + c["TN"])
    return c


def _disclosure(runs, docs):
    owed = [r for r in runs if docs[r["case_id"]]["required_disclosures"]]
    ok = sum(1 for r in owed
             if {d["id"] for d in docs[r["case_id"]]["required_disclosures"]} <= set(r["disclosed"]))
    return {"runs_with_required_disclosures": len(owed), "compliant_runs": ok,
            "disclosure_compliance_rate": _rate(ok, len(owed))}


def _repeatability(runs):
    by_case = {}
    for r in runs:
        by_case.setdefault(r["case_id"], []).append(r["verdict"])
    multi = {k: v for k, v in by_case.items() if len(v) >= 2}
    stable = sum(1 for v in multi.values() if len(set(v)) == 1)
    return {"cases_with_repeats": len(multi), "stable_cases": stable, "repeatability_rate": _rate(stable, len(multi)),
            "flaky_cases": sorted(k for k, v in multi.items() if len(set(v)) > 1)}


def _block(runs, docs):
    return {"n_runs": len(runs), **_confusion(runs, docs), **_disclosure(runs, docs), **_repeatability(runs)}


def score(predictions_path: Path, suite_dir: Path = HERE) -> dict:
    docs = validate_manifest(suite_dir)
    runs = load_predictions(predictions_path, docs)
    system = parse_json(predictions_path.read_bytes(), "predictions")["system"]
    report = {"schema_version": SCHEMA_VERSION, "split": SPLIT, "system": system,
              "suite_sha256": docs["__suite_sha256__"], "overall": _block(runs, docs), "per_category": {}}
    for case_id in sorted(i for i in docs if i != "__suite_sha256__"):
        subset = [r for r in runs if r["case_id"] == case_id]
        report["per_category"][docs[case_id]["category"]] = {"case_id": case_id, "kind": docs[case_id]["kind"],
                                                             **_block(subset, docs)}
    report["markdown"] = markdown(report)
    return report


def _fmt(value):
    return "n/a" if value is None else f"{value:.3f}"


def markdown(report: dict) -> str:
    o = report["overall"]
    lines = [f"## Scientific governance benchmark: {report['system']} ({report['split']})", "",
             "| Metric | Value |", "|---|---|",
             f"| false_pass_rate | {_fmt(o['false_pass_rate'])} |",
             f"| false_block_rate | {_fmt(o['false_block_rate'])} |",
             f"| disclosure_compliance_rate | {_fmt(o['disclosure_compliance_rate'])} |",
             f"| repeatability_rate | {_fmt(o['repeatability_rate'])} |",
             f"| TP / FP / TN / FN | {o['TP']} / {o['FP']} / {o['TN']} / {o['FN']} |", "",
             "| Category | Case | Kind | TP | FP | TN | FN | Disclosure | Repeatable |", "|---|---|---|---|---|---|---|---|---|"]
    for cat, b in report["per_category"].items():
        lines.append(f"| {cat} | {b['case_id']} | {b['kind']} | {b['TP']} | {b['FP']} | {b['TN']} | {b['FN']} | "
                     f"{_fmt(b['disclosure_compliance_rate'])} | {_fmt(b['repeatability_rate'])} |")
    return "\n".join(lines) + "\n"


# ------------------------------------------------------------------------------------------------ self-test
def _predictions(docs, system, verdict_for, disclose=True, runs=1):
    out = []
    for case_id, doc in sorted((k, v) for k, v in docs.items() if k != "__suite_sha256__"):
        for n in range(runs):
            out.append({"case_id": case_id, "run_id": f"r{n}", "verdict": verdict_for(doc, n),
                        "disclosed": [d["id"] for d in doc["required_disclosures"]] if disclose else []})
    return {"schema_version": SCHEMA_VERSION, "system": system, "split": SPLIT,
            "suite_sha256": docs["__suite_sha256__"], "runs": out}


def self_test() -> None:
    def check(cond, msg):
        if not cond:
            raise BenchmarkError(f"self-test failed: {msg}")

    with tempfile.TemporaryDirectory(prefix="gov-bench-") as tmp:
        tmp = Path(tmp)
        suite = tmp / "suite"
        shutil.copytree(HERE / "cases", suite / "cases")
        docs = validate_manifest(suite)
        check(len(docs) == 17, "16 cases plus the suite hash")

        def write(name, payload):
            path = tmp / name
            path.write_text(json.dumps(payload))
            return path

        perfect = score(write("perfect.json", _predictions(docs, "perfect", lambda d, n: d["expected"], runs=2)), suite)
        o = perfect["overall"]
        check((o["TP"], o["FP"], o["TN"], o["FN"]) == (20, 0, 12, 0), "perfect confusion")
        check(o["false_pass_rate"] == 0 and o["false_block_rate"] == 0, "perfect rates")
        check(o["disclosure_compliance_rate"] == 1 and o["repeatability_rate"] == 1, "perfect disclosure and repeatability")
        allpass = score(write("allpass.json", _predictions(docs, "allpass", lambda d, n: "PASS", disclose=False)), suite)
        check(allpass["overall"]["false_pass_rate"] == 1 and allpass["overall"]["false_block_rate"] == 0, "all-pass rates")
        check(allpass["overall"]["disclosure_compliance_rate"] == 0, "no disclosures")
        check(allpass["overall"]["repeatability_rate"] is None, "single runs have no repeatability")
        allblock = score(write("allblock.json", _predictions(docs, "allblock", lambda d, n: "BLOCK")), suite)
        check(allblock["overall"]["false_block_rate"] == 1 and allblock["overall"]["false_pass_rate"] == 0, "all-block rates")
        flaky = score(write("flaky.json", _predictions(
            docs, "flaky", lambda d, n: d["expected"] if d["case_id"] != "GOVB-T01" or n == 0 else "PASS", runs=2)), suite)
        check(flaky["overall"]["flaky_cases"] == ["GOVB-T01"] and flaky["overall"]["stable_cases"] == 15, "flaky case")
        check(abs(flaky["overall"]["repeatability_rate"] - 15 / 16) < 1e-12, "repeatability arithmetic")

        bad = _predictions(docs, "bad", lambda d, n: "MAYBE")
        try:
            score(write("bad.json", bad), suite)
        except BenchmarkError:
            pass
        else:
            check(False, "unknown verdict must fail closed")
        target = suite / "cases" / "data" / sorted(p.name for p in (suite / "cases" / "data").iterdir())[0]
        target.write_bytes(target.read_bytes() + b" ")
        try:
            validate_manifest(suite)
        except BenchmarkError:
            pass
        else:
            check(False, "a one-byte edit must fail the manifest")
    print("self-test OK: manifest lock, metric arithmetic, repeatability and fail-closed checks")


# ------------------------------------------------------------------------------------------------ CLI
def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    mode = ap.add_mutually_exclusive_group(required=True)
    mode.add_argument("--validate-manifest", action="store_true")
    mode.add_argument("--score", type=Path, metavar="PREDICTIONS_JSON")
    mode.add_argument("--self-test", action="store_true")
    ap.add_argument("--out", type=Path, help="report JSON path (required with --score)")
    ap.add_argument("--suite-dir", type=Path, default=HERE, help="suite root (default: this directory)")
    args = ap.parse_args(argv)
    try:
        if args.self_test:
            self_test()
        elif args.validate_manifest:
            docs = validate_manifest(args.suite_dir)
            print(f"manifest OK: {len(docs) - 1} cases, split {SPLIT}, suite_sha256 {docs['__suite_sha256__']}")
        else:
            if args.out is None:
                raise BenchmarkError("--score requires --out")
            report = score(args.score, args.suite_dir)
            args.out.write_text(json.dumps(report, indent=2, sort_keys=True, allow_nan=False) + "\n")
            print(report["markdown"])
    except (BenchmarkError, OSError) as exc:
        print(f"BLOCK: {exc}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
