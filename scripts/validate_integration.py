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
  regime B3_unpaired
               single-cell parents measured on different cells (e.g. scRNA in one cohort, scATAC in
               another): shared cell states only. shared_cell_states must be declared; the shared-unit
               audit must equal the recomputed overlap; cross-layer cell correlation must be false and no
               cell-level correlation outputs may be declared; donor-level correlation needs shared donors.
  regime C     pairing must be unpaired; cross-layer donor correlation must be false and no
               correlation tables may be declared.
  containers   primary tables may be csv/tsv (optionally compressed), h5ad, h5mu, rds or parquet; the
               declared or inferred format must match the file's signature bytes. Regime A reads effect
               and SE columns, so it needs a tabular (csv/tsv/parquet) table.
  cell level   cross_layer_cell_correlation is only defined for regime B3 (the same cells in every layer).
  donor views  schema 1.1, regimes B1/B2: every scrna/citeseq parent names a reviewed donor-level view
               (donor_view). resolve_donor_view() is the only loader, shared with run_integration.py and
               stats_diagnostics.py: it re-verifies Gate A, then recomputes axes, cell membership, donor labels
               and matrix values from the reviewed source files. One CITE-seq run may supply exactly two entries
               (its RNA and ADT views of the same cells); any other repeated parent is blocked.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import subprocess
import sys
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))
from validate_design import MISSING, infer_format, format_problem  # noqa: E402

MANIFEST_REL = "04_results/harmonization_manifest.json"
GATE_REL = "04_results/integration_gate.json"
SCHEMA = ROOT / "schemas" / "harmonization_manifest.schema.json"
ENGINES = {
    "A": {"metafor"},
    "B1": {"MOFA2", "mofapy2"},
    "B2": {"mixOmics"},
    "B3": {"Seurat"},
    "B3_unpaired": {"Seurat", "scvi-tools", "scglue", "none", "side-by-side"},
    "C": {"none", "side-by-side"},
}
CONTAINERS = {
    "A": {"MultiAssayExperiment", "MuData", "HiData", "none"},
    "B1": {"MultiAssayExperiment", "MuData", "HiData"},
    "B2": {"MultiAssayExperiment", "MuData", "HiData"},
    "B3": {"SeuratObject", "MuData", "HiData"},
    "B3_unpaired": {"SeuratObject", "MuData", "HiData", "AnnData", "none"},
    "C": {"MultiAssayExperiment", "MuData", "HiData", "none"},
}
R_ENGINES = {"metafor", "MOFA2", "mixOmics", "Seurat"}
FORBIDDEN_C_KEYS = ("donor_correlation", "cross_layer_correlation", "donor_level_correlation")
FORBIDDEN_CELL_KEYS = ("cell_correlation", "cell_level_correlation", "per_cell_correlation")
SINGLE_CELL = {"scrna", "citeseq", "scatac", "multiome", "scrnaseq"}
PY_ENGINES = {"mofapy2": "mofapy2", "scvi-tools": "scvi-tools", "scglue": "scglue"}


def table_header(table: Path, fmt: str) -> list[str]:
    """Column names of a tabular primary table; raises ValueError for non-tabular containers."""
    if fmt in ("csv", "tsv"):
        import bz2
        import gzip
        import lzma
        opener = {".gz": gzip.open, ".bz2": bz2.open, ".xz": lzma.open}.get(table.suffix.lower(), open)
        with opener(table, "rt", newline="", encoding="utf-8") as fh:
            return next(csv.reader(fh, delimiter="," if fmt == "csv" else "\t"), [])
    if fmt == "parquet":
        try:
            import pyarrow.parquet as pq
        except ImportError as exc:
            raise ValueError("pyarrow is required to read parquet column names") from exc
        return list(pq.read_schema(table).names)
    raise ValueError(f"{fmt} is a container, not an effect-size table")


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


# ------------------------------------------------------------------------------------ reviewed donor views
VIEW_ROOT = "04_results/integration_views"
VIEW_SCHEMA = ROOT / "schemas" / "integration_donor_view.schema.json"
VIEW_MODALITIES = ("scrna", "citeseq")
OBSERVATIONS_REL = "02_qc_and_prep/obs.csv"
REGISTRY_REL = "02_qc_and_prep/matrix_registry.json"
CONFIG_REL = "01_download/sc_config.json"
SUMMARY_REL = "04_results/analysis_summary.json"
DESIGN_REL = "01_download/design_gate.json"
EMPIRICAL_REL = "02_qc_and_prep/qc_empirical.json"
PLAN_REL = "execution_plan.json"
MODALITY_ALIASES = {"scrnaseq": "scrna", "atacseq": "bulk_atac"}
CELL_CONFIGS = (CONFIG_REL, "01_download/multiome_config.json")
CELL_RUNNERS = ("scripts/run_sc.py", "scripts/run_multiome.py")
FIXTURE_RECORDS = (*CELL_CONFIGS, "01_download/proteomics_config.json", "01_download/study_config.json",
                   "02_qc_and_prep/model_config.json", PLAN_REL)
NORMALIZATION = {
    "log2_1p_cpm": "log2(1 + CPM) of summed raw counts per donor",
    "dsb": "dsb::DSBNormalizeProtein with matched empty droplets, then the mean over cells per donor",
    "clr": "Seurat CLR (margin 2) without ambient correction, then the mean over cells per donor",
}


def check_ids(values, label: str) -> list[str]:
    """Identifiers exactly as stored: present, unique strings without surrounding or embedded line whitespace."""
    values = list(values)
    if not values:
        raise ValueError(f"No {label}")
    for v in values:
        if not isinstance(v, str) or v.strip() != v or v.lower() in MISSING or any(c in v for c in "\n\r\t"):
            raise ValueError(f"Missing or malformed {label}: {v!r}")
    if len(set(values)) != len(values):
        raise ValueError(f"Duplicate {label}")
    return values


def canonical_json_sha256(obj) -> str:
    """SHA-256 of the canonical UTF-8 JSON encoding (arrays keep their order)."""
    return hashlib.sha256(json.dumps(obj, ensure_ascii=False, separators=(",", ":"),
                                     allow_nan=False).encode("utf-8")).hexdigest()


def axis_sha256(values, label: str) -> str:
    return canonical_json_sha256(check_ids(values, label))


def membership_sha256(triples) -> str:
    """Hash of the sorted [donor, cell_type, cell_id] triples behind one donor view."""
    rows = sorted(list(t) for t in triples)
    check_ids((r[2] for r in rows), "cell IDs")
    for column, label in ((0, "donor IDs"), (1, "cell types")):
        check_ids(sorted({r[column] for r in rows}), label)
    return canonical_json_sha256(rows)


@dataclass(frozen=True)
class DonorView:
    """One verified donor view. values[i][j] is feature i in donor j; ledger[j] describes donor j."""
    descriptor: dict
    features: list
    donors: list
    values: list
    ledger: list


def _csv(path: Path) -> tuple[list[str], csv.reader]:
    with path.open(newline="", encoding="utf-8") as fh:
        rows = list(csv.reader(fh, strict=True))
    if not rows or any(len(r) != len(rows[0]) for r in rows):
        raise ValueError(f"{path.name}: empty or ragged table")
    return rows[0], rows[1:]


def _records(path: Path, required=()) -> list[dict]:
    header, rows = _csv(path)
    check_ids(header, f"{path.name} columns")
    if not set(required) <= set(header):
        raise ValueError(f"{path.name} lacks columns {sorted(set(required) - set(header))}")
    return [dict(zip(header, r)) for r in rows]


def _numbers(row, label: str) -> list[float]:
    out = [float(v) for v in row]
    if not all(math.isfinite(v) for v in out):
        raise ValueError(f"Nonfinite values in {label}")
    return out


def _reviewed_file(run: Path, rel, digest: str | None, approved: dict | None, label: str) -> Path:
    """A regular file inside the parent run (no absolute path, traversal or symlink) whose bytes match digest and,
    when approved is given, the Gate A evidence manifest."""
    from visual_gate import safe_path
    path = safe_path(run, rel)
    if not path.is_file():
        raise ValueError(f"{label} not found: {rel}")
    disk = sha256(path)
    if digest is not None and disk != digest:
        raise ValueError(f"{label} SHA-256 mismatch: {rel}")
    if approved is not None and approved.get(f"run/{rel}") != disk:
        raise ValueError(f"{label} {rel} is not the file approved at Gate A")
    return path


def _close(a: float, b: float) -> bool:
    return math.isclose(a, b, rel_tol=1e-9, abs_tol=1e-9)


def _expected_rna(path: Path, features: list, donors: list) -> list[list[float]]:
    header, rows = _csv(path)
    if header != ["feature_id", *donors] or [r[0] for r in rows] != features:
        raise ValueError("RNA view axes differ from the pseudobulk counts")
    counts = [_numbers(r[1:], path.name) for r in rows]
    if any(v < 0 or v != math.floor(v) for r in counts for v in r):
        raise ValueError("Pseudobulk counts must be nonnegative integers")
    depth = [math.fsum(column) for column in zip(*counts)]
    if min(depth) <= 0:
        raise ValueError("Empty pseudobulk library")
    return [[math.log2(1 + 1e6 * v / d) for v, d in zip(r, depth)] for r in counts]


def _expected_adt(path: Path, features: list, donors: list, member: dict, cells: set) -> list[list[float]]:
    with path.open(newline="", encoding="utf-8") as fh:
        reader = csv.reader(fh, strict=True)
        if next(reader, None) != ["cell_id", *features]:
            raise ValueError("ADT view features differ from the normalized non-control ADT panel")
        column = {d: j for j, d in enumerate(donors)}
        total, n, seen = [[0.0] * len(donors) for _ in features], [0] * len(donors), []
        for row in reader:
            seen.append(row[0])
            if len(row) != len(features) + 1:
                raise ValueError(f"{path.name}: ragged table")
            if row[0] in member:
                j = column[member[row[0]]]
                n[j] += 1
                for i, v in enumerate(_numbers(row[1:], path.name)):
                    total[i][j] += v
    if len(seen) != len(set(seen)) or set(seen) != cells:
        raise ValueError("Normalized ADT cells differ from the reviewed observations")
    return [[v / k for v, k in zip(r, n)] for r in total]


def check_donor_view(run: Path, rel: str, digest: str | None = None, approved: dict | None = None) -> DonorView:
    """Verify one exported view against the files it was built from; raises ValueError on any mismatch.

    Nothing in the descriptor is taken on trust: file locations follow from the group, axes come from the matrix
    and the donor ledger, membership, cell counts and donor labels from the per-cell observations, and the matrix
    values are recomputed from the pseudobulk counts (RNA) or the normalized ADT table. approved maps Gate A
    evidence paths to hashes; the exporter itself calls this before Gate A without it."""
    from jsonschema import Draft202012Validator
    from visual_gate import load_json_strict

    def load(path, sha, label):
        return _reviewed_file(run, path, sha, approved, label)

    d = load_json_strict(load(rel, digest, "donor view descriptor"))
    problems = [e.message for e in Draft202012Validator(json.loads(VIEW_SCHEMA.read_text())).iter_errors(d)]
    if problems:
        raise ValueError(f"donor view descriptor schema: {problems}")
    folder, assay, kind = f"{VIEW_ROOT}/{d['group_id']}", d["assay"], d["cell_type"]
    expected = {"matrix": f"{folder}/{assay}.csv", "metadata": f"{folder}/donors.csv",
                "observations": OBSERVATIONS_REL,
                "source": f"04_results/{d['group_id']}/counts.csv" if assay == "rna"
                else "04_results/adt_normalized.csv"}
    wrong = [k for k, path in expected.items() if d[k]["path"] != path]
    if rel != f"{folder}/{assay}.view.json" or wrong:
        raise ValueError(f"donor view paths do not belong to {d['group_id']}/{assay}: {wrong or rel}")

    registry = load_json_strict(load(REGISTRY_REL, None, "matrix registry"))
    canonical = [m for m in registry.get("matrices", []) if m.get("canonical")]
    if (registry.get("modality"), registry.get("unit_level"), registry.get("unit_col")) != \
            (d["modality"], "cell", "donor") or len(canonical) != 1 or \
            {k: canonical[0].get(k) for k in ("path", "sha256")} != d["canonical"]:
        raise ValueError("donor view canonical matrix differs from the cell-level matrix registry")
    load(d["canonical"]["path"], d["canonical"]["sha256"], "canonical matrix")
    cfg = load_json_strict(load(CONFIG_REL, None, "single-cell configuration"))
    scale = "log2_1p_cpm" if assay == "rna" else "dsb" if cfg.get("background") else "clr"
    if cfg.get("modality") != d["modality"] or d["scale"] != scale or d["normalization"] != NORMALIZATION[scale]:
        raise ValueError("donor view normalization differs from the reviewed configuration")
    fits = load_json_strict(load(SUMMARY_REL, None, "analysis summary")).get("fits", {})
    if fits.get(kind, {}).get("folder") != d["group_id"]:
        raise ValueError(f"{d['group_id']} is not the pseudobulk group fitted for cell type {kind!r}")
    controls = cfg.get("isotypes") or []
    if d["excluded_controls"] != (controls if assay == "adt" else []):
        raise ValueError("excluded_controls differ from the configured isotype controls")
    if d["modality"] == "citeseq":
        # The empirical QC inventory is an independent record: emptying the configuration cannot hide a control.
        observed = load_json_strict(load(EMPIRICAL_REL, None, "empirical QC")).get("isotypes")
        if not isinstance(observed, list) or sorted(map(str, observed)) != sorted(map(str, controls)):
            raise ValueError(f"isotype controls in the empirical QC {observed} differ from the configuration {controls}")
        panel = load("04_results/adt_normalized.csv", None, "normalized ADT table")
        with panel.open(newline="", encoding="utf-8") as fh:
            survived = sorted(set(next(csv.reader(fh), [])) & {*controls, *observed})
        if survived:
            raise ValueError(f"isotype controls in the normalized ADT table: {survived}")

    # Donor ledger and matrix, loaded together.
    columns = ["sample_id", "donor", "condition", *(["batch"] if cfg.get("batch") else []), "cell_type", "n_cells"]
    meta = load(d["metadata"]["path"], d["metadata"]["sha256"], "donor ledger")
    if _csv(meta)[0] != columns:
        raise ValueError(f"donor ledger columns must be {columns}")
    ledger = _records(meta)
    donors = check_ids((r["donor"] for r in ledger), "donor IDs")
    if any(r["sample_id"] != r["donor"] for r in ledger):
        raise ValueError("donor ledger sample_id must equal donor")
    if {r["cell_type"] for r in ledger} != {kind}:
        raise ValueError("donor ledger cell_type differs from the descriptor")
    header, rows = _csv(load(d["matrix"]["path"], d["matrix"]["sha256"], "donor view matrix"))
    if header != ["feature_id", *donors]:
        raise ValueError("donor order differs between the matrix and the donor ledger")
    features = check_ids((r[0] for r in rows), "feature IDs")
    values = [_numbers(r[1:], "the donor view matrix") for r in rows]
    if d["donor_ids"] != donors or d["n_donors"] != len(donors) or \
            d["donor_axis_sha256"] != axis_sha256(donors, "donor IDs"):
        raise ValueError("donor axis differs from the descriptor")
    if d["n_features"] != len(features) or d["feature_axis_sha256"] != axis_sha256(features, "feature IDs"):
        raise ValueError("feature axis differs from the descriptor")
    leaked = sorted(set(features) & set(controls)) if assay == "adt" else []
    if leaked:
        raise ValueError(f"isotype controls in the ADT view: {leaked}")

    # Cells behind each donor profile.
    labels = [c for c in columns if c not in ("sample_id", "cell_type", "n_cells")]
    obs = _records(load(OBSERVATIONS_REL, d["observations"]["sha256"], "observations"), ["cell_id", "cell_type", *labels])
    cells = set(check_ids((r["cell_id"] for r in obs), "cell IDs"))
    inside = [r for r in obs if r["cell_type"] == kind]
    member = {r["cell_id"]: r["donor"] for r in inside}
    if d["membership_sha256"] != membership_sha256((r["donor"], kind, r["cell_id"]) for r in inside):
        raise ValueError("cell membership differs from the descriptor")
    if set(member.values()) != set(donors):
        raise ValueError("donor view donors differ from the donors observed for this cell type")
    for r in ledger:
        own = [o for o in inside if o["donor"] == r["donor"]]
        if r["n_cells"] != str(len(own)):
            raise ValueError(f"n_cells for donor {r['donor']} differs from the reviewed observations")
        if any(o[c] != r[c] for o in own for c in labels):
            raise ValueError(f"condition or batch for donor {r['donor']} differs from the reviewed observations")

    source = load(d["source"]["path"], d["source"]["sha256"], "donor view source")
    again = _expected_rna(source, features, donors) if assay == "rna" else \
        _expected_adt(source, features, donors, member, cells)
    if not all(_close(a, b) for x, y in zip(values, again) for a, b in zip(x, y)):
        raise ValueError("donor view matrix values differ from their reviewed source")
    return DonorView(d, features, donors, values, ledger)


def _parent_records(run: Path, rels) -> tuple[dict, list[str]]:
    """({path: object}, problems) for the parent records that exist. A malformed record is a problem, not absent."""
    from visual_gate import load_json_strict, safe_path
    found, problems = {}, []
    for rel in rels:
        try:
            path = safe_path(run, rel)
            if path.exists():
                found[rel] = load_json_strict(path)
                if not isinstance(found[rel], dict):
                    raise ValueError(f"{rel} is not a JSON object")
        except (OSError, ValueError) as exc:
            found.pop(rel, None)
            problems.append(f"unreadable parent record: {exc}")
    return found, problems


def parent_identity(run: Path) -> tuple[str | None, list[str]]:
    """(modality, contradictions) of a parent from its registry, design gate, assay configuration and execution plan.

    No single record decides. One that calls a single-cell run bulk, or donor-level, contradicts the others and is an
    error. Legacy bulk RNA-seq runs record no modality and give (None, [])."""
    found, problems = _parent_records(run, (REGISTRY_REL, DESIGN_REL, *CELL_CONFIGS, PLAN_REL))
    claims, cell, donor = {}, [], []
    for rel, record in found.items():
        modality = record.get("modality")
        if modality is not None:
            claims[rel] = MODALITY_ALIASES.get(str(modality), str(modality))
            (cell if claims[rel] in SINGLE_CELL else donor).append(rel)
        if rel in (REGISTRY_REL, DESIGN_REL) and record.get("unit_level") is not None:
            (cell if record["unit_level"] == "cell" else donor).append(rel)
        if rel in CELL_CONFIGS or record.get("runner") in CELL_RUNNERS or "cell_count" in record:
            cell.append(rel)
    if (run / VIEW_ROOT).exists():
        cell.append(VIEW_ROOT)
    if len(set(claims.values())) > 1:
        problems.append(f"contradictory parent modality: {claims}")
    if cell and donor:
        problems.append(f"contradictory parent identity: {sorted(set(cell))} establish a single-cell run, "
                        f"{sorted(set(donor))} declare bulk or donor-level data")
    if cell and not claims:
        problems.append(f"{sorted(set(cell))} establish a single-cell run but no record names its modality")
    return next(iter(claims.values()), None), problems


def fixture_errors(run: Path, fixture: bool) -> list[str]:
    """A run marked as a fixture never enters live integration, even with a live PASS gate. Records that state
    different fixture flags are rejected in both modes."""
    from visual_gate import plan_fixture_errors
    found, problems = _parent_records(run, FIXTURE_RECORDS)
    problems += plan_fixture_errors(run, fixture)
    flags = {rel: record["fixture"] for rel, record in found.items() if "fixture" in record}
    if any(type(v) is not bool for v in flags.values()):
        problems.append(f"fixture must be true or false: {flags}")
    elif len(set(flags.values())) > 1:
        problems.append(f"contradictory fixture flags: {flags}")
    if not fixture and any(v is True for v in flags.values()):
        problems.append(f"{[rel for rel, v in flags.items() if v is True]} mark this parent as a fixture: it cannot "
                        "enter live integration")
    return problems


def needs_donor_view(entry: dict, project_root: Path, regime: str, fixture: bool) -> bool:
    """Choose the loader of one parent: True for resolve_donor_view(), False for its own table or container.

    Called before any matrix is opened, by verify_upstream(), run_integration.py and stats_diagnostics.py. Raises
    ValueError on contradictory identity or fixture records, when the entry's modality differs from what the parent's
    records establish, and when a matched model would read a scRNA or CITE-seq parent without a donor view."""
    run = resolve_run(entry, project_root)
    modality, problems = parent_identity(run)
    problems += fixture_errors(run, fixture)
    declared = MODALITY_ALIASES.get(entry.get("modality"), entry.get("modality"))
    if modality is not None and declared != modality:
        problems.append(f"declared modality {declared!r} differs from the parent's recorded {modality!r}")
    view = entry.get("donor_view") is not None
    if regime in ("B1", "B2") and not view and {declared, modality} & set(VIEW_MODALITIES):
        problems.append("a single-cell parent of a matched model needs a reviewed donor_view")
    if problems:
        raise ValueError("; ".join(problems))
    return view


def parent_approval(run: Path, entry: dict, project_root: Path, fixture: bool) -> tuple[dict, dict, list[str]]:
    """(gate record, {evidence path: sha256}, staleness errors) of a parent's latest Gate A. Raises when the approval
    does not verify. Fixture mode also accepts a mock TEST_PASS parent. Live mode rejects every parent that any of its
    records marks as a fixture, whatever its gate says."""
    from gate_verify import latest_round, verify_gate

    flagged = fixture_errors(run, fixture)
    if flagged:
        raise ValueError("; ".join(flagged))
    try:
        gate = verify_gate(run, "stage2", fixture=False, project_root=project_root)
    except (OSError, ValueError, KeyError, TypeError):
        if not fixture:
            raise
        gate = verify_gate(run, "stage2", fixture=True, project_root=project_root)
    review = run / "05_review"
    latest = latest_round(review, "stage2")
    errors = []
    if entry.get("stage2_gate_file") != f"05_review/critic_gate_stage2_r{latest}.json":
        errors.append(f"stage2_gate_file must be the latest round (05_review/critic_gate_stage2_r{latest}.json)")
    if gate["bundle_sha256"] != entry.get("stage2_bundle_sha256"):
        errors.append("stage2_bundle_sha256 does not match the approved gate")
    evidence = json.loads((review / f"evidence_manifest_stage2_r{latest}.json").read_text())
    return gate, {i["path"]: i["sha256"] for i in evidence["files"]}, errors


def resolve_donor_view(entry: dict, project_root: Path, fixture: bool = False,
                       approved: dict | None = None) -> DonorView:
    """The one way a single-cell parent enters a matched model. Raises ValueError unless the parent's latest Gate A
    verifies (live PASS; fixture=True also accepts TEST_PASS), the entry names a reviewed view and that view matches
    its sources. There is no fallback to cell-level containers, DE tables or samples.csv. approved may be passed by a
    caller that has just verified the same parent."""
    ref = entry.get("donor_view")
    if not isinstance(ref, dict) or set(ref) != {"path", "sha256", "assay"}:
        raise ValueError("a single-cell parent needs donor_view {path, sha256, assay}")
    if entry.get("modality") not in VIEW_MODALITIES or entry.get("primary_table_format") != "csv" or \
            entry.get("unit_column") != "donor":
        raise ValueError("a donor view needs modality scrna or citeseq, primary_table_format csv and unit_column donor")
    run = resolve_run(entry, project_root)
    modality, problems = parent_identity(run)
    if problems or modality != entry["modality"]:
        raise ValueError("; ".join(problems) or f"the parent's records establish modality {modality!r}")
    if approved is None:
        _, approved, stale = parent_approval(run, entry, project_root, fixture)
        if stale:
            raise ValueError("; ".join(stale))
    view = check_donor_view(run, ref["path"], ref["sha256"], approved)
    if (view.descriptor["assay"], view.descriptor["modality"]) != (ref["assay"], entry["modality"]):
        raise ValueError("donor_view assay or modality differs from its descriptor")
    if view.descriptor["matrix"] != {"path": entry.get("primary_table"), "sha256": entry.get("primary_table_sha256")}:
        raise ValueError("primary_table is not the reviewed donor view matrix")
    return view


def view_ledger(run: Path, entry: dict) -> list[dict]:
    """The donor ledger an entry's hash-bound descriptor names ([] when it cannot be read)."""
    from visual_gate import load_json_strict
    ref = entry["donor_view"]
    try:
        descriptor = load_json_strict(_reviewed_file(run, ref["path"], ref["sha256"], None, "descriptor"))
        meta = descriptor["metadata"]
        return _records(_reviewed_file(run, meta["path"], meta["sha256"], None, "donor ledger"), ["donor", "condition"])
    except (OSError, ValueError, KeyError, TypeError):
        return []


def duplicate_parent_errors(manifest: dict, project_root: Path, records: list[dict]) -> list[str]:
    """Each parent run appears once, except the RNA and ADT views of the same cells of one CITE-seq run. Those are
    two assays of one study and are never independent evidence. records come from verify_upstream()."""
    groups: dict = {}
    for entry, record in zip(manifest["upstream_runs"], records):
        groups.setdefault(resolve_run(entry, project_root), []).append((entry, record.get("donor_view")))
    errors = []
    for run, items in groups.items():
        if len(items) == 1:
            continue
        entries, views = [e for e, _ in items], [v for _, v in items]
        same = ("group_id", "cell_type", "donor_axis_sha256", "membership_sha256")
        if not (len(items) == 2 and manifest["regime"] in ("B1", "B2") and all(views)
                and all(e["modality"] == "citeseq" for e in entries)
                and {v["assay"] for v in views} == {"rna", "adt"}
                and all(views[0][k] == views[1][k] for k in same)
                and len({(e["stage2_gate_file"], e["stage2_bundle_sha256"]) for e in entries}) == 1
                and len({e["primary_table"] for e in entries}) == 2 and len({e["assay_id"] for e in entries}) == 2):
            errors.append(f"Duplicate parent {run.name}: {[e['assay_id'] for e in entries]}. Only the RNA and ADT "
                          "views of one cell type from one reviewed CITE-seq run may share a parent (regimes B1, B2)")
    return errors


def donor_view_errors(manifest: dict, project_root: Path, records: list[dict]) -> list[str]:
    """Cell type, biological unit and condition rules across the parents of a matched analysis with donor views."""
    entries = manifest["upstream_runs"]
    if not any("donor_view" in e for e in entries):
        return []
    errors = []
    kinds = sorted({r["donor_view"]["cell_type"] for r in records if r.get("donor_view")})
    if len(kinds) > 1:
        errors.append(f"a matched single-cell analysis uses one cell type, found {kinds}")
    conditions: dict = {}
    for e in entries:
        run = resolve_run(e, project_root)
        if "donor_view" in e:
            rows, column = view_ledger(run, e), "donor"
        else:
            column = unit_ids(run, e)[1]
            rows = _records(run / "01_download/samples.csv") if column else []
        units = [r.get(column) for r in rows]
        if len(set(units)) != len(units):
            errors.append(f"{e['assay_id']}: repeated biological units; a matched model needs one profile per donor")
        for unit, row in zip(units, rows):
            if "condition" in row and conditions.setdefault(unit, row["condition"]) != row["condition"]:
                errors.append(f"{e['assay_id']}: donor {unit} has conflicting conditions across parents")
    return errors


def unit_ids(run: Path, entry: dict) -> tuple[set[str], str | None]:
    """Biological units of one parent. A donor view is counted from its own ledger: a donor without cells of that
    type has no profile, whatever samples.csv lists."""
    if entry.get("donor_view"):
        found = {r["donor"] for r in view_ledger(run, entry)}
        return found, "donor" if found else None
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
            gate, approved, stale = parent_approval(run, entry, project_root, fixture)
        except (OSError, ValueError, KeyError, TypeError) as exc:
            errors.append(f"{aid}: Stage 2 approval does not verify (live PASS required"
                          f"{' or mock TEST_PASS' if fixture else ''}): {exc}")
            continue
        rec.update(gate_status=gate["gate_status"], round=gate["round"], bundle_sha256=gate["bundle_sha256"])
        errors += [f"{aid}: {problem}" for problem in stale]
        try:
            view_parent = needs_donor_view(entry, project_root, manifest.get("regime"), fixture)
        except (OSError, ValueError, KeyError, TypeError) as exc:
            errors.append(f"{aid}: {exc}")
            view_parent = False
        if view_parent:
            try:
                view = resolve_donor_view(entry, project_root, fixture, approved).descriptor
                rec["donor_view"] = {k: view[k] for k in ("assay", "group_id", "cell_type", "n_donors", "n_features",
                                                          "donor_axis_sha256", "membership_sha256")}
            except (OSError, ValueError, KeyError, TypeError) as exc:
                errors.append(f"{aid}: donor view does not verify: {exc}")
        table = run / str(entry.get("primary_table", ""))
        if not table.is_file():
            errors.append(f"{aid}: primary_table not found: {entry.get('primary_table')}")
            continue
        fmt = entry.get("primary_table_format") or infer_format(table)
        problem = format_problem(table, entry.get("primary_table_format"))
        if problem:
            errors.append(f"{aid}: primary_table {problem}")
        rec["primary_table_format"] = fmt
        disk = sha256(table)
        rec["primary_table_sha256"] = disk
        if disk != entry.get("primary_table_sha256"):
            errors.append(f"{aid}: primary_table SHA-256 differs from the harmonization manifest")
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


ESTIMAND_FIELDS = ("target_population", "numerator_population", "denominator_population",
                   "feature_id_type", "effect_scale")


def _norm(text) -> str:
    return " ".join(str(text).split()).casefold()


def estimand_errors(manifest: dict) -> list[str]:
    """Regime A pools one estimand: equal contrast labels are not enough, the populations must match too."""
    target = manifest.get("estimand")
    if not isinstance(target, dict):
        return ["regime A requires a structured manifest-level estimand (target, numerator and denominator "
                "populations, feature ID type, effect scale); matching contrast labels alone do not establish "
                "a common estimand"]
    errors = []
    for r in manifest["upstream_runs"]:
        own = r.get("estimand")
        if not isinstance(own, dict):
            errors.append(f"{r['assay_id']}: regime A requires a per-parent estimand matching the manifest estimand")
            continue
        differ = [f for f in ESTIMAND_FIELDS if _norm(own.get(f, "")) != _norm(target.get(f, ""))]
        if differ:
            errors.append(f"{r['assay_id']}: estimand differs from the manifest in {differ}; pool only parents "
                          "that estimate the same population contrast")
    return errors


def influence_flagged(run: Path, entry: dict) -> tuple[int, list[str]]:
    """Rows that carry a finite effect and SE although the parent withheld inference for them.

    Two sources: the parent's Gate A FDR audit (04_results/fdr_audit.csv, eligibility_reason other than
    'eligible', e.g. cooks_outlier) and, in the primary table itself, rows with finite effect and SE but a
    missing p-value. Returns (count, example feature IDs).
    """
    import math

    table = run / entry["primary_table"]
    fmt = entry.get("primary_table_format") or infer_format(table) or "csv"
    effect, se = entry.get("effect_column", "log2FoldChange"), entry.get("se_column", "lfcSE")

    def finite(value) -> bool:
        try:
            return math.isfinite(float(value))
        except (TypeError, ValueError):
            return False

    if fmt in ("csv", "tsv"):
        with table.open(newline="", encoding="utf-8") as fh:
            rows = list(csv.DictReader(fh, delimiter="," if fmt == "csv" else "\t"))
    elif fmt == "parquet":
        import pyarrow.parquet as pq
        rows = pq.read_table(table).to_pylist()
    else:
        return 0, []
    if not rows:
        return 0, []
    key = next(iter(rows[0]))
    usable = {str(r[key]) for r in rows if finite(r.get(effect)) and finite(r.get(se))}
    flagged = set()
    if "pvalue" in rows[0]:
        flagged |= {str(r[key]) for r in rows if str(r[key]) in usable and not finite(r.get("pvalue"))}
    audit = run / "04_results/fdr_audit.csv"
    if audit.is_file():
        with audit.open(newline="", encoding="utf-8") as fh:
            for r in csv.DictReader(fh):
                reason = (r.get("eligibility_reason") or "eligible").strip()
                feature = str(r.get("feature_id", ""))
                if reason != "eligible" and feature in usable:
                    flagged.add(feature)
    return len(flagged), sorted(flagged)[:5]


ADDENDUM_REL = "01_download/harmonization_inputs/contrast_lock_addendum.json"


def binding_errors(run: Path, entry: dict) -> list[str]:
    """Regime A: the parent's versioned contrast-lock addendum must bind this exact primary table and digest."""
    aid = entry["assay_id"]
    binding = entry.get("contrast_binding")
    if not isinstance(binding, dict):
        return [f"{aid}: regime A requires contrast_binding (the parent's versioned contrast-lock addendum "
                "binding each contrast to its approved table and SHA-256)"]
    path = run / binding["path"]
    if not path.is_file():
        return [f"{aid}: contrast-lock addendum not found: {binding['path']}"]
    if sha256(path) != binding["sha256"]:
        return [f"{aid}: contrast-lock addendum SHA-256 differs from the harmonization manifest"]
    try:
        bindings = json.loads(path.read_text(encoding="utf-8"))["bindings"]
    except (json.JSONDecodeError, KeyError, TypeError) as exc:
        return [f"{aid}: contrast-lock addendum is not a valid bindings file: {exc}"]
    match = [b for b in bindings if b.get("numerator") == entry["contrast_numerator"]
             and b.get("denominator") == entry["contrast_denominator"] and b.get("role") == "primary"]
    if len(match) != 1:
        return [f"{aid}: the addendum must bind exactly one primary table for "
                f"{entry['contrast_numerator']} vs {entry['contrast_denominator']} (found {len(match)})"]
    bound = match[0]
    if bound.get("table") != entry["primary_table"] or bound.get("sha256") != entry.get("primary_table_sha256"):
        return [f"{aid}: primary_table {entry['primary_table']} is not the table the addendum binds "
                f"({bound.get('table')}, sha256 {str(bound.get('sha256'))[:12]}...); legacy inputs are rejected"]
    return []


def eligibility_errors(run: Path, entry: dict) -> list[str]:
    """Rows marked eligible need finite effect, positive finite SE, finite p and a unique feature ID;
    rows marked ineligible must carry no p-value (inference withheld)."""
    import math

    aid = entry["assay_id"]
    table = run / entry["primary_table"]
    fmt = entry.get("primary_table_format") or infer_format(table) or "csv"
    if fmt not in ("csv", "tsv"):
        return []
    with table.open(newline="", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter="," if fmt == "csv" else "\t"))
    if not rows or "eligible" not in rows[0]:
        return []
    effect, se = entry.get("effect_column", "log2FoldChange"), entry.get("se_column", "lfcSE")
    key = next(iter(rows[0]))

    def num(value):
        try:
            out = float(value)
        except (TypeError, ValueError):
            return None
        return out if math.isfinite(out) else None

    errors, ids, bad_eligible, leaked = [], [r[key] for r in rows], 0, 0
    if len(set(ids)) != len(ids):
        errors.append(f"{aid}: feature IDs repeat in {entry['primary_table']}")
    for r in rows:
        flag = str(r["eligible"]).strip().lower()
        if flag not in ("true", "false"):
            errors.append(f"{aid}: eligible must be True/False, got {r['eligible']!r}")
            break
        if flag == "true":
            s_ = num(r.get(se))
            if num(r.get(effect)) is None or s_ is None or s_ <= 0 or num(r.get("pvalue")) is None:
                bad_eligible += 1
        elif num(r.get("pvalue")) is not None:
            leaked += 1
    if bad_eligible:
        errors.append(f"{aid}: {bad_eligible} eligible rows lack a finite effect, positive SE or p-value")
    if leaked:
        errors.append(f"{aid}: {leaked} ineligible rows still carry a p-value; withheld inference must be empty")
    return errors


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
    if "shared_units" in audit and (sorted(audit["shared_units"]) != sorted(shared)):
        errors.append(f"donor_overlap_audit shared_units {sorted(audit['shared_units'])} differ from the units the "
                      f"parents share {sorted(shared)}")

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
        errors += estimand_errors(manifest)
        for r in runs:
            table = resolve_run(r, project_root) / r["primary_table"]
            if table.is_file():
                try:
                    header = table_header(table, r.get("primary_table_format") or infer_format(table) or "csv")
                except (ValueError, OSError, UnicodeDecodeError) as exc:
                    errors.append(f"{r['assay_id']}: regime A needs a tabular effect table (csv/tsv/parquet): {exc}")
                    continue
                cols = (r.get("effect_column", "log2FoldChange"), r.get("se_column", "lfcSE"))
                absent = [col for col in cols if col not in header]
                for col in absent:
                    errors.append(f"{r['assay_id']}: regime A needs column {col!r} in {r['primary_table']}")
                if absent:
                    continue
                errors += binding_errors(resolve_run(r, project_root), r)
                errors += eligibility_errors(resolve_run(r, project_root), r)
                n_flagged, examples = influence_flagged(resolve_run(r, project_root), r)
                if n_flagged and (r.get("row_eligibility") or {}).get("exclude_influence_flagged") is not True:
                    errors.append(f"{r['assay_id']}: {n_flagged} rows have a finite effect and SE but were flagged "
                                  f"at Gate A (e.g. Cook's outliers: {examples}); declare row_eligibility "
                                  "exclude_influence_flagged true so the meta-analysis drops them")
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
    elif regime == "B3_unpaired":
        not_sc = [r["assay_id"] for r in runs if r["modality"] not in SINGLE_CELL]
        if not_sc:
            errors.append(f"regime B3_unpaired compares single-cell parents only; {not_sc} are not single-cell (use regime C)")
        if not manifest.get("shared_cell_states"):
            errors.append("regime B3_unpaired must declare shared_cell_states: comparisons are restricted to shared cell states")
        if audit.get("cross_layer_cell_correlation") is not False:
            errors.append("regime B3_unpaired must declare cross_layer_cell_correlation false: the layers do not "
                          "measure the same cells, so cell-level correlation is undefined")
        text = json.dumps(manifest).lower().replace("cross_layer_cell_correlation", "")
        for key in FORBIDDEN_CELL_KEYS:
            if key in text:
                errors.append(f"regime B3_unpaired manifest must not declare {key} outputs")
        if missing:
            errors.append(f"cannot audit donor overlap: no samples.csv units for {missing}")
        elif len(shared) != audit["n_shared_units"]:
            errors.append(f"donor_overlap_audit declares {audit['n_shared_units']} shared units; parents share {len(shared)}")
        elif shared and audit["pairing"] == "unpaired":
            errors.append(f"parents share {len(shared)} donors; declare pairing 'partial' or 'matched', not 'unpaired'")
        elif not shared and audit["pairing"] != "unpaired":
            errors.append("parents share no donors; regime B3_unpaired then requires pairing 'unpaired'")
        if audit["cross_layer_donor_correlation"] and not shared:
            errors.append("regime B3_unpaired: donor-level cross-layer correlation needs shared donors")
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
    if audit.get("cross_layer_cell_correlation") and regime not in ("B3", "B3_unpaired"):
        errors.append(f"regime {regime}: cell-level cross-layer correlation is only defined for regime B3 "
                      "(the same cells measured in every layer)")
    return errors


def engine_version(engine: str) -> str | None:
    if engine in R_ENGINES:
        cmd = ["Rscript", "-e", f'cat(as.character(packageVersion("{engine}")))']
        try:
            out = subprocess.run(cmd, capture_output=True, text=True, timeout=60)
        except (OSError, subprocess.TimeoutExpired):
            return None
        return out.stdout.strip() if out.returncode == 0 else None
    if engine in PY_ENGINES:
        from importlib.metadata import PackageNotFoundError, version
        try:
            return version(PY_ENGINES[engine])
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
        errors += duplicate_parent_errors(manifest, project_root, upstream)
        errors += donor_view_errors(manifest, project_root, upstream)
        if manifest["regime"] == "A":
            for entry in manifest["upstream_runs"]:
                run = resolve_run(entry, project_root)
                if (entry.get("row_eligibility") or {}).get("exclude_influence_flagged") and \
                        (run / str(entry.get("primary_table", ""))).is_file():
                    n_flagged, _ = influence_flagged(run, entry)
                    warnings.append(f"{entry['assay_id']}: {n_flagged} influence-flagged rows are excluded "
                                    "from the meta-analysis by row_eligibility")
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

        def upstream(name, units, numerator="treated", denominator="control", extra=None,
                     bound_table="04_results/differential_expression.csv"):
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
            for rel, content in (extra or {}).items():
                (run / rel).parent.mkdir(parents=True, exist_ok=True)
                (run / rel).write_bytes(content)
            (run / ADDENDUM_REL).parent.mkdir(parents=True, exist_ok=True)
            (run / ADDENDUM_REL).write_text(json.dumps({"addendum_version": 2, "bindings": [
                {"contrast": f"{numerator}_vs_{denominator}", "numerator": numerator, "denominator": denominator,
                 "role": "primary", "table": bound_table, "sha256": sha256(run / bound_table)}]}))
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

        ESTIMAND = {"target_population": "adult human donors, whole blood",
                    "numerator_population": "treated samples", "denominator_population": "untreated controls",
                    "feature_id_type": "Ensembl gene", "effect_scale": "log2 fold change"}

        def entry(run, gate, aid, modality="bulk_rnaseq", **over):
            e = {"run_dir": f"runs/{run.name}", "modality": modality, "assay_id": aid,
                 "stage2_gate_file": "05_review/critic_gate_stage2_r1.json",
                 "stage2_bundle_sha256": gate["bundle_sha256"],
                 "primary_table": "04_results/differential_expression.csv",
                 "primary_table_sha256": sha256(run / "04_results/differential_expression.csv"),
                 "contrast_numerator": "treated", "contrast_denominator": "control",
                 "estimand": dict(ESTIMAND),
                 "contrast_binding": {"path": ADDENDUM_REL, "sha256": sha256(run / ADDENDUM_REL)}}
            e.update(over)
            return e

        def integration(name, regime, engine, container, parents, pairing, shared, corr=False, cell_corr=None,
                        **top):
            run = root / "runs" / name
            (run / "04_results").mkdir(parents=True, exist_ok=True)
            (run / "05_review").mkdir(exist_ok=True)
            manifest = {"schema_version": "1.0", "integration_id": name, "question": "Does treatment shift expression?",
                        "regime": regime, "engine": engine, "engine_version": "4.6-0", "container": container,
                        "ncbi_taxon_id": 9606, "upstream_runs": parents,
                        "donor_overlap_audit": {"pairing": pairing, "n_shared_units": shared,
                                                "cross_layer_donor_correlation": corr}, **top}
            if regime == "A" and "estimand" not in top:
                manifest["estimand"] = dict(ESTIMAND)
            manifest = {k: v for k, v in manifest.items() if v is not None}
            if cell_corr is not None:
                manifest["donor_overlap_audit"]["cross_layer_cell_correlation"] = cell_corr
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

        # 8b. Regime A estimand: equal contrast labels are not enough.
        noest, _ = integration("noEstimand", "A", "metafor", "none", [entry(a, ga, "A"), entry(b, gb, "B")],
                               "independent", 0, estimand=None)
        assert any("manifest-level estimand" in e for e in status(noest)["errors"])
        other = dict(ESTIMAND, numerator_population="  Treated   SAMPLES ")      # whitespace/case only: same
        same, _ = integration("estimandCase", "A", "metafor", "none",
                              [entry(a, ga, "A"), entry(b, gb, "B", estimand=other)], "independent", 0)
        assert status(same)["status"] == "PASS", status(same)["errors"]
        subset = dict(ESTIMAND, numerator_population="treated samples, CD61+ subset only")
        mixed, _ = integration("estimandMix", "A", "metafor", "none",
                               [entry(a, ga, "A"), entry(b, gb, "B", estimand=subset)], "independent", 0)
        assert any("estimand differs from the manifest in ['numerator_population']" in e
                   for e in status(mixed)["errors"]), status(mixed)["errors"]
        bare = {k: v for k, v in entry(b, gb, "B").items() if k != "estimand"}
        nopar, _ = integration("estimandParent", "A", "metafor", "none", [entry(a, ga, "A"), bare], "independent", 0)
        assert any("per-parent estimand" in e for e in status(nopar)["errors"])
        # 8c. Rows with a finite effect and SE whose inference was withheld at Gate A (Cook's outliers) must be
        #     excluded explicitly; the parent's fdr_audit.csv flags count too.
        cook, gcook = upstream("cohortCook", ["k1", "k2", "k3", "k4"], extra={
            "04_results/differential_expression.csv":
                b"feature_id,baseMean,log2FoldChange,lfcSE,pvalue,padj\nG1,10,1.5,0.3,0.001,0.01\n"
                b"G2,40,7.3,1.56,,\nG3,25,0.4,0.2,0.04,0.08\n",
            "04_results/fdr_audit.csv":
                b"feature_id,eligibility_reason\nG1,eligible\nG2,cooks_outlier\nG3,cooks_outlier\n"})
        flagged, _ = integration("cooksA", "A", "metafor", "none", [entry(b, gb, "B"), entry(cook, gcook, "K")],
                                 "independent", 0)
        errs = status(flagged)["errors"]
        assert any("K: 2 rows have a finite effect and SE but were flagged" in e for e in errs), errs
        excluded, _ = integration("cooksAok", "A", "metafor", "none",
                                  [entry(b, gb, "B"), entry(cook, gcook, "K",
                                                            row_eligibility={"exclude_influence_flagged": True})],
                                  "independent", 0)
        rep = status(excluded)
        assert rep["status"] == "PASS", rep["errors"]
        assert any("K: 2 influence-flagged rows are excluded" in w for w in rep["warnings"]), rep["warnings"]

        # 8d. Contrast-lock addendum binding: missing, tampered, or pointing at another table -> BLOCK.
        nobind = {k: v for k, v in entry(b, gb, "B").items() if k != "contrast_binding"}
        missing, _ = integration("bindMissing", "A", "metafor", "none", [entry(a, ga, "A"), nobind], "independent", 0)
        assert any("requires contrast_binding" in e for e in status(missing)["errors"])
        tampered, _ = integration("bindSha", "A", "metafor", "none",
                                  [entry(a, ga, "A"), entry(b, gb, "B", contrast_binding={"path": ADDENDUM_REL,
                                                                                         "sha256": "0" * 64})],
                                  "independent", 0)
        assert any("addendum SHA-256 differs" in e for e in status(tampered)["errors"])
        alt, galt = upstream("cohortAlt", ["h1", "h2", "h3", "h4"], extra={
            "04_results/contrasts/contrast_treated_vs_control.csv":
                b"feature_id,baseMean,log2FoldChange,lfcSE,pvalue,padj,eligible,eligibility_reason\n"
                b"G1,10,1.5,0.3,0.001,0.01,True,eligible\nG2,30,6.0,1.4,,,False,all_zero_in_population\n"})
        legacy, _ = integration("bindLegacy", "A", "metafor", "none", [entry(a, ga, "A"), entry(alt, galt, "L")],
                                "independent", 0)
        assert status(legacy)["status"] == "PASS", status(legacy)["errors"]   # addendum binds the legacy table here
        # An addendum that binds the eligibility table rejects the legacy table, and accepts the bound one.
        rebound = alt / ADDENDUM_REL
        table_rel = "04_results/contrasts/contrast_treated_vs_control.csv"
        rebound.write_text(json.dumps({"addendum_version": 2, "bindings": [
            {"numerator": "treated", "denominator": "control", "role": "primary", "table": table_rel,
             "sha256": sha256(alt / table_rel)}]}))
        stale, _ = integration("bindStale", "A", "metafor", "none",
                               [entry(a, ga, "A"), entry(alt, galt, "L")], "independent", 0)
        assert any("legacy inputs are rejected" in e for e in status(stale)["errors"]), status(stale)["errors"]
        good = entry(alt, galt, "L", primary_table=table_rel, primary_table_sha256=sha256(alt / table_rel),
                     contrast_binding={"path": ADDENDUM_REL, "sha256": sha256(rebound)},
                     row_eligibility={"exclude_influence_flagged": True})
        assert not binding_errors(alt, good) and not eligibility_errors(alt, good)
        leak = alt / "04_results/contrasts/leak.csv"
        leak.write_text("feature_id,log2FoldChange,lfcSE,pvalue,eligible\nG1,1,0.3,0.01,True\nG2,5,1,0.02,False\n"
                        "G3,1,0,0.01,True\nG3,1,0.2,0.01,True\n")
        errs = eligibility_errors(alt, dict(good, primary_table="04_results/contrasts/leak.csv"))
        assert any("1 ineligible rows still carry a p-value" in e for e in errs), errs
        assert any("1 eligible rows lack" in e for e in errs) and any("feature IDs repeat" in e for e in errs), errs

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

        # 13. (Parent A was invalidated by case 9; the cases below use cohortB.)
        #     Container-backed parents: scRNA pseudobulk results in .h5ad, scATAC results in .h5mu,
        #     proteomics in .parquet. Each is hashed into its Gate A bundle and checked by signature bytes.
        from validate_design import _HDF5
        h5 = _HDF5 + b"\0" * 64
        parquet = b"PAR1" + b"\0" * 16 + b"PAR1"
        rna, grna = upstream("scRNA", ["r1", "r2", "r3", "r4"], extra={"04_results/pseudobulk_de.h5ad": h5})
        atac, gatac = upstream("scATAC", ["t1", "t2", "t3", "t4"], extra={"04_results/da_peaks.h5mu": h5})
        atac2, gatac2 = upstream("scATACshared", ["r1", "r2", "x3", "x4"], extra={"04_results/da_peaks.h5mu": h5})
        pqr, gpq = upstream("protPQ", ["p1", "p2", "p3", "p4"], extra={"04_results/de.parquet": parquet},
                            bound_table="04_results/de.parquet")
        fake, gfake = upstream("fakeH5", ["f1", "f2", "f3", "f4"], extra={"04_results/de.h5ad": b"gene,c1\nG1,1\n"})

        def table(run, gate, aid, rel, modality):
            return entry(run, gate, aid, modality=modality, primary_table=rel, primary_table_sha256=sha256(run / rel))

        sc_rna = table(rna, grna, "RNA", "04_results/pseudobulk_de.h5ad", "scrna")
        sc_atac = table(atac, gatac, "ATAC", "04_results/da_peaks.h5mu", "scatac")
        states = {"shared_cell_states": ["CD4 T", "CD14 monocyte", "B cell"]}

        # 14. Regime B3_unpaired: shared cell states only, different cells and donors.
        b3u, _ = integration("labelTransfer", "B3_unpaired", "Seurat", "SeuratObject", [sc_rna, sc_atac],
                             "unpaired", 0, cell_corr=False, **states)
        rep = status(b3u)
        assert rep["status"] == "PASS", rep["errors"]
        assert {u["primary_table_format"] for u in rep["upstream"]} == {"h5ad", "h5mu"}, rep["upstream"]

        def b3u_errors(name, parents=(sc_rna, sc_atac), pairing="unpaired", shared=0, corr=False,
                       cell_corr=False, **top):
            run, _ = integration(name, "B3_unpaired", "Seurat", "SeuratObject", list(parents), pairing, shared,
                                 corr=corr, cell_corr=cell_corr, **{**states, **top})
            return status(run)["errors"]

        assert any("cross_layer_cell_correlation false" in e for e in b3u_errors("b3uCell", cell_corr=True))
        assert any("cross_layer_cell_correlation false" in e for e in b3u_errors("b3uNoFlag", cell_corr=None))
        assert any("cell_level_correlation outputs" in e
                   for e in b3u_errors("b3uKey", notes=["write cell_level_correlation.csv per state"]))
        no_states, _ = integration("b3uNoStates", "B3_unpaired", "Seurat", "SeuratObject", [sc_rna, sc_atac],
                                   "unpaired", 0, cell_corr=False)
        assert any("shared_cell_states" in e for e in status(no_states)["errors"])
        assert any("not single-cell" in e for e in b3u_errors("b3uBulk", parents=(sc_rna, entry(b, gb, "BULK"))))
        assert any("requires engine" in e for e in status(integration(
            "b3uEngine", "B3_unpaired", "MOFA2", "SeuratObject", [sc_rna, sc_atac], "unpaired", 0,
            cell_corr=False, **states)[0])["errors"])
        assert any("donor-level cross-layer correlation needs shared donors" in e
                   for e in b3u_errors("b3uDonorCorr", corr=True))
        # Two donors in common: pairing must say so, and the declared overlap must match the recomputed one.
        shared_atac = table(atac2, gatac2, "ATAC2", "04_results/da_peaks.h5mu", "scatac")
        assert any("declare pairing 'partial'" in e
                   for e in b3u_errors("b3uShared", parents=(sc_rna, shared_atac), shared=2))
        assert any("parents share 2" in e for e in b3u_errors("b3uSharedBad", parents=(sc_rna, shared_atac),
                                                               pairing="partial", shared=0))
        assert not b3u_errors("b3uPartial", parents=(sc_rna, shared_atac), pairing="partial", shared=2, corr=True)

        # 15. Cell-level correlation is only defined for paired cells (regime B3); regime C cannot claim it.
        cc, _ = integration("sideCcell", "C", "none", "none", [entry(b, gb, "B"), sc_atac], "unpaired", 0,
                            cell_corr=True)
        assert any("only defined for regime B3" in e for e in status(cc)["errors"])

        # 16. Container checks on primary tables: a renamed CSV is refused; regime A needs a tabular table.
        fake_rows = [entry(b, gb, "B"), table(fake, gfake, "FAKE", "04_results/de.h5ad", "scrna")]
        assert any("not an HDF5 container" in e
                   for e in status(integration("fakeC", "C", "none", "none", fake_rows, "unpaired", 0)[0])["errors"])
        meta_h5, _ = integration("metaH5", "A", "metafor", "none", [entry(b, gb, "B"), sc_rna], "independent", 0)
        assert any("tabular effect table" in e for e in status(meta_h5)["errors"])
        side_pq, _ = integration("sidePQ", "C", "none", "none",
                                 [entry(b, gb, "B"), table(pqr, gpq, "PQ", "04_results/de.parquet", "proteomics")],
                                 "unpaired", 0)
        assert status(side_pq)["status"] == "PASS", status(side_pq)["errors"]
        # 17. Regime A reads effect/SE column names from a real parquet table (pyarrow, not signature bytes only).
        import io

        import pyarrow as pa
        import pyarrow.parquet as pq

        def parquet_bytes(columns):
            buffer = io.BytesIO()
            pq.write_table(pa.table({name: values for name, values in columns.items()}), buffer)
            return buffer.getvalue()

        good_pq = parquet_bytes({"feature_id": ["G1", "G2"], "log2FoldChange": [1.5, -0.4], "lfcSE": [0.3, 0.2],
                                 "padj": [0.01, 0.4]})
        no_se_pq = parquet_bytes({"feature_id": ["G1"], "log2FoldChange": [1.5], "padj": [0.01]})
        real, greal = upstream("cohortPQ", ["q1", "q2", "q3", "q4"], bound_table="04_results/de.parquet", extra={"04_results/de.parquet": good_pq,
                                                                             "04_results/de_nose.parquet": no_se_pq})
        meta_pq, _ = integration("metaPQ", "A", "metafor", "none",
                                 [entry(b, gb, "B"), table(real, greal, "PQ", "04_results/de.parquet", "bulk_rnaseq")],
                                 "independent", 0)
        rep = status(meta_pq)
        assert rep["status"] == "PASS", rep["errors"]
        assert table_header(real / "04_results/de.parquet", "parquet") == ["feature_id", "log2FoldChange", "lfcSE", "padj"]
        meta_nose, _ = integration("metaPQnoSE", "A", "metafor", "none",
                                   [entry(b, gb, "B"),
                                    table(real, greal, "PQ", "04_results/de_nose.parquet", "bulk_rnaseq")],
                                   "independent", 0)
        assert any("needs column 'lfcSE' in 04_results/de_nose.parquet" in e for e in status(meta_nose)["errors"]), \
            status(meta_nose)["errors"]
        # A signature-only stub (PAR1 bytes, no footer schema) cannot satisfy regime A.
        stub = status(integration("metaStub", "A", "metafor", "none",
                                  [entry(b, gb, "B"), table(pqr, gpq, "PQS", "04_results/de.parquet", "proteomics")],
                                  "independent", 0)[0])["errors"]
        assert any("tabular effect table" in e for e in stub), stub

        mismatch = table(pqr, gpq, "PQ", "04_results/de.parquet", "proteomics")
        mismatch["primary_table_format"] = "h5ad"
        assert any("does not match the file extension" in e for e in status(integration(
            "sideMismatch", "C", "none", "none", [entry(b, gb, "B"), mismatch], "unpaired", 0)[0])["errors"])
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
        from test_anchors import isolated_anchors
        with isolated_anchors():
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
