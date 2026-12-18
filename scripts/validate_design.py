#!/usr/bin/env python3
"""Check sample joins, additive categorical designs and numeric QC thresholds.

Bulk modalities (default --modality bulk_rnaseq) fit the design on the count-matrix columns exactly as before.

Single-cell modalities (scrna, citeseq, scatac, multiome) never fit the design on cells. --meta is then a
per-cell obs table (one row per --cell-col value); cells are collapsed to unique biological units
(--unit-col, default the donor column, else the sample column) and rank, contrast estimability and
residual_df are computed on those units only. Condition and adjustment columns must be constant within
each unit. design_gate.json records cell_count and per-unit cell counts next to the unit-level model, so
10,000 cells from two donors still give residual_df from two units, not 9,998.

--counts is optional for single-cell modalities. A CSV header must list exactly the obs cell IDs; a
container (h5ad, h5mu, rds, parquet) is checked by its signature bytes and hashed, not parsed.
"""
from __future__ import annotations

import argparse
import bz2
import csv
from fractions import Fraction
import gzip
import hashlib
import json
import lzma
import math
import os
from pathlib import Path
import re

# Shared by stage_preflight.py and validate_integration.py; keep in step with schemas/matrix_registry.schema.json.
MODALITIES = ("bulk_rnaseq", "scrna", "citeseq", "proteomics", "bulk_atac", "scatac", "multiome", "methylation")
SINGLE_CELL_MODALITIES = frozenset({"scrna", "citeseq", "scatac", "multiome"})
UNIT_LEVELS = ("donor", "cell")
ARTIFACT_FORMATS = ("csv", "tsv", "h5ad", "h5mu", "rds", "parquet")
CONTAINER_FORMATS = frozenset({"h5ad", "h5mu", "rds", "parquet"})
_SUFFIXES = {".csv": "csv", ".tsv": "tsv", ".txt": "tsv", ".h5ad": "h5ad", ".h5mu": "h5mu",
             ".rds": "rds", ".parquet": "parquet", ".pq": "parquet"}
_HDF5 = b"\x89HDF\r\n\x1a\n"
_COMPRESSED = (b"\x1f\x8b", b"BZh", b"\xfd7zXZ")


def infer_format(path) -> str | None:
    """Format from the file name; a trailing .gz/.bz2/.xz on csv/tsv is allowed."""
    suffixes = [s.lower() for s in Path(path).suffixes]
    if suffixes and suffixes[-1] in (".gz", ".bz2", ".xz"):
        suffixes = suffixes[:-1]
        if suffixes and _SUFFIXES.get(suffixes[-1]) not in ("csv", "tsv"):
            return None
    return _SUFFIXES.get(suffixes[-1]) if suffixes else None


def format_problem(path, declared: str | None = None) -> str | None:
    """Return why `path` is not a readable artifact of its declared/inferred format, or None.

    Containers are checked by signature bytes only (HDF5 for h5ad/h5mu, PAR1 header and footer for
    parquet, a compressed or XDR/ASCII serialisation header for rds), so a renamed CSV cannot pose as one.
    """
    path = Path(path)
    inferred = infer_format(path)
    fmt = declared or inferred
    if fmt not in ARTIFACT_FORMATS:
        return f"{path.name}: unsupported artifact format {fmt!r} (expected one of {', '.join(ARTIFACT_FORMATS)})"
    if declared and inferred and declared != inferred:
        return f"{path.name}: declared format {declared!r} does not match the file extension ({inferred!r})"
    if not path.is_file():
        return f"{path.name}: file not found"
    with path.open("rb") as stream:
        head = stream.read(8)
        if fmt == "parquet":
            stream.seek(0, os.SEEK_END)
            size = stream.tell()
            stream.seek(max(size - 4, 0))
            tail = stream.read(4)
    if fmt in ("h5ad", "h5mu") and head != _HDF5:
        return f"{path.name}: not an HDF5 container (required for {fmt})"
    if fmt == "parquet" and (head[:4] != b"PAR1" or tail != b"PAR1" or size < 12):
        return f"{path.name}: not a parquet file (missing PAR1 magic)"
    if fmt == "rds" and not (head.startswith(_COMPRESSED) or head[:2] in (b"X\n", b"A\n", b"B\n")):
        return f"{path.name}: not an R serialisation (rds) file"
    if fmt in ("csv", "tsv") and (head == _HDF5 or head[:4] == b"PAR1"):
        return f"{path.name}: binary container saved with a {fmt} extension"
    return None


def rank(rows):
    """Exact row rank for the small integer matrices used in bulk designs."""
    basis = {}
    for row in rows:
        values = list(map(Fraction, row))
        for pivot, vector in sorted(basis.items()):
            if values[pivot]:
                weight = values[pivot]
                values = [value - weight * entry for value, entry in zip(values, vector)]
        pivot = next((index for index, value in enumerate(values) if value), None)
        if pivot is not None:
            basis[pivot] = [value / values[pivot] for value in values]
    return len(basis)


def sha256(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def unique_ids(ids, source):
    if not ids or any(not item for item in ids):
        raise ValueError(f"{source} must contain nonblank sample IDs.")
    if len(set(ids)) != len(ids):
        raise ValueError(f"Invalid sample join: duplicate sample IDs in {source}.")


# Sequencing lane encoded in a library name: Illumina "_L001_" fields or "Lane2"/"lane_2" labels.
_LANE = re.compile(r"(?:^|[^A-Za-z0-9])(?:L(\d{3})|lane[ _-]?(\d{1,2}))(?=$|[^A-Za-z0-9])", re.IGNORECASE)
LANE_SOURCES = ("lane", "source_column")


def lane_token(text):
    """The single lane named in a library or column name (normalized to an integer string), else None."""
    found = {str(int(first or second)) for first, second in _LANE.findall(text or "")}
    return found.pop() if len(found) == 1 else None


def lane_audit(rows, values, sample_col, condition_col, covariates, batch_col, numerator, denominator):
    """Find sequencing lanes in the metadata or library names and test them against the contrast.

    An explicit ``lane`` column wins, then lane tokens in ``source_column`` (the deposited matrix column),
    then the sample ID. A lane that is not the declared batch is added to the design: if the contrast is
    then not estimable, the lane is aliased with it and the design is blocked; otherwise it is a warning.
    """
    def lane_of(row):
        explicit = (row.get("lane") or "").strip()
        if explicit and explicit.lower() not in MISSING:
            return explicit
        for key in ("source_column", sample_col):
            token = lane_token(row.get(key) or "")
            if token:
                return token
        return None

    lanes = [lane_of(row) for row in rows]
    detected = sorted({lane for lane in lanes if lane})
    audit = {"lanes_detected": detected, "samples_with_lane": sum(lane is not None for lane in lanes),
             "samples": len(lanes), "declared_as_batch": False, "aliased_with_contrast": None}
    errors, warnings = [], []
    if len(detected) < 2:
        return audit, errors, warnings
    if any(lane is None for lane in lanes):
        warnings.append(f"Sequencing lanes {detected} were found for only {audit['samples_with_lane']} of "
                        f"{len(lanes)} samples; record the lane of every library to test aliasing.")
        return audit, errors, warnings
    if batch_col:
        batches = [value[batch_col] for value in values]
        if len(set(zip(batches, lanes))) == len(set(batches)) == len(set(lanes)):
            audit["declared_as_batch"] = True
            return audit, errors, warnings
    fit = fit_design([{**value, "__lane__": lane} for value, lane in zip(values, lanes)],
                     condition_col, [*covariates, "__lane__"], numerator, denominator)
    audit["aliased_with_contrast"] = not fit["contrast_estimable"]
    by_lane = {lane: sorted({value[condition_col] for value, own in zip(values, lanes) if own == lane})
               for lane in detected}
    audit["conditions_by_lane"] = by_lane
    if audit["aliased_with_contrast"]:
        errors.append(f"Undeclared sequencing lane is aliased with the contrast {fit['numerator']} vs "
                      f"{fit['denominator']} (conditions by lane: {by_lane}). Lane and condition cannot be "
                      "separated; declaring lane as batch makes the contrast non-estimable.")
    else:
        warnings.append(f"Sequencing lanes {detected} are not declared as batch; the contrast stays estimable "
                        "with lane in the model. Declare it as batch or justify omitting it.")
    return audit, errors, warnings


def contrast_filter_mask(counts, conditions, min_count, min_samples, numerator, denominator):
    """Count filter for a fitted contrast: the overall rule plus the same rule within the compared groups.

    ``counts`` is a features x samples DataFrame and ``conditions`` gives each column's condition. When the
    model keeps groups outside the contrast, a feature expressed only there would otherwise reach the
    contrast with zero counts on both sides and still receive a finite log fold change. Within the two
    compared groups the minimum is capped at their sample count. Returns (mask, summary).
    """
    conditions = list(conditions)
    if len(conditions) != counts.shape[1]:
        raise ValueError("One condition per count column is required for the contrast filter.")
    expressed = counts.ge(min_count)
    overall = expressed.sum(axis=1).ge(min_samples)
    compared = [column for column, condition in zip(counts.columns, conditions)
                if condition in (numerator, denominator)]
    if not compared:
        raise ValueError("No count columns belong to the compared contrast groups.")
    needed = min(min_samples, len(compared))
    within = expressed[compared].sum(axis=1).ge(needed)
    mask = overall & within
    summary = {"rule": f">= {min_count} counts in >= {min_samples} samples overall and in >= {needed} of the "
                       f"{len(compared)} samples in {numerator} or {denominator}",
               "features": int(len(mask)), "pass_overall": int(overall.sum()),
               "pass_within_contrast": int(within.sum()), "kept": int(mask.sum()),
               "removed_by_contrast_rule": int((overall & ~within).sum()),
               "contrast_samples": len(compared), "all_samples": len(conditions)}
    return mask, summary


def read_design(counts, metadata, sample_col, condition_col, batch_col, donor_col, numerator, denominator):
    with counts.open(encoding="utf-8-sig", newline="") as stream:
        samples = [item.strip() for item in next(csv.reader(stream), [])[1:]]
    unique_ids(samples, "count header")

    covariates = list(dict.fromkeys(column for column in (batch_col, donor_col) if column))
    needed = [sample_col, condition_col, *covariates]
    if len(set(needed)) != len(needed):
        raise ValueError("Sample, condition and adjustment columns must be distinct.")
    with metadata.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream)
        header = reader.fieldnames or []
        if len(set(header)) != len(header) or not set(needed).issubset(header):
            raise ValueError(f"Metadata requires unique headers and columns {needed}.")
        rows = list(reader)
    if any(None in row or any(row[column] is None for column in needed) for row in rows):
        raise ValueError("Malformed metadata row.")
    values = [{column: row[column].strip() for column in needed} for row in rows]
    ids = [row[sample_col] for row in values]
    unique_ids(ids, "metadata")
    only_counts = sorted(set(samples) - set(ids))
    only_meta = sorted(set(ids) - set(samples))
    if only_counts or only_meta:
        raise ValueError(f"Invalid sample join: counts only={only_counts}, metadata only={only_meta}.")
    missing = {"", "na", "n/a", "nan", "none", "null"}
    if any(row[column].lower() in missing for row in values for column in needed[1:]):
        raise ValueError("Condition and requested adjustment columns must have complete values.")

    fit = fit_design(values, condition_col, covariates, numerator, denominator)
    lanes, lane_errors, lane_warnings = lane_audit(rows, values, sample_col, condition_col, covariates,
                                                   batch_col, fit["numerator"], fit["denominator"])
    fit["errors"] = [*fit["errors"], *lane_errors]
    return {
        "lane_audit": lanes,
        "warnings": lane_warnings,
        "n_samples_counts": len(samples),
        "n_samples_meta": len(ids),
        "biological_n_donors": len({row[donor_col] for row in values}) if donor_col else None,
        "condition_col": condition_col,
        "batch_col": batch_col,
        "donor_col": donor_col,
        **fit,
    }


def fit_design(values, condition_col, covariates, numerator, denominator):
    """Additive treatment-coded design on one row per independent unit; rank and residual_df are exact."""
    levels = sorted({row[condition_col] for row in values})
    if len(levels) < 2:
        raise ValueError("A contrast requires at least two observed conditions.")
    if numerator is None and denominator is None and len(levels) == 2:
        denominator, numerator = levels
    if not numerator or not denominator or numerator == denominator or not {numerator, denominator}.issubset(levels):
        raise ValueError("Specify two distinct observed levels using --numerator and --denominator.")
    terms = [condition_col, *covariates]
    references = {term: sorted({row[term] for row in values})[0] for term in terms}
    references[condition_col] = denominator
    columns = [
        (term, level)
        for term in terms
        for level in sorted({row[term] for row in values} - {references[term]})
    ]
    matrix = [[1, *(int(row[term] == level) for term, level in columns)] for row in values]
    contrast = [0, *(int(term == condition_col and level == numerator) for term, level in columns)]
    matrix_rank = rank(matrix)
    estimable = rank([*matrix, contrast]) == matrix_rank
    errors = []
    if not estimable:
        errors.append("The requested contrast is not estimable in the specified design.")
    elif matrix_rank < len(contrast):
        errors.append("The contrast is estimable, but the specified model is rank deficient. Reparameterize and revalidate it.")
    if len(values) <= matrix_rank:
        errors.append("The model has no residual degrees of freedom.")
    return {
        "numerator": numerator,
        "denominator": denominator,
        "model_rank": matrix_rank,
        "model_columns": len(contrast),
        "residual_df": len(values) - matrix_rank,
        "contrast_estimable": estimable,
        "errors": errors,
    }


MISSING = {"", "na", "n/a", "nan", "none", "null"}


def read_single_cell_design(obs, counts, modality, cell_col, unit_col, condition_col, batch_col, donor_col,
                            numerator, denominator):
    """Collapse a per-cell obs table to biological units and fit the design on the units only."""
    covariates = list(dict.fromkeys(c for c in (batch_col, donor_col) if c and c != unit_col))
    needed = [cell_col, unit_col, condition_col, *covariates]
    if len(set(needed)) != len(needed):
        raise ValueError("Cell, unit, condition and adjustment columns must be distinct.")
    with obs.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream)
        header = reader.fieldnames or []
        if len(set(header)) != len(header) or not set(needed).issubset(header):
            raise ValueError(f"Single-cell obs table requires unique headers and columns {needed}.")
        rows = list(reader)
    if any(None in row or any(row[c] is None for c in needed) for row in rows):
        raise ValueError("Malformed obs row.")
    cells = [{c: row[c].strip() for c in needed} for row in rows]
    unique_ids([cell[cell_col] for cell in cells], "obs cell IDs")
    if any(cell[c].lower() in MISSING for cell in cells for c in needed[1:]):
        raise ValueError("Unit, condition and requested adjustment columns must have complete values for every cell.")

    counts_info = None
    if counts:
        problem = format_problem(counts)
        if problem:
            raise ValueError(f"counts: {problem}")
        fmt = infer_format(counts)
        counts_info = {"format": fmt}
        if fmt in ("csv", "tsv"):
            opener = {".gz": gzip.open, ".bz2": bz2.open, ".xz": lzma.open}.get(counts.suffix.lower(), open)
            with opener(counts, "rt", encoding="utf-8-sig", newline="") as stream:
                header_ids = [i.strip() for i in next(csv.reader(stream, delimiter="," if fmt == "csv" else "\t"), [])[1:]]
            unique_ids(header_ids, "count header")
            ids = {cell[cell_col] for cell in cells}
            only_counts, only_obs = sorted(set(header_ids) - ids), sorted(ids - set(header_ids))
            if only_counts or only_obs:
                raise ValueError(f"Invalid cell join: counts only={only_counts[:5]}, obs only={only_obs[:5]}.")
            counts_info["n_cells"] = len(header_ids)

    units, cells_per_unit = {}, {}
    fixed = [condition_col, *covariates]
    for cell in cells:
        unit = cell[unit_col]
        cells_per_unit[unit] = cells_per_unit.get(unit, 0) + 1
        record = {c: cell[c] for c in fixed}
        if unit in units and units[unit] != record:
            varying = [c for c in fixed if units[unit][c] != record[c]]
            raise ValueError(
                f"Pseudoreplication guard: {varying} vary within unit {unit!r}. The unit must be nested in "
                f"condition; use a sample-level unit (e.g. donor x condition) and add --donor-col for paired designs.")
        units[unit] = record
    values = [units[unit] for unit in sorted(units)]
    fit = fit_design(values, condition_col, covariates, numerator, denominator)
    per_condition = {}
    for record in values:
        per_condition[record[condition_col]] = per_condition.get(record[condition_col], 0) + 1
    return {
        "modality": modality,
        "unit_level": "cell",
        "unit_col": unit_col,
        "cell_col": cell_col,
        "cell_count": len(cells),
        "biological_units": len(values),
        "biological_units_per_condition": dict(sorted(per_condition.items())),
        "cells_per_unit": dict(sorted(cells_per_unit.items())),
        "min_cells_per_unit": min(cells_per_unit.values()),
        "n_samples_counts": counts_info.get("n_cells") if counts_info else None,
        "n_samples_meta": len(values),
        "counts_format": counts_info["format"] if counts_info else None,
        "biological_n_donors": len({cell[donor_col] for cell in cells}) if donor_col else len(values),
        "condition_col": condition_col,
        "batch_col": batch_col,
        "donor_col": donor_col,
        "model_fit_on": "biological_units",
        **fit,
    }


def check_thresholds(data):
    if not isinstance(data, dict) or not data:
        raise ValueError("QC thresholds must be a nonempty object of named numeric values.")
    for name, value in data.items():
        valid = type(value) in (int, float) and math.isfinite(value) and value >= 0
        if not name.strip() or not valid:
            raise ValueError(f"Invalid QC threshold {name!r}: expected a finite nonnegative number.")


# Study design record (01_download/study_design.json). It decides whether any causal wording can be backed:
# scripts/audit_claims.py accepts causal claims only for an "interventional" design frozen in an approved Gate A.
STUDY_DESIGN_SCHEMA = "study_design/1"
DESIGN_CLASSES = ("observational", "correlational", "single_cohort", "quasi_experimental", "interventional")
ASSIGNMENTS = ("randomized", "investigator_assigned")
_GENERIC_TERMS = {"treatment", "treated", "condition", "expression", "gene", "genes", "group", "samples", "this", "that",
                  "these", "they", "it", "which", "effect"}


def study_design_errors(doc, levels=()):
    """Problems in a study design record; levels are the two contrast levels when known."""
    if not isinstance(doc, dict) or doc.get("schema") != STUDY_DESIGN_SCHEMA:
        return [f"study design must be a {STUDY_DESIGN_SCHEMA} object"]
    errors = []
    if doc.get("design_class") not in DESIGN_CLASSES:
        errors.append(f"design_class must be one of {', '.join(DESIGN_CLASSES)}")
    if len(str(doc.get("rationale") or "").strip()) < 20:
        errors.append("rationale must state how the design class was established")
    if doc.get("design_class") != "interventional":
        if doc.get("interventions"):
            errors.append("only an interventional design may list interventions")
        return errors
    if doc.get("assignment") not in ASSIGNMENTS:
        errors.append(f"an interventional design needs assignment: {' or '.join(ASSIGNMENTS)}")
    if not str(doc.get("control") or "").strip():
        errors.append("an interventional design must name its control")
    items = doc.get("interventions")
    if not isinstance(items, list) or not items:
        return errors + ["an interventional design must list its interventions"]
    for item in items:
        names = [item.get("name"), *(item.get("aliases") or [])] if isinstance(item, dict) else [None]
        if not all(isinstance(n, str) and len(n.strip()) >= 3 and n.strip().lower() not in _GENERIC_TERMS for n in names):
            errors.append("each intervention needs a specific name and aliases (3 or more characters, not a generic word)")
        elif levels and item.get("condition_level") not in levels:
            errors.append(f"intervention {item['name']!r}: condition_level must be a level of the contrast {list(levels)}")
    return errors


def validate(counts, metadata, sample_col, condition_col, batch_col, thresholds=None,
             donor_col=None, numerator=None, denominator=None, modality="bulk_rnaseq",
             unit_col=None, cell_col="cell_id"):
    single_cell = modality in SINGLE_CELL_MODALITIES
    kind = "design" if counts or metadata else "thresholds"
    report = {"kind": kind, "contrast_estimable": None, "errors": []}
    try:
        if modality not in MODALITIES:
            raise ValueError(f"Unknown modality {modality!r}; expected one of {', '.join(MODALITIES)}.")
        if single_cell and kind == "design":
            if not metadata:
                raise ValueError(f"Modality {modality} needs --meta: a per-cell obs table.")
            report.update(read_single_cell_design(metadata, counts, modality, cell_col,
                                                  unit_col or donor_col or sample_col, condition_col,
                                                  batch_col, donor_col, numerator, denominator))
        elif bool(counts) != bool(metadata) or not (counts or thresholds):
            raise ValueError("Provide both --counts and --meta, or --thresholds-json.")
        elif counts:
            if modality != "bulk_rnaseq":
                problem = format_problem(counts)
                if problem or infer_format(counts) in CONTAINER_FORMATS:
                    raise ValueError(f"counts: {problem or 'bulk designs read sample IDs from a csv/tsv header'}")
            report.update(read_design(counts, metadata, sample_col, condition_col, batch_col,
                                      donor_col, numerator, denominator))
            if modality != "bulk_rnaseq" or unit_col:
                report.update(modality=modality, unit_level="donor")
            if unit_col:
                with metadata.open(encoding="utf-8-sig", newline="") as stream:
                    meta_rows = list(csv.DictReader(stream))
                if not meta_rows or unit_col not in meta_rows[0]:
                    raise ValueError(f"--unit-col {unit_col!r} is not a metadata column.")
                report.update(unit_col=unit_col, biological_units=len({r[unit_col].strip() for r in meta_rows}))
        if thresholds:
            check_thresholds(json.loads(thresholds.read_text()))
    except (OSError, ValueError, OverflowError, UnicodeDecodeError) as error:
        report["errors"].append(str(error))
        if kind == "design":
            report["contrast_estimable"] = False
            if single_cell:
                report.update(modality=modality, unit_level="cell", model_fit_on="biological_units")
    report.update(tier="A", verified=True, status="BLOCK" if report["errors"] else "PASS")
    return (1 if report["errors"] else 0), report


def run_self_test():
    from tempfile import TemporaryDirectory

    with TemporaryDirectory() as folder:
        root = Path(folder)
        counts, meta, thresholds = (root / name for name in ("counts.csv", "meta.csv", "thresholds.json"))
        counts.write_text("gene,S1,S2,S3,S4\nG1,10,12,50,55\n")
        cases = [
            ("A,B1;B,B1;A,B2;B,B2", None, None, 0),
            ("A,B1;A,B1;B,B2;B,B2", None, None, 1),
            ("A,B1;B,B1;C,B2;C,B2", "C", "A", 1),
            ("A,B1;A,B1;A,B2;A,B2", None, None, 1),
        ]
        for labels, numerator, denominator, expected in cases:
            meta.write_text("sample_id,condition,batch\n" + "".join(
                f"S{index},{value}\n" for index, value in enumerate(labels.split(";"), 1)))
            actual, result = validate(counts, meta, "sample_id", "condition", "batch",
                                      numerator=numerator, denominator=denominator)
            assert actual == expected, result
        meta.write_text("sample_id,condition\nS1,A\nS2,B\nS3,A\nS4,B\n")
        assert validate(counts, meta, "sample_id", "condition", "batch")[0] == 1
        counts.write_text("gene,S1,S1,S3,S4\nG1,10,12,50,55\n")
        assert validate(counts, meta, "sample_id", "condition", None)[0] == 1
        assert validate(None, None, "sample_id", "condition", None)[0] == 1
        for value in ('{"min_counts": "NA"}', '{"min_counts": -1}', '{"min_counts": true}'):
            thresholds.write_text(value)
            assert validate(None, None, "sample_id", "condition", None, thresholds)[0] == 1

        study = {"schema": STUDY_DESIGN_SCHEMA, "design_class": "observational", "rationale": "Tissue states sampled as found."}
        drug = {**study, "design_class": "interventional", "assignment": "randomized", "control": "vehicle",
                "interventions": [{"name": "dexamethasone", "aliases": ["dex"], "condition_level": "dex"}]}
        assert study_design_errors(study) == [] and study_design_errors(drug, ["dex", "untreated"]) == []
        for bad in ({}, {**study, "design_class": "causal"}, {**study, "rationale": ""}, {**drug, "assignment": None},
                    {**drug, "interventions": []}, {**drug, "interventions": [{"name": "treatment"}]},
                    {**study, "interventions": drug["interventions"]}):
            assert study_design_errors(bad), bad
        assert study_design_errors(drug, ["a", "b"])

        # Sequencing lane tokens in library names: an undeclared lane aliased with the contrast blocks.
        assert lane_token("MCL1-LA_BC2CTUACXX_GATCAG_L001_R1") == "1" and lane_token("Lane2") == "2"
        assert lane_token("lib_lane_03") == "3" and lane_token("MCL1-LA") is None
        assert lane_token("x_L001_L002_R1") is None and lane_token("SL0011") is None
        libs = ["LA_L001", "LB_L001", "LC_L001", "LD_L001", "DG_L002", "DH_L002", "DI_L002", "DJ_L002"]
        groups = ["luminal", "luminal", "luminal_preg", "luminal_preg", "basal", "basal", "basal_preg", "basal_preg"]
        counts.write_text("gene," + ",".join(libs) + "\nG1" + ",9" * len(libs) + "\n")
        meta.write_text("sample_id,condition\n" + "".join(f"{l},{g}\n" for l, g in zip(libs, groups)))
        rc, rep = validate(counts, meta, "sample_id", "condition", None, numerator="luminal", denominator="basal")
        assert rc == 1 and rep["lane_audit"]["aliased_with_contrast"] is True, rep
        assert any("aliased with the contrast luminal vs basal" in e for e in rep["errors"]), rep
        # The same libraries renamed (lane only in the deposited column name) are still caught.
        plain = [l.split("_")[0] for l in libs]
        counts.write_text("gene," + ",".join(plain) + "\nG1" + ",9" * len(libs) + "\n")
        meta.write_text("sample_id,source_column,condition\n" + "".join(
            f"{p_},{l},{g}\n" for p_, l, g in zip(plain, libs, groups)))
        rc, rep = validate(counts, meta, "sample_id", "condition", None, numerator="luminal", denominator="basal")
        assert rc == 1 and rep["lane_audit"]["lanes_detected"] == ["1", "2"], rep
        # Crossed lanes keep the contrast estimable: a warning, not a block.
        crossed = ["luminal", "basal", "luminal_preg", "basal_preg", "luminal", "basal", "luminal_preg", "basal_preg"]
        meta.write_text("sample_id,source_column,condition\n" + "".join(
            f"{p_},{l},{g}\n" for p_, l, g in zip(plain, libs, crossed)))
        rc, rep = validate(counts, meta, "sample_id", "condition", None, numerator="luminal", denominator="basal")
        assert rc == 0 and rep["lane_audit"]["aliased_with_contrast"] is False and rep["warnings"], rep
        # Lane declared as the batch column is modeled, not re-flagged.
        meta.write_text("sample_id,source_column,condition,batch\n" + "".join(
            f"{p_},{l},{g},{l[-1]}\n" for p_, l, g in zip(plain, libs, crossed)))
        rc, rep = validate(counts, meta, "sample_id", "condition", "batch", numerator="luminal", denominator="basal")
        assert rc == 0 and rep["lane_audit"]["declared_as_batch"] and not rep["warnings"], rep
        # No lanes at all: unchanged behaviour and an empty audit.
        counts.write_text("gene,S1,S2,S3,S4\nG1,10,12,50,55\n")
        meta.write_text("sample_id,condition\nS1,A\nS2,B\nS3,A\nS4,B\n")
        rc, rep = validate(counts, meta, "sample_id", "condition", None)
        assert rc == 0 and rep["lane_audit"]["lanes_detected"] == [] and rep["warnings"] == [], rep

        # Contrast-aware count filter: a feature expressed only outside the compared groups is removed.
        import pandas as pd
        frame = pd.DataFrame({"L1": [50, 0, 30], "L2": [40, 0, 0], "B1": [60, 0, 25], "B2": [55, 0, 0],
                              "P1": [5, 90, 0], "P2": [7, 80, 0]}, index=["kept", "off_contrast", "one_side"])
        conds = ["luminal", "luminal", "basal", "basal", "preg", "preg"]
        mask, summary = contrast_filter_mask(frame, conds, 10, 2, "luminal", "basal")
        assert mask.to_dict() == {"kept": True, "off_contrast": False, "one_side": True}, mask
        assert summary["removed_by_contrast_rule"] == 1 and summary["pass_overall"] == 3, summary
        # With only the compared groups in the model the rule equals the plain overall filter.
        two = frame[["L1", "L2", "B1", "B2"]]
        plain_mask = two.ge(10).sum(axis=1).ge(2)
        assert contrast_filter_mask(two, conds[:4], 10, 2, "luminal", "basal")[0].equals(plain_mask)
        # The within-contrast minimum is capped at the number of compared samples.
        assert contrast_filter_mask(frame, conds, 10, 5, "luminal", "basal")[1]["rule"].endswith(
            "in >= 4 of the 4 samples in luminal or basal")

        # Single-cell pseudoreplication guard: the model is fit on donors, never on cells.
        def obs_table(path, donors, cells_per_donor):
            with path.open("w", newline="") as stream:
                writer = csv.writer(stream)
                writer.writerow(["cell_id", "donor", "condition", "batch"])
                for d, (donor, condition) in enumerate(donors):
                    for c in range(cells_per_donor):
                        writer.writerow([f"{donor}_c{c}", donor, condition, "B1"])

        obs = root / "obs.csv"
        obs_table(obs, [("D1", "ctrl"), ("D2", "stim")], 5_000)            # 10,000 cells, n = 2 donors
        rc, rep = validate(None, obs, "sample_id", "condition", None, modality="scrna", unit_col="donor")
        assert rc == 1 and rep["cell_count"] == 10_000 and rep["biological_units"] == 2, rep
        assert rep["residual_df"] == 0 and rep["model_fit_on"] == "biological_units", rep
        assert rep["cells_per_unit"] == {"D1": 5_000, "D2": 5_000}, rep
        assert any("no residual degrees of freedom" in e for e in rep["errors"]), rep
        obs_table(obs, [("D1", "ctrl"), ("D2", "stim"), ("D3", "ctrl"), ("D4", "stim")], 2_500)
        rc, rep = validate(None, obs, "sample_id", "condition", None, modality="citeseq", donor_col="donor")
        assert rc == 0 and rep["residual_df"] == 2 and rep["cell_count"] == 10_000, rep
        assert rep["biological_units_per_condition"] == {"ctrl": 2, "stim": 2} and rep["unit_col"] == "donor", rep
        # A unit that spans conditions (paired donors) must be refused, not silently split into cells.
        obs.write_text("cell_id,donor,condition\nc1,D1,ctrl\nc2,D1,stim\nc3,D2,ctrl\nc4,D2,stim\n")
        rc, rep = validate(None, obs, "sample_id", "condition", None, modality="scatac", unit_col="donor")
        assert rc == 1 and any("Pseudoreplication guard" in e for e in rep["errors"]), rep
        # Paired design done right: sample (donor x condition) units with donor as a fixed block.
        obs.write_text("cell_id,sample,donor,condition\n" + "".join(
            f"{d}{k}_c{c},{d}{k},{d},{k}\n" for d in ("D1", "D2", "D3") for k in ("ctrl", "stim") for c in range(3)))
        rc, rep = validate(None, obs, "sample_id", "condition", None, donor_col="donor", modality="multiome",
                           unit_col="sample")
        assert rc == 0 and rep["biological_units"] == 6 and rep["residual_df"] == 2 and rep["cell_count"] == 18, rep
        # Containers: a real HDF5 signature passes; a renamed CSV and an unknown suffix do not.
        obs_table(obs, [("D1", "ctrl"), ("D2", "stim"), ("D3", "ctrl"), ("D4", "stim")], 3)
        h5mu = root / "cells.h5mu"
        h5mu.write_bytes(_HDF5 + b"\0" * 64)
        rc, rep = validate(h5mu, obs, "sample_id", "condition", None, modality="multiome", unit_col="donor")
        assert rc == 0 and rep["counts_format"] == "h5mu", rep
        fake = root / "cells.h5ad"
        fake.write_text("gene,c1\nG1,1\n")
        assert validate(fake, obs, "sample_id", "condition", None, modality="scrna", unit_col="donor")[0] == 1
        assert format_problem(root / "x.loom") and infer_format("a/counts.csv.gz") == "csv"
        assert infer_format("a/x.h5ad.gz") is None
        pq = root / "t.parquet"
        pq.write_bytes(b"PAR1" + b"\0" * 16 + b"PAR1")
        assert format_problem(pq) is None and format_problem(pq, "h5ad")
        # Cell join against a CSV count header.
        cells_csv = root / "cells.csv"
        cells_csv.write_text("gene," + ",".join(f"D{d}_c{c}" for d in range(1, 5) for c in range(3)) + "\nG1" + ",1" * 12 + "\n")
        assert validate(cells_csv, obs, "sample_id", "condition", None, modality="scrna", unit_col="donor")[0] == 0
        cells_csv.write_text("gene,D1_c0,ghost\nG1,1,1\n")
        assert validate(cells_csv, obs, "sample_id", "condition", None, modality="scrna", unit_col="donor")[0] == 1
        # Bulk path unchanged: no modality keys unless asked for, and a container cannot stand in for counts.
        counts.write_text("gene,S1,S2,S3,S4\nG1,10,12,50,55\n")
        meta.write_text("sample_id,condition,donor\nS1,A,P1\nS2,B,P1\nS3,A,P2\nS4,B,P2\n")
        rc, rep = validate(counts, meta, "sample_id", "condition", None)
        assert rc == 0 and "modality" not in rep and rep["residual_df"] == 2, rep
        rc, rep = validate(counts, meta, "sample_id", "condition", None, modality="proteomics", unit_col="donor")
        assert rc == 0 and rep["unit_level"] == "donor" and rep["biological_units"] == 2, rep
        assert validate(h5mu, meta, "sample_id", "condition", None, modality="proteomics")[0] == 1
        assert validate(counts, meta, "sample_id", "condition", None, modality="rnaseq")[0] == 1
    print("Design and threshold regression checks passed.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--counts", type=Path)
    parser.add_argument("--meta", type=Path)
    parser.add_argument("--sample-col", default="sample_id")
    parser.add_argument("--condition-col", default="condition")
    parser.add_argument("--batch-col", default="batch")
    parser.add_argument("--no-batch", action="store_true", help="Explicitly fit a model without batch.")
    parser.add_argument("--donor-col", help="Include donor as an additive fixed block.")
    parser.add_argument("--modality", default="bulk_rnaseq", choices=MODALITIES,
                        help="Single-cell modalities fit the design on --unit-col units, never on cells.")
    parser.add_argument("--unit-col", help="Biological unit column (default: --donor-col, else --sample-col).")
    parser.add_argument("--cell-col", default="cell_id", help="Cell ID column of a single-cell obs table.")
    parser.add_argument("--numerator")
    parser.add_argument("--denominator")
    parser.add_argument("--thresholds-json", type=Path)
    parser.add_argument("--study-design-json", type=Path,
                        help="study_design/1 record: validated against the contrast and bound into the design gate.")
    parser.add_argument("--out", type=Path)
    parser.add_argument("--self-test", action="store_true")
    args = parser.parse_args()
    if args.self_test:
        from test_anchors import isolated_anchors
        with isolated_anchors():
            run_self_test()
        return 0
    rc, report = validate(args.counts, args.meta, args.sample_col, args.condition_col,
                          None if args.no_batch else args.batch_col, args.thresholds_json,
                          args.donor_col, args.numerator, args.denominator, args.modality,
                          args.unit_col, args.cell_col)
    if args.study_design_json:
        try:
            study = json.loads(args.study_design_json.read_text())
            problems = study_design_errors(study, [v for v in (report.get("numerator"), report.get("denominator")) if v])
        except (OSError, ValueError) as error:
            study, problems = {}, [f"study design is unreadable: {error}"]
        report["study_design"] = {"design_class": study.get("design_class") if isinstance(study, dict) else None}
        if problems:
            report["errors"] += problems
            report["status"], rc = "BLOCK", 1
    if args.out:
        directory = args.out.resolve().parent
        report["inputs"] = {
            label: {"path": os.path.relpath(path.resolve(), directory),
                    "sha256": sha256(path)}
            for label, path in (("counts", args.counts), ("metadata", args.meta),
                                ("thresholds", args.thresholds_json), ("study_design", args.study_design_json))
            if path and path.is_file()
        }
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report, indent=2))
    return rc


if __name__ == "__main__":
    raise SystemExit(main())
