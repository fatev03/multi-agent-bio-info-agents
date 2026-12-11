#!/usr/bin/env python3
"""Check sample joins, additive categorical designs and numeric QC thresholds."""
from __future__ import annotations

import argparse
import csv
from fractions import Fraction
import hashlib
import json
import math
import os
from pathlib import Path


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
    if len(rows) <= matrix_rank:
        errors.append("The model has no residual degrees of freedom.")
    return {
        "n_samples_counts": len(samples),
        "n_samples_meta": len(ids),
        "biological_n_donors": len({row[donor_col] for row in values}) if donor_col else None,
        "condition_col": condition_col,
        "batch_col": batch_col,
        "donor_col": donor_col,
        "numerator": numerator,
        "denominator": denominator,
        "model_rank": matrix_rank,
        "model_columns": len(contrast),
        "residual_df": len(rows) - matrix_rank,
        "contrast_estimable": estimable,
        "errors": errors,
    }


def check_thresholds(data):
    if not isinstance(data, dict) or not data:
        raise ValueError("QC thresholds must be a nonempty object of named numeric values.")
    for name, value in data.items():
        valid = type(value) in (int, float) and math.isfinite(value) and value >= 0
        if not name.strip() or not valid:
            raise ValueError(f"Invalid QC threshold {name!r}: expected a finite nonnegative number.")


def validate(counts, metadata, sample_col, condition_col, batch_col, thresholds=None,
             donor_col=None, numerator=None, denominator=None):
    kind = "design" if counts or metadata else "thresholds"
    report = {"kind": kind, "contrast_estimable": None, "errors": []}
    try:
        if bool(counts) != bool(metadata) or not (counts or thresholds):
            raise ValueError("Provide both --counts and --meta, or --thresholds-json.")
        if counts:
            report.update(read_design(counts, metadata, sample_col, condition_col, batch_col,
                                      donor_col, numerator, denominator))
        if thresholds:
            check_thresholds(json.loads(thresholds.read_text()))
    except (OSError, ValueError, OverflowError) as error:
        report["errors"].append(str(error))
        if kind == "design":
            report["contrast_estimable"] = False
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
    parser.add_argument("--numerator")
    parser.add_argument("--denominator")
    parser.add_argument("--thresholds-json", type=Path)
    parser.add_argument("--out", type=Path)
    parser.add_argument("--self-test", action="store_true")
    args = parser.parse_args()
    if args.self_test:
        run_self_test()
        return 0
    rc, report = validate(args.counts, args.meta, args.sample_col, args.condition_col,
                          None if args.no_batch else args.batch_col, args.thresholds_json,
                          args.donor_col, args.numerator, args.denominator)
    if args.out:
        directory = args.out.resolve().parent
        report["inputs"] = {
            label: {"path": os.path.relpath(path.resolve(), directory),
                    "sha256": sha256(path)}
            for label, path in (("counts", args.counts), ("metadata", args.meta),
                                ("thresholds", args.thresholds_json))
            if path and path.is_file()
        }
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report, indent=2))
    return rc


if __name__ == "__main__":
    raise SystemExit(main())
