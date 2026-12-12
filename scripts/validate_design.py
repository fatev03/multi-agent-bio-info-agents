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
    return {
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
    parser.add_argument("--out", type=Path)
    parser.add_argument("--self-test", action="store_true")
    args = parser.parse_args()
    if args.self_test:
        run_self_test()
        return 0
    rc, report = validate(args.counts, args.meta, args.sample_col, args.condition_col,
                          None if args.no_batch else args.batch_col, args.thresholds_json,
                          args.donor_col, args.numerator, args.denominator, args.modality,
                          args.unit_col, args.cell_col)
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
