#!/usr/bin/env python3
"""Prepare a public GEO integer-count study or package an approved run."""

import argparse
import csv
from datetime import datetime, timezone
import gzip
import hashlib
import io
import json
import os
from pathlib import Path
import re
import shlex
import shutil
import subprocess
import sys
import tarfile
import tempfile
from urllib.parse import unquote, urlsplit
import warnings

import numpy as np
import pandas as pd

from airway_audit import audit_fdr, digest
from run_critic import verify_gate
from stage_preflight import run_preflight, small_sample_reasons
from validate_design import contrast_filter_mask, validate

import data_forensics as integrity

ROOT = Path(__file__).resolve().parents[1]


def save(path, data):
    path.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")


def load(path):
    return json.loads(path.read_text())


def design_terms(config):
    covariates = [term for term, enabled in (("unit", config["use_donor_block"]),
                                             ("batch", config["adjust_for_batch"])) if enabled]
    return covariates, "~ " + " + ".join([*covariates, "condition"])


def run_check(kind, config, counts, meta, threshold_file, path):
    """Run a Tier A design/threshold check, bind its inputs by SHA-256, and fail loudly."""
    covariates, _ = design_terms(config)
    rc, check = validate(counts, meta, "sample_id", "condition", "batch" if "batch" in covariates else None,
                         threshold_file, donor_col="unit" if "unit" in covariates else None,
                         numerator=config["contrast"]["numerator"], denominator=config["contrast"]["denominator"])
    check["inputs"] = {
        label: {"path": os.path.relpath(source, path.parent), "sha256": digest(source)}
        for label, source in (("counts", counts), ("metadata", meta), ("thresholds", threshold_file))
        if source is not None
    }
    save(path, check)
    for warning in check.get("warnings", []):
        print(f"{kind} gate warning: {warning}")
    if rc:
        raise ValueError(f"{kind} gate blocked the analysis: {check['errors']}")
    return check


def expression_filter(counts, rows, config, thresholds):
    """Approved count rule applied overall and within the two compared groups (validate_design)."""
    conditions = {row["sample_id"]: row["condition"] for row in rows}
    return contrast_filter_mask(counts, [conditions[column] for column in counts.columns],
                                thresholds["min_count"], thresholds["min_samples"],
                                config["contrast"]["numerator"], config["contrast"]["denominator"])


def preflight(run, stage):
    """Same deterministic check the next agent runs before it starts (scripts/stage_preflight.py)."""
    report = run_preflight(run, stage, fixture=False)
    out = run / ".preflight" / f"{stage}.json"
    out.parent.mkdir(exist_ok=True)
    save(out, report)
    for warning in report["warnings"]:
        print(f"preflight {stage} warning: {warning}")
    if report["errors"]:
        raise ValueError(f"{stage} preflight blocked: {report['errors']}")
    print(f"preflight {stage}: PASS")


def registry(run, archive, config, filtered):
    matrices = [
        {"path": f"01_download/{archive}", "scale": "deposited raw integer counts",
         "feature_annotation_columns": config["file"].get("annotation_columns", []),
         "permitted_use": ["source provenance", "exact sample subset reconstruction"]},
        {"path": "01_download/raw_selected_counts.csv", "scale": "raw integer counts", "permitted_use": ["QC", "count filtering"]},
    ]
    if filtered:
        uses = ["PyDESeq2 model"]
        if config.get("deep_qc"):
            uses.append("edgeR TMM quasi-likelihood sensitivity model")
        matrices.append({"path": "02_qc_and_prep/counts_qced.csv", "scale": "filtered raw integer counts",
                         "permitted_use": uses})
    save(run / "02_qc_and_prep" / "matrix_registry.json",
         {"matrices": matrices, "exploratory_pca_scale": "log2(1 + CPM) calculated in memory"})


RAW_TAR = "raw_tar"
SAFE_NAME = r"[A-Za-z0-9][A-Za-z0-9._-]*"


def validate_raw_tar_config(config):
    """A GEO ``*_RAW.tar`` of per-sample count files: one configured member per matrix column."""
    file = config["file"]
    if not file["name"].endswith(".tar"):
        raise ValueError("A raw_tar source must be the deposited .tar archive")
    if file.get("member_format") not in {"tsv", "csv"}:
        raise ValueError("Set member_format (tsv or csv) for the per-sample files in the raw tar")
    for key in ("feature_column", "count_column"):
        if not isinstance(file.get(key), str) or not file[key].strip():
            raise ValueError(f"A raw_tar source needs file.{key}")
    members = [row.get("member") for row in config["samples"]]
    if any(not isinstance(m, str) or not re.fullmatch(SAFE_NAME, m) for m in members) or len(set(members)) != len(members):
        raise ValueError("Every raw_tar sample row needs a unique, plain member filename")
    if any(not re.fullmatch(r"[a-f0-9]{64}", str(row.get("member_sha256", ""))) for row in config["samples"]):
        raise ValueError("Pin the reviewed SHA-256 of every raw_tar member (member_sha256)")


def read_raw_tar(path, config):
    """Assemble one count matrix from a GEO raw tar, checking every member against the configuration.

    The archive must contain exactly the configured members, each a regular file with a plain name whose
    SHA-256 matches its pinned ``member_sha256``. Every member must share the header, feature order and
    annotation values; counts must be non-negative integers. Counts are copied unchanged into the column
    named by the sample row. Returns (frame indexed by feature ID with annotation columns, provenance rows).
    """
    file = config["file"]
    delimiter = "\t" if file["member_format"] == "tsv" else ","
    feature, count = file["feature_column"], file["count_column"]
    annotations = file.get("annotation_columns", [])
    by_member = {row["member"]: row for row in config["samples"]}
    columns, provenance, features, annotation_values = {}, [], None, None
    with tarfile.open(path, mode="r:") as archive:
        members = archive.getmembers()
        names = [m.name for m in members]
        if len(set(names)) != len(names):
            raise ValueError("The raw tar repeats a member name")
        for member in members:
            if not member.isreg() or not re.fullmatch(SAFE_NAME, member.name):
                raise ValueError(f"Unsafe or non-file raw tar member: {member.name!r}")
        if set(names) != set(by_member):
            raise ValueError("Raw tar members do not match the complete, exact sample crosswalk "
                             f"(unlisted: {sorted(set(names) - set(by_member))}, "
                             f"absent: {sorted(set(by_member) - set(names))})")
        for member in members:
            row = by_member[member.name]
            blob = archive.extractfile(member).read()
            if hashlib.sha256(blob).hexdigest() != row["member_sha256"]:
                raise ValueError(f"{member.name} does not match its configured member_sha256")
            text = (gzip.decompress(blob) if member.name.endswith(".gz") else blob).decode("utf-8-sig")
            table = pd.read_csv(io.StringIO(text), sep=delimiter, dtype=str, keep_default_na=False)
            expected = [feature, *annotations, count]
            if list(table.columns) != expected:
                raise ValueError(f"{member.name}: header {list(table.columns)} differs from {expected}")
            ids = table[feature]
            if not ids.is_unique or ids.str.strip().eq("").any():
                raise ValueError(f"{member.name}: feature IDs must be unique and nonempty")
            if not table[count].str.fullmatch(r"\d+").all():
                raise ValueError(f"{member.name}: counts must be non-negative integers")
            if features is None:
                features, annotation_values = ids.tolist(), table[annotations].reset_index(drop=True)
            elif ids.tolist() != features:
                raise ValueError(f"{member.name}: feature order differs from the first member")
            elif not table[annotations].reset_index(drop=True).equals(annotation_values):
                raise ValueError(f"{member.name}: annotation columns differ from the first member")
            values = table[count].astype("int64").to_numpy()
            columns[row["column"]] = values
            provenance.append({"column": row["column"], "sample_id": row["sample_id"], "geo_id": row["geo_id"],
                               "member": member.name, "member_bytes": len(blob),
                               "member_sha256": row["member_sha256"], "library_total": int(values.sum())})
    order = [row["column"] for row in config["samples"]]
    frame = pd.DataFrame({column: columns[column] for column in order},
                         index=pd.Index(features, name=feature))
    for name in reversed(annotations):
        frame.insert(0, name, annotation_values[name].to_numpy())
    return frame, sorted(provenance, key=lambda item: order.index(item["column"]))


def check_member_sizes(provenance, filelist):
    """Every raw tar member must appear in GEO's filelist.txt with its exact byte count."""
    if filelist is None:
        raise ValueError("Raw tar intake requires GEO's filelist.txt to verify member sizes")
    listed = {row[1]: int(row[3]) for row in csv.reader(filelist.splitlines(), delimiter="\t")
              if len(row) >= 4 and row[0] == "File" and row[3].isdigit()}
    for item in provenance:
        if listed.get(item["member"]) != item["member_bytes"]:
            raise ValueError(f"{item['member']}: {item['member_bytes']} bytes, GEO filelist lists "
                             f"{listed.get(item['member'])}")
        item["filelist_bytes"] = listed[item["member"]]
    return provenance


def validate_config(config):
    accession, file, rows = (config[key] for key in ("accession", "file", "samples"))
    if not re.fullmatch(r"GSE[1-9]\d*", accession):
        raise ValueError("Provide a GEO series accession")
    if not re.fullmatch(r"[a-zA-Z0-9._-]+", file["name"]) or file["name"] in {".", ".."}:
        raise ValueError("Invalid GEO archive filename")
    if not re.fullmatch(r"[a-f0-9]{64}", file["sha256"]) or file["format"] not in {"tsv", "csv", RAW_TAR}:
        raise ValueError("Set the reviewed local SHA-256 and choose a CSV or TSV count table or a GEO raw tar")
    if file["format"] == RAW_TAR:
        validate_raw_tar_config(config)
    if not isinstance(config["question"], str) or not config["question"].strip():
        raise ValueError("State the scientific question")
    taxon = config.get("ncbi_taxon_id")
    if taxon is not None and (type(taxon) is not int or taxon < 1):
        raise ValueError("ncbi_taxon_id must be a positive integer NCBI Taxonomy ID (e.g. 9606, 10090)")
    for key in ("use_donor_block", "adjust_for_batch"):
        if type(config[key]) is not bool:
            raise ValueError(f"{key} must be a boolean")
    for key in ("min_count", "min_samples"):
        value = config["filter"][key]
        if type(value) is not int or value < 1:
            raise ValueError(f"{key} must be a positive integer")
    for field in ("column", "sample_id", "geo_id"):
        values = [row[field] for row in rows]
        if (any(not isinstance(value, str) or not value.strip() for value in values)
                or len(values) != len(set(values))):
            raise ValueError(f"Every matrix column needs a unique {field}")
    if any(not re.fullmatch(r"GSM\d+", row["geo_id"]) for row in rows):
        raise ValueError("All listed GEO samples must have GSM accessions")
    for row in rows:
        if type(row["include"]) is not bool or not row["reason"].strip():
            raise ValueError("Every sample needs an explicit inclusion decision and reason")

    selected = [row for row in rows if row["include"]]
    required = ("condition", "unit", "batch") if config["adjust_for_batch"] else ("condition", "unit")
    if any(not isinstance(row.get(key), str) or not row[key].strip() for row in selected for key in required):
        raise ValueError(f"Included rows require {', '.join(required)}")
    pairs = {(row["condition"], row["unit"]) for row in selected}
    if len(pairs) != len(selected):
        raise ValueError("Combine repeated technical libraries within each biological unit and condition first")
    if not config["use_donor_block"] and len({row["unit"] for row in selected}) != len(selected):
        raise ValueError("Repeated biological units require donor blocking")
    numerator, denominator = (config["contrast"][key] for key in ("numerator", "denominator"))
    if numerator == denominator or any(sum(group == condition for group, _ in pairs) < 2
                                       for condition in (numerator, denominator)):
        raise ValueError("Each side of the contrast requires two or more biological units")
    if config["filter"]["min_samples"] > len(selected):
        raise ValueError("The minimum number of expressing samples exceeds the cohort size")
    return selected


def scout_url(config, receipt):
    index = load(receipt / "scout_index.json")
    accession = config["accession"]
    if index.get("accession") != accession or index.get("status") != "METADATA_ONLY":
        raise ValueError("The ClawBio receipt does not match the configured GEO series")
    sections = {}
    for key in ("files", "samples"):
        result = load(receipt / key / "result.json")
        if result.get("ok") is not True or result.get("summary", {}).get("accession") != accession:
            raise ValueError(f"The GEO {key} lookup failed or belongs to a different study")
        sections[key] = result["data"]["sections"][key]
    titles = dict(line.split("\t", 1) for line in sections["samples"].splitlines() if "\t" in line)
    for row in config["samples"]:
        if row["geo_id"] not in titles:
            raise ValueError(f"{row['geo_id']} is absent from the GEO sample inventory")
        if row.get("geo_title") and row["geo_title"] != titles[row["geo_id"]]:
            raise ValueError(f"Title mismatch in GEO metadata for {row['geo_id']}")
    filename = config["file"]["name"]
    matches = set()
    for line in sections["files"].splitlines():
        url = line.strip()
        parts = urlsplit(url)
        if (parts.scheme == "https" and parts.netloc == "ftp.ncbi.nlm.nih.gov"
                and re.fullmatch(rf"/geo/series/GSE\d*nnn/{accession}/suppl/{re.escape(filename)}",
                                 unquote(parts.path))):
            matches.add(url)
    if len(matches) != 1:
        raise ValueError(f"Expected one official inventoried supplementary URL for {filename}")
    return matches.pop()


def read_counts(path, config):
    file = config["file"]
    if file["format"] == RAW_TAR:
        frame, _ = read_raw_tar(path, config)
        return frame.drop(columns=file.get("annotation_columns", [])).rename_axis("feature_id")
    delimiter = "\t" if file["format"] == "tsv" else ","
    compressed = file["name"].endswith(".gz")
    with (gzip.open if compressed else open)(path, "rt", encoding="utf-8-sig", newline="") as stream:
        header = next(csv.reader(stream, delimiter=delimiter))
    expected = [file["feature_column"], *file.get("annotation_columns", []),
                *(row["column"] for row in config["samples"])]
    if len(header) != len(expected) or len(set(header)) != len(header) or set(header) != set(expected):
        raise ValueError("Raw matrix header does not match the complete, exact sample crosswalk")
    data = pd.read_csv(path, sep=delimiter, compression="gzip" if compressed else None,
                       dtype={file["feature_column"]: str}, keep_default_na=False).set_index(file["feature_column"])
    data = data.drop(columns=file.get("annotation_columns", []))
    if not data.index.is_unique or (data.index.str.strip() == "").any():
        raise ValueError("Feature IDs must be unique and nonempty")
    if not all(pd.api.types.is_integer_dtype(dtype) for dtype in data.dtypes) or data.lt(0).any().any():
        raise ValueError("Expected a complete matrix of nonnegative integer counts")
    return data.rename_axis("feature_id")


def subset(frame, rows):
    return frame.loc[:, [row["column"] for row in rows]].set_axis(
        [row["sample_id"] for row in rows], axis=1
    )


def verify_source_size(url, archive, filename, intake, headers_file=None, filelist_file=None):
    filelist_url = url.rsplit("/", 1)[0] + "/filelist.txt"
    curl = ["curl", "-fLsS", "--proto", "=https", "--proto-redir", "=https", "--max-time", "25"]
    headers = (headers_file.read_text() if headers_file else
               subprocess.check_output(curl + ["-I", url], text=True))
    responses = re.split(r"\r?\n\r?\n", headers.strip())
    response = next((block for block in reversed(responses) if block.startswith("HTTP/")), "")
    match = re.search(r"^Content-Length:\s*(\d+)\s*$", response, re.MULTILINE | re.IGNORECASE)
    if not re.match(r"HTTP/\S+ 200(?: |$)", response) or not match:
        raise ValueError("The official GEO response does not provide a successful Content-Length check")
    length = int(match.group(1))
    if length != archive.stat().st_size:
        raise ValueError("The archive byte count differs from the official GEO Content-Length")
    (intake / "source_headers.txt").write_text(response + "\n")
    if filelist_file:
        filelist = filelist_file.read_text()
    else:
        checked = subprocess.run(curl + [filelist_url], capture_output=True, text=True)
        if checked.returncode not in (0, 22):
            raise RuntimeError(f"GEO filelist request failed: {checked.stderr.strip()}")
        filelist = checked.stdout if checked.returncode == 0 else None
    sizes = {int(row[3]) for row in csv.reader((filelist or "").splitlines(), delimiter="\t")
             if len(row) >= 4 and row[1] == filename and row[3].isdigit()}
    if sizes and sizes != {length}:
        raise ValueError("GEO filelist size differs from the archive and Content-Length")
    if filelist is not None:
        (intake / "source_filelist.txt").write_text(filelist)
    return {
        "official_content_length": length, "filelist_url": filelist_url,
        "filelist_status": "matched" if sizes else ("archive not listed" if filelist is not None else "unavailable"),
        "headers_path": "source_headers.txt",
        "filelist_path": "source_filelist.txt" if filelist is not None else None,
    }


def prepare(config_path, receipt, source, run, headers_file=None, filelist_file=None,
            *, deep_qc=False, baseline_run=None):
    config = load(config_path)
    if deep_qc:
        config["deep_qc"] = True
    if baseline_run is not None:
        if not config.get("deep_qc"):
            raise ValueError("--baseline-run requires deep QC")
        config["baseline_run"] = baseline_run
    rows = validate_config(config)
    if config.get("ncbi_taxon_id") is None:
        raise ValueError("Set ncbi_taxon_id in the study configuration (required for execution_plan.json)")
    url = scout_url(config, receipt)
    file = config["file"]
    run.mkdir(parents=True, exist_ok=False)
    intake, qc, results, review = [run / name for name in
                                    ("01_download", "02_qc_and_prep", "04_results", "05_review")]
    for folder in (intake, qc, results, review):
        folder.mkdir()
    _, design = design_terms(config)
    save(run / "execution_plan.json", {
        "accession": config["accession"], "ncbi_taxon_id": config["ncbi_taxon_id"],
        "skill": "geo-bulk-rnaseq", "design": design,
        "contrast": [config["contrast"]["numerator"], config["contrast"]["denominator"]],
        "fixture": False, "runner": "scripts/run_geo.py", "dispersion_warning_df": 3,
        "ordination_limit": 500 if config.get("deep_qc") else None,
    })
    integrity.preregister(run, "bulk", config["filter"],
                          {r["sample_id"]:r["reason"] for r in config["samples"] if not r["include"]})
    integrity.register(run, "bulk", config["filter"],
                       {r["sample_id"]:r["reason"] for r in config["samples"] if not r["include"]})
    save(intake / "study_config.json", config)
    shutil.copytree(receipt, intake / "geo_preflight")
    archive = intake / ("geo_count_source.tar" if file["format"] == RAW_TAR else
                        "geo_count_source." + file["format"] + (".gz" if file["name"].endswith(".gz") else ""))
    with tempfile.TemporaryDirectory(prefix="geo-transfer-", dir=intake) as work:
        transfer = Path(work) / archive.name
        if source is not None:
            shutil.copyfile(source, transfer)
        else:
            subprocess.run(["curl", "-fLSs", "--proto", "=https", "--proto-redir", "=https",
                            "--retry", "2", "--max-time", "180", url, "-o", str(transfer)], check=True)
        if digest(transfer) != file["sha256"]:
            raise ValueError("Count table does not match the configured local SHA-256")
        frame = read_counts(transfer, config)
        sizes = verify_source_size(url, transfer, file["name"], intake, headers_file, filelist_file)
        provenance = None
        if file["format"] == RAW_TAR:
            filelist = intake / "source_filelist.txt"
            provenance = check_member_sizes(read_raw_tar(transfer, config)[1],
                                            filelist.read_text() if filelist.is_file() else None)
        transfer.rename(archive)
    (intake / "download_subset.sh").write_text(
        '#!/bin/sh\nset -eu\nfile="$1"\ntest ! -e "$file"\ntmp=$(mktemp "${file}.XXXXXX")\n'
        'trap \'rm -f "$tmp"\' EXIT\n'
        f'curl -fLSs --proto =https --proto-redir =https --retry 2 {shlex.quote(url)} -o "$tmp"\n'
        f'test "$(shasum -a 256 "$tmp" | cut -d " " -f 1)" = {file["sha256"]}\nmv "$tmp" "$file"\n'
    )
    save(intake / "manifest.json", {
        "accession": config["accession"], "source_filename": file["name"], "source_url": url,
        "archived_path": archive.name, "archive_bytes": archive.stat().st_size, "local_sha256": digest(archive),
        "verification": "Matched official GEO Content-Length and pinned local SHA-256" + (
            "; every raw tar member matched its GEO filelist size and pinned member SHA-256" if provenance else ""),
        "size_evidence": sizes,
        **({"raw_tar_members": provenance, "column_provenance": "column_provenance.csv"} if provenance else {}),
        "transfer": "local reviewed archive" if source is not None else "HTTPS from NCBI",
        "included": rows, "excluded": [row for row in config["samples"] if not row["include"]],
    })
    metadata = pd.DataFrame(rows).rename(columns={"column": "source_column"}).set_index("sample_id")[
        ["geo_id", "source_column", "condition", "unit"] + (["batch"] if config["adjust_for_batch"] else [])]
    metadata.to_csv(intake / "samples.csv")
    if provenance:
        design_fields = {row["column"]: row for row in config["samples"]}
        pd.DataFrame([{**item, **{key: design_fields[item["column"]].get(key, "") for key in
                                  ("condition", "unit", "batch", "include", "reason")}}
                      for item in provenance]).to_csv(intake / "column_provenance.csv", index=False)
    selected = subset(frame, rows)
    selected.to_csv(intake / "raw_selected_counts.csv")
    totals = selected.sum()
    if totals.le(0).any():
        raise ValueError("At least one selected library has zero total counts")
    min_depth = 0.25 * totals.median()
    shallow = totals[totals < min_depth].index.tolist()
    pd.DataFrame({
        "library_size": totals, "zero_fraction": selected.eq(0).mean(),
        "na_fraction": selected.isna().mean(),
    }).join(metadata).to_csv(qc / "dist_stats.csv")
    pd.DataFrame({"mean": selected.mean(axis=1), "zero_fraction": selected.eq(0).mean(axis=1),
                  "na_fraction": selected.isna().mean(axis=1)}).to_csv(qc / "zero_audit.csv")
    save(qc / "qc_empirical.json", {
        "minimum_library_total": int(totals.min()), "median_library_total": float(totals.median()),
        "low_depth_alert_fraction_of_median": 0.25, "low_depth_flagged": shallow,
        "sample_count": len(totals), "source_feature_count": len(selected),
        "missing_entries": int(selected.isna().sum().sum()), "library_totals": totals.to_dict(),
    })
    # Stage 0 outputs required by stage_preflight.py --stage stage1. The design is checked on the
    # selected unfiltered matrix here and rechecked on the filtered model matrix in `model`.
    run_check("design", config, intake / "raw_selected_counts.csv", intake / "samples.csv", None,
              intake / "design_gate.json")
    _, design = design_terms(config)
    units = metadata.groupby("condition")["unit"].nunique().to_dict()
    save(intake / "feasibility_report.json", {
        "verdict": "GO_WITH_CAVEATS", "biological_units": int(metadata["unit"].nunique()),
        "biological_units_per_condition": units, "technical_batch_modeled": config["adjust_for_batch"],
        "question": config["question"], "source_notes": config.get("notes", []),
    })
    registry(run, archive.name, config, filtered=False)
    if config.get("deep_qc"):
        from geo_deep_qc import empirical
        empirical(qc, selected, metadata, limit=load(run / "execution_plan.json")["ordination_limit"])
    preflight(run, "stage1")
    print(f"Empirical QC ready at {run}. Review it, then run approve-qc before the model.")


def approve_qc(run, reason, inspected=None):
    if not reason.strip():
        raise ValueError("Describe why the filter is appropriate after empirical QC")
    intake, qc = run / "01_download", run / "02_qc_and_prep"
    empirical = load(qc / "qc_empirical.json")
    cfg = load(intake / "study_config.json")
    audit = pd.read_csv(qc / "zero_audit.csv", index_col="feature_id", dtype={"feature_id": str})
    raw = pd.read_csv(intake / "raw_selected_counts.csv", index_col="feature_id", dtype={"feature_id": str})
    if not audit.index.equals(raw.index) or not audit["na_fraction"].eq(0).all() or empirical["missing_entries"]:
        raise ValueError("QC feature/missingness checks failed for the complete count matrix")
    evidence = {"empirical": qc / "qc_empirical.json", "sample_qc": qc / "dist_stats.csv",
                "feature_qc": qc / "zero_audit.csv", "selected_counts": intake / "raw_selected_counts.csv"}
    if cfg.get("deep_qc"):
        evidence.update({name: qc / name for name in (
            "deep_qc_summary.json", "sample_qc_scorecard.csv", "raw_count_histogram.csv", "pca_scores.csv",
            "umap_scores.csv", "ordination_features.txt", "sample_pearson.csv", "sample_spearman.csv", "sample_distance.csv",
            "plots/raw_distributions.png", "plots/ordination.png", "plots/sample_similarity.png",
        )})
    inspected = inspected or []
    if any(name not in evidence for name in inspected):
        raise ValueError("An inspected path is not recognized in the QC evidence")
    decision = {"timestamp_utc": datetime.now(timezone.utc).isoformat(), "reason": reason.strip(),
                "filter": cfg["filter"], "action": "approve filter and retain selected libraries",
                "reviewed_evidence_keys": inspected,
                "inputs": {name: {"path": os.path.relpath(path, qc), "sha256": digest(path)}
                           for name, path in evidence.items()}}
    with (qc / "qc_decision.json").open("x") as stream:
        json.dump(decision, stream, indent=2)
        stream.write("\n")
    # Phase 1B: thresholds are committed only after the dated decision, in this separate invocation.
    thresholds = cfg["filter"]
    save(qc / "qc_thresholds.json", thresholds)
    run_check("thresholds", cfg, None, None, qc / "qc_thresholds.json", qc / "threshold_gate.json")
    keep, filter_summary = expression_filter(raw, validate_config(cfg), cfg, thresholds)
    save(qc / "filter_audit.json", filter_summary)
    fitted = raw.loc[keep]
    if len(fitted) < 2 or fitted.sum().le(0).any():
        raise ValueError("The specified filter left insufficient counts for modeling or two-component PCA")
    fitted.to_csv(qc / "counts_qced.csv")
    excluded = [r for r in cfg["samples"] if not r["include"]]
    integrity.declare_bulk(run, intake / "raw_selected_counts.csv", qc / "counts_qced.csv",
                           {r["sample_id"]: r["reason"] for r in excluded}, excluded)
    # Re-bind the Stage 0 design gate to the filtered model matrix (gatekeeper-scout contract).
    run_check("design", cfg, qc / "counts_qced.csv", intake / "samples.csv", None, intake / "design_gate.json")
    registry(run, load(intake / "manifest.json")["archived_path"], cfg, filtered=True)
    print(f"Approved QC filter at {qc / 'qc_decision.json'}; kept {len(fitted):,} of {len(raw):,} features "
          f"({filter_summary['removed_by_contrast_rule']:,} removed for lacking support in the compared groups)")
    preflight(run, "stage2")


def deep_qc_caveat(n):
    return (
        "\n\n## Deeper QC and method sensitivity\n\n"
        "Before approval, the run produced depth, zeros, detected genes, raw count quantiles, read concentration, "
        "and the positive-count distribution. Sample Pearson and Spearman correlations and Euclidean distances "
        "use variable genes detected in at least two libraries and log2(1 + CPM). PCA and fixed-seed UMAP use the "
        f"top {n} variable features from that set. "
        "UMAP is descriptive and cannot establish cluster stability. "
        "The primary fit uses the same raw integer inputs and settings as the previous run. edgeR uses the same "
        "sample set, filtered feature universe, additive design, and contrast with TMM and robust quasi-likelihood. "
        "See run/04_results/sensitivity_summary.json and run/04_results/method_comparison.csv. Agreement is method "
        "sensitivity within one study. No gene-level significance or absence of batch effects is established by QC. "
        "A stored zero p-value reflects floating-point underflow and should be displayed as below numerical precision."
    )


def fit_model(run):
    with integrity.attempt(run):
        _fit_model(run)
    integrity.disclose(run, run / "05_review/stage2_proposal.md")


def _fit_model(run):
    from pydeseq2.dds import DeseqDataSet
    from pydeseq2.ds import DeseqStats

    intake, qc, results, review = [run / name for name in
                                    ("01_download", "02_qc_and_prep", "04_results", "05_review")]
    config = load(intake / "study_config.json")
    rows = validate_config(config)
    manifest = load(intake / "manifest.json")
    archive = intake / manifest["archived_path"]
    if digest(archive) != config["file"]["sha256"]:
        raise ValueError("The deposited archive changed after QC")
    decision = load(qc / "qc_decision.json")
    if decision["filter"] != config["filter"]:
        raise ValueError("The approved QC filter differs from the configuration")
    for item in decision["inputs"].values():
        if digest(qc / item["path"]) != item["sha256"]:
            raise ValueError("QC evidence changed after approval")
    thresholds = load(qc / "qc_thresholds.json")
    if thresholds != decision["filter"]:
        raise ValueError("Committed thresholds differ from the dated QC decision")
    preflight(run, "stage2")
    frame = read_counts(archive, config)
    selected = subset(frame, rows)
    metadata = pd.read_csv(intake / "samples.csv", dtype=str, keep_default_na=False).set_index("sample_id")
    if metadata.index.tolist() != list(selected):
        raise ValueError("Sample metadata differ from the selected count matrix")
    numerator, denominator = (config["contrast"][key] for key in ("numerator", "denominator"))
    covariates, design = design_terms(config)
    levels = [denominator, *[level for level in metadata["condition"].unique() if level != denominator]]
    metadata["condition"] = pd.Categorical(metadata["condition"], categories=levels)
    keep, _ = expression_filter(selected, rows, config, thresholds)
    fitted = selected.loc[keep]
    committed = pd.read_csv(qc / "counts_qced.csv", index_col="feature_id", dtype={"feature_id": str})
    pd.testing.assert_frame_equal(fitted, committed, check_exact=True, check_names=False)
    run_check("thresholds", config, None, None, qc / "qc_thresholds.json", qc / "threshold_gate.json")
    design_check = run_check("design", config, qc / "counts_qced.csv", intake / "samples.csv", None,
                             intake / "design_gate.json")
    units = metadata.groupby("condition", observed=True)["unit"].nunique().to_dict()

    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        model = DeseqDataSet(counts=fitted.T, metadata=metadata, design=design, refit_cooks=False,
                             n_cpus=1, quiet=True)
        model.deseq2()
        stats = DeseqStats(model, contrast=["condition", numerator, denominator], n_cpus=1, quiet=True)
        stats.run_wald_test()
        raw_wald = stats.p_values.copy()
        cooks = model.cooks_outlier().copy()
        stats.summary()
    de = stats.results_df.rename_axis("feature_id").sort_index()
    de.to_csv(results / "differential_expression.csv")
    # Deterministic selection: smallest padj, ties broken by larger |log2FoldChange| (same rule as run_airway.py).
    ready = de.dropna(subset=["padj", "lfcSE"])
    claims = ready.assign(abs_effect=ready["log2FoldChange"].abs()).sort_values(
        ["padj", "abs_effect"], ascending=[True, False], kind="stable").head(6)
    claims[["log2FoldChange", "lfcSE", "padj"]].to_csv(results / "claims_table.csv")
    save(results / "runtime.json", {
        "model_warnings": list(dict.fromkeys(str(item.message) for item in caught if "pydeseq2" in item.filename)),
        "design": design, "contrast": [numerator, denominator],
    })
    analysis_summary = {
        "features_source": len(frame), "features_modeled": len(de), "features_tested": int(de["padj"].notna().sum()),
        "features_fdr_available": int(de["padj"].notna().sum()),
        "features_fdr_lt_0_05": int(de["padj"].lt(.05).sum()), "source_samples": len(frame.columns),
        "samples": len(rows), "biological_units_per_condition": units, "design": design,
    }
    if config.get("deep_qc"):
        from geo_deep_qc import run_sensitivity
        cooks_values = pd.DataFrame(model.layers["cooks"], index=metadata.index)
        influence = pd.DataFrame({"cooks_median": cooks_values.median(axis=1),
                                  "cooks_p95": cooks_values.quantile(.95, axis=1),
                                  "cooks_max": cooks_values.max(axis=1)})
        analysis_summary["edgeR_sensitivity"] = run_sensitivity(
            run, model, influence, de, design, numerator, denominator, config
        )
    save(results / "analysis_summary.json", analysis_summary)
    verified_archive = read_counts(archive, config)
    raw_export = pd.read_csv(intake / "raw_selected_counts.csv", index_col="feature_id", dtype={"feature_id": str})
    fitted_export = pd.read_csv(qc / "counts_qced.csv", index_col="feature_id", dtype={"feature_id": str})
    pd.testing.assert_frame_equal(subset(verified_archive, rows), raw_export, check_exact=True)
    pd.testing.assert_frame_equal(raw_export.loc[keep], fitted_export, check_exact=True)
    if list(raw_export) != metadata.index.tolist():
        raise ValueError("Count export and sample metadata differ")
    fdr = audit_fdr(run, raw_wald, cooks)
    inputs = {"source": archive, "configuration": intake / "study_config.json", "manifest": intake / "manifest.json",
              "source_headers": intake / "source_headers.txt", "qc_decision": qc / "qc_decision.json",
              "qc_empirical": qc / "qc_empirical.json", "feature_qc": qc / "zero_audit.csv",
              "metadata": intake / "samples.csv", "selected": intake / "raw_selected_counts.csv",
              "counts": qc / "counts_qced.csv", "thresholds": qc / "qc_thresholds.json",
              "results": results / "differential_expression.csv", "claims": results / "claims_table.csv",
              "fdr_audit": results / "fdr_audit.csv", "summary": results / "analysis_summary.json"}
    if manifest["size_evidence"]["filelist_path"] is not None:
        inputs["source_filelist"] = intake / manifest["size_evidence"]["filelist_path"]
    if manifest.get("column_provenance"):
        inputs["column_provenance"] = intake / manifest["column_provenance"]
    if config.get("deep_qc"):
        inputs.update({name: results / filename for name, filename in {
            "edger_results": "edger_results.csv", "edger_normalization": "edger_normalization.csv",
            "edger_environment": "edger_session.txt", "sensitivity": "sensitivity_summary.json",
            "method_comparison": "method_comparison.csv", "normalization_factors": "normalization_factors.csv",
            "dispersion_diagnostics": "dispersion_diagnostics.csv", "sample_influence": "sample_influence.csv",
        }.items()})
        inputs.update({name: qc / item["path"] for name, item in decision["inputs"].items()})
    save(results / "geo_audit.json", {
        "kind": "geo_audit", "tier": "A", "verified": True, "status": "PASS", "errors": [],
        "counts": {"archive_matches_selected_rows": True, "filter_reproduced": True, "sample_ids": list(selected)},
        "fdr": fdr, "inputs": {name: {"path": os.path.relpath(path, results), "sha256": digest(path)}
                              for name, path in inputs.items()},
    })
    if not config.get("deep_qc"):
        from geo_report import make_plots
        make_plots(qc, selected, fitted, metadata, de)
    model_warnings = load(results / "runtime.json")["model_warnings"]
    caveats = ""
    if small_sample_reasons(run, design_check):
        unit_text = ", ".join(f"{level} {count}" for level, count in units.items())
        caveats += (
            "\n\n## Small-sample caveat\n\n"
            f"The fitted design leaves {design_check.get('residual_df')} residual degrees of freedom, with "
            f"{min(units.values())} biological units in the smallest condition ({unit_text}). Dispersion "
            "estimates are fragile at this size, so effect sizes and adjusted p-values are provisional. "
            "Gene-level results should not be described as validated, robust, or confirmed."
        )
    if model_warnings:
        caveats += "\n\n## Model warnings\n\n" + "\n".join(f"- {warning}" for warning in model_warnings)
    if config.get("deep_qc"):
        caveats += deep_qc_caveat(load(qc / "deep_qc_summary.json")["ordination_features"])
    (review / "stage2_proposal.md").write_text(
        f"# {config['accession']} methodological review\n\n{config['question']}\n\n"
        f"Model {design} on deposited integer counts. Contrast {numerator} versus {denominator}. "
        "The sample decisions and exact matrix crosswalk are in run/01_download/study_config.json and "
        "the intake manifest. Technical batch is unrecorded in the model unless explicitly configured. "
        "Inspect biological replication and sensitivity to technical variation before interpreting the result. "
        "Low library depth is reported without automatic exclusion. PCA uses exploratory log2(1 + CPM). "
        "The dated QC decision records approval of the preset filter after empirical checks. "
        "The manifest records the matching official HTTP Content-Length and whether GEO's filelist covers the archive.\n\n"
        "run/04_results/geo_audit.json records exact source subset and feature filter reconstruction, "
        "with an independent BH recalculation from the fitted Wald statistics. "
        "Full per-feature eligibility and adjusted p-values are in run/04_results/fdr_audit.csv. "
        "Gate approval applies to the reported analysis scope and its data only." + caveats + "\n"
    )
    scripts = results / "scripts"
    scripts.mkdir(exist_ok=True)  # a Round 2 rerun in the same run directory refreshes the copies
    for name in ("run_geo.py", "geo_report.py", "airway_audit.py", "validate_design.py", "run_critic.py",
                 "visual_gate.py", "gate_verify.py", "geo_scout.py", "stage_preflight.py"):
        shutil.copy2(ROOT / "scripts" / name, scripts)
    if config.get("deep_qc"):
        for name in ("geo_deep_qc.py", "geo_edger.R", "install_geo_qc.py"):
            shutil.copy2(ROOT / "scripts" / name, scripts)
        for name in ("R-packages.tsv", "Python-requirements.txt"):
            shutil.copy2(ROOT / "env/geo-qc" / name, scripts)
    preflight(run, "gate_a")
    print(f"Review evidence ready at {run}")


def run_self_test():
    """Offline checks of the raw tar intake: member size/SHA provenance and exact column assembly."""
    def member(rows):
        return gzip.compress("".join("\t".join(map(str, r)) + "\n" for r in rows).encode(), mtime=0)

    head = ["EntrezID", "GeneLength", "Count"]
    blobs = {"GSM1_a.txt.gz": member([head, [11, 900, 5], [22, 1500, 0], [33, 700, 120]]),
             "GSM2_b.txt.gz": member([head, [11, 900, 7], [22, 1500, 3], [33, 700, 98]]),
             "GSM3_c.txt.gz": member([head, [11, 900, 0], [22, 1500, 40], [33, 700, 2]])}

    def build(folder, members, name="GSE1_RAW.tar"):
        tar_path = folder / name
        with tarfile.open(tar_path, "w") as tar:
            for member_name, blob in members.items():
                info = tarfile.TarInfo(member_name)
                info.size, info.mtime = len(blob), 0
                tar.addfile(info, io.BytesIO(blob))
        return tar_path

    def config(members=blobs):
        rows = [{"column": m.split(".")[0], "sample_id": f"S{i}", "geo_id": f"GSM{i}", "member": m,
                 "member_sha256": hashlib.sha256(b).hexdigest(), "condition": "A" if i < 3 else "B",
                 "unit": f"u{i}", "include": True, "reason": "test"} for i, (m, b) in enumerate(members.items(), 1)]
        return {"accession": "GSE1", "question": "q", "use_donor_block": False, "adjust_for_batch": False,
                "filter": {"min_count": 1, "min_samples": 1}, "contrast": {"numerator": "B", "denominator": "A"},
                "file": {"name": "GSE1_RAW.tar", "sha256": "0" * 64, "format": RAW_TAR, "member_format": "tsv",
                         "feature_column": "EntrezID", "annotation_columns": ["GeneLength"],
                         "count_column": "Count"}, "samples": rows}

    def fails(fn, text):
        try:
            fn()
        except ValueError as exc:
            assert text in str(exc), (text, str(exc))
        else:
            raise AssertionError(f"expected failure: {text}")

    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        tar_path = build(root, blobs)
        cfg = config()
        # Member order in the archive does not matter: columns follow the configured sample order.
        cfg["samples"] = [cfg["samples"][i] for i in (2, 0, 1)]
        validate_raw_tar_config(cfg)
        frame, provenance = read_raw_tar(tar_path, cfg)
        assert list(frame.columns) == ["GeneLength", "GSM3_c", "GSM1_a", "GSM2_b"], list(frame.columns)
        assert frame.index.tolist() == ["11", "22", "33"] and frame.index.name == "EntrezID"
        assert frame["GSM1_a"].tolist() == [5, 0, 120] and frame["GSM3_c"].tolist() == [0, 40, 2]
        assert all(pd.api.types.is_integer_dtype(t) for t in frame.drop(columns="GeneLength").dtypes)
        counts = read_counts(tar_path, cfg)
        assert list(counts.columns) == ["GSM3_c", "GSM1_a", "GSM2_b"] and counts.index.name == "feature_id"
        assert [p["member"] for p in provenance] == ["GSM3_c.txt.gz", "GSM1_a.txt.gz", "GSM2_b.txt.gz"]
        assert provenance[1]["member_sha256"] == hashlib.sha256(blobs["GSM1_a.txt.gz"]).hexdigest()
        assert provenance[1]["member_bytes"] == len(blobs["GSM1_a.txt.gz"]) and provenance[1]["library_total"] == 125
        # Member sizes are checked against GEO's filelist.txt.
        filelist = "#Archive/File\tName\tTime\tSize\tType\nArchive\tGSE1_RAW.tar\tt\t" + \
            f"{tar_path.stat().st_size}\tTAR\n" + "".join(f"File\t{m}\tt\t{len(b)}\tTXT\n" for m, b in blobs.items())
        checked = check_member_sizes([dict(p) for p in provenance], filelist)
        assert all(p["filelist_bytes"] == p["member_bytes"] for p in checked)
        fails(lambda: check_member_sizes([dict(p) for p in provenance],
                                         filelist.replace(f"GSM2_b.txt.gz\tt\t{len(blobs['GSM2_b.txt.gz'])}\t",
                                                                          "GSM2_b.txt.gz\tt\t1\t")),
              "GSM2_b.txt.gz")
        fails(lambda: check_member_sizes([dict(p) for p in provenance], None), "requires GEO's filelist.txt")
        # A tampered member, a missing or extra member, and unsafe names are rejected.
        bad = dict(cfg, samples=[dict(r) for r in cfg["samples"]])
        bad["samples"][0]["member_sha256"] = "f" * 64
        fails(lambda: read_raw_tar(tar_path, bad), "does not match its configured member_sha256")
        (root / "x").mkdir()
        extra = build(root / "x", {**blobs, "GSM4_d.txt.gz": blobs["GSM1_a.txt.gz"]})
        fails(lambda: read_raw_tar(extra, cfg), "unlisted: ['GSM4_d.txt.gz']")
        (root / "y").mkdir()
        short = build(root / "y", {k: v for k, v in blobs.items() if k != "GSM2_b.txt.gz"})
        fails(lambda: read_raw_tar(short, cfg), "absent: ['GSM2_b.txt.gz']")
        (root / "z").mkdir()
        unsafe = root / "z" / "GSE1_RAW.tar"
        with tarfile.open(unsafe, "w") as tar:
            for name, blob in [("../GSM1_a.txt.gz", blobs["GSM1_a.txt.gz"])]:
                info = tarfile.TarInfo(name)
                info.size = len(blob)
                tar.addfile(info, io.BytesIO(blob))
        fails(lambda: read_raw_tar(unsafe, cfg), "Unsafe or non-file raw tar member")
        # Feature order, annotation, header and integer checks.
        for label, rows, text in [
            ("order", [head, [22, 1500, 3], [11, 900, 7], [33, 700, 98]], "feature order differs"),
            ("annot", [head, [11, 901, 7], [22, 1500, 3], [33, 700, 98]], "annotation columns differ"),
            ("header", [["EntrezID", "Length", "Count"], [11, 900, 7], [22, 1500, 3], [33, 700, 98]], "header"),
            ("float", [head, [11, 900, 7.5], [22, 1500, 3], [33, 700, 98]], "non-negative integers"),
        ]:
            altered = {**blobs, "GSM2_b.txt.gz": member(rows)}
            (root / label).mkdir()
            alt_cfg = config(altered)
            fails(lambda: read_raw_tar(build(root / label, altered), alt_cfg), text)
        # Config validation.
        fails(lambda: validate_raw_tar_config(dict(cfg, samples=[{**r, "member": "a/b"} for r in cfg["samples"]])),
              "plain member filename")
        fails(lambda: validate_raw_tar_config(dict(cfg, samples=[{**r, "member_sha256": ""} for r in cfg["samples"]])),
              "member_sha256")
        fails(lambda: validate_raw_tar_config(dict(cfg, file=dict(cfg["file"], member_format=None))), "member_format")
    print("GEO raw tar intake regression checks passed.")
    return 0


def main():
    if sys.argv[1:] == ["--self-test"]:
        from test_anchors import isolated_anchors
        with isolated_anchors():
            raise SystemExit(run_self_test())
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    analysis = sub.add_parser("prepare")
    analysis.add_argument("--config", type=Path, required=True)
    analysis.add_argument("--geo-preflight", type=Path, required=True)
    analysis.add_argument("--source", type=Path, help="Reuse a byte-identical local archive")
    analysis.add_argument("--source-headers", type=Path, help="Captured official response for offline replay")
    analysis.add_argument("--source-filelist", type=Path, help="Captured official filelist for offline replay")
    analysis.add_argument("--deep-qc", action="store_true", help="Enable raw QC, correlations, UMAP and edgeR")
    analysis.add_argument("--baseline-run", help="Optional prior local run for the primary-result check")
    analysis.add_argument("--run-dir", type=Path, required=True)
    approve = sub.add_parser("approve-qc")
    approve.add_argument("--run-dir", type=Path, required=True)
    approve.add_argument("--reason", required=True)
    approve.add_argument("--inspected", action="append", default=[], help="Record a QC evidence key seen by the reviewer")
    model = sub.add_parser("model")
    model.add_argument("--run-dir", type=Path, required=True)
    output = sub.add_parser("handoff")
    output.add_argument("--run-dir", type=Path, required=True)
    args = parser.parse_args()
    run = args.run_dir.resolve()
    if args.command == "prepare":
        prepare(args.config, args.geo_preflight, args.source, run, args.source_headers, args.source_filelist,
                deep_qc=args.deep_qc, baseline_run=args.baseline_run)
    elif args.command == "approve-qc":
        approve_qc(run, args.reason, args.inspected)
    elif args.command == "model":
        fit_model(run)
    else:
        from geo_report import package
        package(run, ROOT, verify_gate(run, "stage2", project_root=ROOT))


if __name__ == "__main__":
    main()
