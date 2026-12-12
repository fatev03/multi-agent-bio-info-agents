#!/usr/bin/env python3
"""Offline bulk proteomics. See .claude/agents/proteomics-analyst.md for the input contract."""
import argparse
import csv
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile

import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control

from agent_events import append as event
from run_critic import sha256_file as digest, verify_gate, load_tier_a_blockers
from stage_preflight import run_preflight, small_sample_reasons, mtime
from validate_design import validate

ROOT = Path(__file__).resolve().parents[1]
D, Q, OUT, REV = "01_download", "02_qc_and_prep", "04_results", "05_review"
RAW = "raw_intensities.csv"
MODEL = "intensities_qced.csv"
DE = "differential_expression.csv"
MISSING = {"", "na", "nan", "n/a", "null", "none"}


def save(path, data):
    path.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")


def load(path):
    return json.loads(path.read_text())


def require(ok, message):
    if not ok:
        raise ValueError(message)


def preflight(run, stage, fixture=False):
    report = run_preflight(run, stage, fixture=fixture)
    (run / ".preflight").mkdir(exist_ok=True)
    save(run / ".preflight" / f"{stage}.json", report)
    require(report["status"] == "PASS", f"{stage} blocked: {report['errors']}")
    print(f"{stage} PASS", *report["warnings"])


def bind(path, sources):
    return {key: {"path": os.path.relpath(src, path.parent), "sha256": digest(src)}
            for key, src in sources.items()}


def gate(run, cfg, matrix=None, extra=None):
    d, q = run / D, run / Q
    path = d / "design_gate.json" if matrix else q / "threshold_gate.json"
    files = ({"counts": matrix, "metadata": d / "samples.csv"} if matrix
             else {"thresholds": q / "qc_thresholds.json"})
    code, report = validate(files.get("counts"), files.get("metadata"), "sample_id", "condition",
                            "batch" if cfg["adjust_for_batch"] else None, files.get("thresholds"),
                            donor_col="unit" if cfg["use_donor_block"] else None,
                            modality="proteomics", unit_col="unit", **cfg["contrast"])
    report["inputs"] = bind(path, {**files, **(extra or {})})
    save(path, report)
    require(code == 0, f"{path.name} blocked: {report['errors']}")
    return report


def table(path, sep="\t"):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        header = next(csv.reader(stream, delimiter=sep), [])
    require(header and len(header) == len(set(header)), f"Empty or duplicate headers: {path.name}")
    df = pd.read_csv(path, sep=sep, dtype=str, keep_default_na=False, encoding="utf-8-sig")
    require(len(df) and isinstance(df.index, pd.RangeIndex), f"Empty or malformed {path.name}")
    return df


def ids(series):
    require(not series.str.strip().str.lower().isin(MISSING).any()
            and series.str.strip().equals(series) and not series.str.contains(r"[\n\r\t]").any(),
            f"Missing or malformed IDs in {series.name}")


def samples(path, cfg):
    meta = table(path, ",")
    for col in ("sample_id", "condition"):
        ids(meta[col])
    donors = [key for key in ("unit", "donor_id", "donor") if key in meta]
    require(donors, "Provide biological unit, donor_id or donor in samples.csv")
    meta["unit"] = meta[donors[0]]
    require(all(meta.unit.equals(meta[key]) for key in donors), "Contradictory donor columns")
    meta["column"] = meta.get("column", meta.sample_id)
    for col in ("unit", "column", "batch"):
        if col in meta:
            ids(meta[col])
    require(meta.sample_id.is_unique and meta.column.is_unique and "feature_id" not in set(meta.sample_id),
            "Require a unique sample-to-source mapping")
    require(not meta.duplicated(["unit", "condition"]).any(), "Combine technical replicates before intake")
    contrast = cfg["contrast"]
    require(set(contrast) == {"numerator", "denominator"} and len(set(contrast.values())) == 2
            and set(contrast.values()) <= set(meta.condition), "Specify two observed, distinct contrast levels")
    require(meta.groupby("condition").unit.nunique().min() >= 2, "Need two biological units per condition")
    cfg["use_donor_block"] = not meta.unit.is_unique
    cfg["adjust_for_batch"] = "batch" in meta and meta.batch.nunique() > 1
    terms = (["unit"] if cfg["use_donor_block"] else []) + (["batch"] if cfg["adjust_for_batch"] else [])
    cfg["design"] = "~ " + " + ".join(terms + ["condition"])
    return meta.set_index("sample_id")[["column", "condition", "unit"] + (["batch"] if "batch" in meta else [])]


def values(series):
    x = pd.to_numeric(series.mask(series.str.strip().str.lower().isin(MISSING)), errors="raise").astype(float)
    require((x.isna() | (np.isfinite(x) & x.ge(0))).all(), "Expected nonnegative finite linear intensities")
    return x


def filter_hits(df, group, receipt=None):
    """Apply identification confidence before any group-by, pivot, or intensity selection."""
    rejected = pd.Series(False, index=df.index)
    for col in ("Reverse", "Potential contaminant", "Only identified by site", "Decoy", "Contaminant", "Is.Decoy"):
        if col in df:
            flag = df[col].str.strip().str.lower()
            require(flag.isin(["", "-", "0", "false", "no", "+", "1", "true", "yes"]).all(),
                    f"Ambiguous {col} flag")
            rejected |= flag.isin(["+", "1", "true", "yes"])
    for col in {group, "Protein.Ids", "Majority protein IDs", "Protein IDs"} & set(df):
        rejected |= df[col].str.contains(r"(?:^|[;|,]\s*)(?:REV__|CON__|DECOY[_|]|CONTAMINANT[_|]|CONTAM[_|])",
                                         case=False)
    keep = ~rejected
    detail = {"input_rows": len(df), "flagged_or_decoy": int(rejected.sum())}
    for level, aliases in (
        ("precursor", ["Q.Value", "Precursor.Q.Value", "Precursor Q-value", "Global.Q.Value", "Lib.Q.Value"]),
        ("protein_group", ["PG.Q.Value", "Global.PG.Q.Value", "Lib.PG.Q.Value", "Q-value", "Protein Q-value"]),
    ):
        cols = [name for name in aliases if name in df]
        if not cols:
            require(receipt is not None, f"Missing {level} q-values. Supply verified prefilter evidence for wide tables")
        pass_q = pd.Series(True, index=df.index)
        for col in cols:
            q = values(df.loc[~rejected, col])
            require(q.dropna().le(1).all(), f"Out-of-range {col}")
            pass_q.loc[q.index] &= q.le(.01)
        detail[level] = {"columns": cols, "failed_or_missing": int((~pass_q & ~rejected).sum()),
                         "upstream_cutoff": receipt[level + "_fdr"] if not cols else None}
        keep &= pass_q
    df = df.loc[keep].copy()
    require(len(df), "No rows pass both identification FDR filters")
    ids(df[group])
    detail["retained_rows"] = len(df)
    return df, detail


def wide(source, meta, fmt, receipt):
    raw = table(source)
    mq = fmt == "maxquant"
    group = "Protein IDs" if mq else "Protein.Group"
    df, audit = filter_hits(raw, group, receipt)
    require(df[group].is_unique, "Duplicate protein groups in wide export")
    cols = list(meta.column)
    if mq:
        prefix = next((p for p in ("LFQ intensity ", "Intensity ") if any(c.startswith(p) for c in df)), None)
        require(prefix is not None, "No MaxQuant intensity columns")
        cols = [prefix + c for c in cols]
        observed = {c for c in df if c.startswith(prefix)}
    else:
        annotations = {"Protein.Group", "Protein.Ids", "Protein.Names", "Genes", "First.Protein.Description",
                       "Decoy", "Is.Decoy", "Contaminant", "Potential contaminant", "Reverse",
                       "Q.Value", "Global.Q.Value", "PG.Q.Value", "Global.PG.Q.Value", "Lib.Q.Value",
                       "Lib.PG.Q.Value", "Precursor.Q.Value", "Precursor Q-value", "Protein Q-value"}
        observed = set(df) - annotations
    require(set(cols) == observed, "Matrix columns and samples.csv must match exactly")
    audit["quantity"] = prefix.strip() if mq else "DIA-NN protein group matrix"
    return df.set_index(group)[cols].apply(values).set_axis(meta.index, axis=1), audit


def long_report(source, meta):
    df = table(source)
    require(set(df.Run) == set(meta.column), "Run names and samples.csv differ")
    require("Q.Value" in df and "PG.Q.Value" in df, "DIA-NN requires run-specific precursor and PG q-values")
    df, audit = filter_hits(df, "Protein.Group")
    df["sample"] = df.Run.map(dict(zip(meta.column, meta.index)))
    keys = ["Protein.Group", "sample"]
    quantity = next((c for c in ("Precursor.Quantity", "Precursor.Normalised", "Peptide.Quantity") if c in df), None)
    peptide = None
    if quantity:
        key = next((c for c in ("Precursor.Id", "Modified.Sequence", "Stripped.Sequence") if c in df), None)
        require(key is not None, "Precursor quantities need a precursor or peptide identifier")
        ids(df[key])
        require(not df.duplicated(["sample", key]).any() and df.groupby(key)["Protein.Group"].nunique().max() == 1,
                "Ambiguous or duplicate precursor assignments")
        df["value"] = values(df[quantity])
        agg = df.groupby(keys).value.sum(min_count=1)
        peptide = df.pivot(index=["Protein.Group", key], columns="sample", values="value").reindex(columns=meta.index)
        peptide.index.names = ["feature_id", "precursor_id"]
        audit["quantity"] = "sum of filtered " + quantity
    else:
        quantity = next((c for c in ("PG.MaxLFQ", "PG.Quantity") if c in df), None)
        require(quantity is not None, "No supported DIA-NN intensity field")
        df["value"] = values(df[quantity])
        require(df.groupby(keys).value.nunique().max() <= 1, "Conflicting protein intensities within run")
        agg = df.groupby(keys).value.first()
        audit["quantity"] = quantity + " once per group/run"
    return agg.unstack().reindex(columns=meta.index), peptide, audit


def ingest(d, meta, cfg):
    fmt = cfg["format"]
    source = d / "source.tsv"
    if fmt == "diann-report":
        require(not (d / "prefilter.json").exists(), "Long input requires direct q-values")
        raw, pep, audit = long_report(source, meta)
    else:
        require(fmt in ("maxquant", "diann-matrix"), "Unknown format")
        receipt = None
        if (d / "prefilter.json").exists():
            receipt = load(d / "prefilter.json")
            require(receipt["source_sha256"] == digest(source) and receipt["filtered_before_aggregation"] is True
                    and isinstance(receipt["provenance"], str) and receipt["provenance"].strip(),
                    "Prefilter record must identify the exact export and upstream method")
            for key in ("precursor_fdr", "protein_group_fdr"):
                require(type(receipt[key]) in (int, float) and 0 <= receipt[key] <= .01,
                        "Both upstream FDR cutoffs must be <= 0.01")
        raw, audit = wide(source, meta, fmt, receipt)
        if receipt is not None:
            audit["export_attestation"] = receipt
        pep = None
    if (d / "peptides.tsv").exists():
        require(pep is None, "Supply one precursor source")
        _, pep, audit["peptide_input"] = long_report(d / "peptides.tsv", meta)
        require(pep is not None, "Peptide input needs precursor quantities")
        pep = pep.loc[pep.index.get_level_values(0).isin(raw.index)]
        require(len(pep), "No matching peptide groups")
    raw = raw.rename_axis("feature_id").sort_index()
    require(len(raw) >= 2 and raw.gt(0).sum().min() >= 2, "Insufficient positive intensities per sample")
    return raw, pep, audit


def prepare(run, args):
    cfg = load(args.config)
    require(all(isinstance(cfg[k], str) and cfg[k].strip() for k in ("accession", "question"))
            and type(cfg["ncbi_taxon_id"]) is int and cfg["ncbi_taxon_id"] > 0, "Invalid study identity")
    require(re.fullmatch(r"[A-Za-z0-9._-]+", cfg["accession"]), "Use a safe assay ID")
    require(type(cfg.get("fixture", False)) is bool, "Invalid fixture flag")
    meta = samples(args.samples, cfg)
    d, q = run / D, run / Q
    for folder in (d, q, run / OUT, run / REV):
        folder.mkdir()
    for path, dest in ((args.source, "source.tsv"), (args.samples, "source_samples.csv"),
                       (args.peptides, "peptides.tsv"), (args.prefilter, "prefilter.json")):
        if path:
            shutil.copyfile(path, d / dest)
    if "sha256" in cfg:
        require(cfg["sha256"] == digest(d / "source.tsv"), "Source hash mismatch")
    raw, pep, audit = ingest(d, meta, cfg)
    meta.to_csv(d / "samples.csv")
    raw.to_csv(d / RAW)
    if pep is not None:
        pep.to_csv(d / "precursor_intensities.csv")
    cfg["peptides"] = pep is not None
    save(d / "proteomics_config.json", cfg)
    save(d / "manifest.json", {"source_filename": args.source.name, "format": cfg["format"],
         "included": meta.reset_index().to_dict("records"), "identification_filters": audit,
         "max_fdr": .01, "files": {p.name: digest(p) for p in d.iterdir()}})
    units = meta.groupby("condition").unit.nunique().to_dict()
    save(d / "feasibility_report.json", {"verdict": "GO_WITH_CAVEATS", "question": cfg["question"],
         "biological_units_per_condition": units, "biological_units": meta.unit.nunique()})
    save(run / "execution_plan.json", {"modality": "proteomics", "runner": "scripts/run_proteomics.py",
         "assay_id": cfg["accession"], "ncbi_taxon_id": cfg["ncbi_taxon_id"], "design": cfg["design"],
         "contrast": [cfg["contrast"][k] for k in ("numerator", "denominator")], "fixture": cfg.get("fixture", False)})
    gate(run, cfg, d / RAW)
    preflight(run, "stage1")
    event(run, "gatekeeper-scout", "done", "Identification filters and design passed")
    event(run, "qc-analyst", "start", "Empirical intensity audit")
    from proteomics_report import empirical
    empirical(q, raw, meta, audit)
    register(run, cfg, approved=False)
    print(f"Review {q / 'qc_empirical.json'} and write qc_decision.json before approve-qc.")


def register(run, cfg, approved):
    matrices = []

    def add(path, scale, *uses, canonical=False):
        matrices.append({"path": path, "scale": scale, "permitted_use": list(uses),
                         "canonical": canonical, "format": Path(path).suffix[1:], "sha256": digest(run / path)})

    add(f"{D}/source.tsv", "deposited linear intensities", "source replay")
    add(f"{D}/{RAW}", "linear protein intensities after ID filtering", "QC", "preprocessing")
    if cfg["peptides"]:
        if (run / D / "peptides.tsv").exists():
            add(f"{D}/peptides.tsv", "linear precursor source", "source replay")
        add(f"{D}/precursor_intensities.csv", "filtered linear precursors", "QFeatures sensitivity")
    if approved:
        add(f"{Q}/observed_log2.csv", "normalized log2 intensities without imputation", "missingness sensitivity")
        add(f"{Q}/{MODEL}", "normalized log2 protein intensities", "limma", "matched assay after Gate A",
            canonical=True)
    save(run / Q / "matrix_registry.json", {"modality": "proteomics", "unit_level": "donor",
                                             "unit_col": "unit", "matrices": matrices})


# Saved verbatim in the review bundle. No study text is interpolated into R code.
R_SCRIPT = r"""
args <- commandArgs(TRUE)
.libPaths(c(args[2], .Library))
suppressPackageStartupMessages(library(limma))
stopifnot(requireNamespace("statmod", quietly=TRUE))
options(digits=17)
cfg <- jsonlite::read_json("01_download/proteomics_config.json", simplifyVector=TRUE)
qc <- "02_qc_and_prep/"
out <- "04_results/"
decision <- jsonlite::read_json(paste0(qc,"qc_decision.json"), simplifyVector=TRUE)
read_text <- function(path) read.csv(path, check.names=FALSE, colClasses="character", na.strings=NULL)
m <- read_text("01_download/samples.csv")
m$condition <- relevel(factor(m$condition), ref=cfg$contrast$denominator)
terms <- c(if (cfg$use_donor_block) "unit", if (cfg$adjust_for_batch) "batch", "condition")
design <- model.matrix(reformulate(terms), m)
stopifnot(qr(design)$rank == ncol(design))
coef_id <- match(paste0("condition", cfg$contrast$numerator), colnames(design))
stopifnot(!is.na(coef_id), all(design[,coef_id] == (m$condition == cfg$contrast$numerator)))
matrix_of <- function(df, skip=1L) {
    x <- as.matrix(df[, -(seq_len(skip)), drop=FALSE])
    stopifnot(identical(colnames(x), m$sample_id))
    x[x==""] <- NA_character_
    storage.mode(x) <- "double"
    rownames(x) <- df[[1]]
    x
}
write_matrix <- function(x, file) {
    write.csv(data.frame(feature_id=rownames(x), x, check.names=FALSE), file, row.names=FALSE, na="")
}
"""

# Shared verbatim with the offline simulation. No truth labels enter the production fit.
R_METHODS = r"""
normalize <- function(z) {
    stopifnot(all(colSums(is.finite(z)) >= 2))
    if (decision$normalization == "quantile") return(normalizeQuantiles(z, ties=TRUE))
    if (decision$normalization == "median_ratio") {
        ref <- z[complete.cases(z),,drop=FALSE]
        if (nrow(ref) < 3) stop("Median ratios need at least three fully observed reference proteins")
        med <- apply(ref - rowMeans(ref), 2, median)
    } else {
        med <- apply(z, 2, median, na.rm=TRUE)
    }
    sweep(z, 2, med - median(med), "-")
}
censor <- function(z) {
    if (decision$imputation == "none") return(z)
    set.seed(1729)
    for (j in seq_len(ncol(z))) {
        absent <- is.na(z[,j])
        if (!any(absent)) next
        obs <- z[!absent,j]
        # Draw from the lower tail below the sample's observed first percentile.
        sigma <- sd(obs)
        stopifnot(is.finite(sigma), sigma > 0)
        cap <- quantile(obs, .01, names=FALSE)
        z[absent,j] <- cap - abs(rnorm(sum(absent), sd=.3*sigma))
    }
    z
}
eligible <- function(z) {
    seen <- is.finite(z)
    ok <- rowMeans(seen) >= decision$filter$min_completeness
    for (g in c(cfg$contrast$numerator,cfg$contrast$denominator))
        ok <- ok & rowSums(seen[,m$condition==g,drop=FALSE]) >= decision$filter$min_per_group
    # Avoid rescuing unidentifiable proteins through imputation.
    ok & apply(seen, 1, function(mask) sum(mask) > ncol(design) &&
                                      qr(design[mask,,drop=FALSE])$rank == ncol(design))
}
moderated_fit <- function(x, trend=FALSE) {
    eBayes(lmFit(x,design), robust=TRUE, trend=trend)
}
"""
R_SCRIPT += R_METHODS + r"""
if (args[1] == "approve-qc") {
    x <- matrix_of(read_text("01_download/raw_intensities.csv"))
    x[x==0] <- NA_real_
    keep <- eligible(x)
    stopifnot(sum(keep) >= 3)
    write.csv(data.frame(feature_id=rownames(x), observed=rowSums(is.finite(x)), kept=keep),
              paste0(qc,"filter_audit.csv"), row.names=FALSE)
    z <- normalize(log2(x[keep,,drop=FALSE]))
    write_matrix(z, paste0(qc,"observed_log2.csv"))
    write_matrix(censor(z), paste0(qc,"intensities_qced.csv"))
    quit(status=0)
}
fit_table <- function(x, name) {
    stopifnot(nrow(x) >= 3, all(eligible(x)))
    f <- moderated_fit(x, isTRUE(decision$trend))
    p <- f$p.value[,coef_id]
    result <- data.frame(feature_id=rownames(x), log2FoldChange=f$coefficients[,coef_id],
        pvalue=p, padj=p.adjust(p,"BH"), mean_intensity=rowMeans(x,na.rm=TRUE),
        lfcSE=f$stdev.unscaled[,coef_id]*sqrt(f$s2.post), stat=f$t[,coef_id],
        residual_df=f$df.residual)
    stopifnot(all(is.finite(as.matrix(result[,-1]))))
    write.csv(result,paste0(out,name),row.names=FALSE)
}
x <- matrix_of(read_text(paste0(qc,"intensities_qced.csv")))
fit_table(x,"differential_expression.csv")
if (decision$imputation != "none")
    fit_table(matrix_of(read_text(paste0(qc,"observed_log2.csv"))),"no_imputation.csv")
if (cfg$peptides) {
    suppressPackageStartupMessages(library(QFeatures, lib.loc=.Library))
    stopifnot(getRversion() == "4.3.2", packageVersion("QFeatures") == "1.12.0")
    writeLines(find.package("QFeatures"), paste0(out, "QFeatures_library.txt"))
    tab <- read_text("01_download/precursor_intensities.csv")
    tab <- tab[tab$feature_id %in% rownames(x),,drop=FALSE]
    y <- matrix_of(tab, 2)
    rownames(y) <- tab$precursor_id
    y[y==0] <- NA_real_
    se <- SummarizedExperiment(assays=list(intensity=log2(y)), rowData=DataFrame(group=tab$feature_id))
    obj <- QFeatures(list(precursors=se))
    obj <- aggregateFeatures(obj,i="precursors",fcol="group",name="proteins",
                             fun=function(a) apply(a,2,median,na.rm=TRUE))
    alt <- assay(obj[["proteins"]])
    stopifnot(identical(colnames(alt),m$sample_id), all(rownames(alt) %in% rownames(x)))
    alt <- alt[eligible(alt),,drop=FALSE]
    fit_table(censor(normalize(alt)),"qfeatures_limma.csv")
}
writeLines(capture.output(sessionInfo()),paste0(out,"R_session.txt"))
"""


def execute_r(run, command):
    proc = subprocess.run(["Rscript", "--vanilla", "-", command, str(ROOT / ".geo-qc/R-library")],
                          input=R_SCRIPT, text=True, capture_output=True, cwd=run)
    if proc.returncode:
        raise RuntimeError(f"R {command} failed. Check limma, statmod, jsonlite and QFeatures "
                           f"(for precursor data).\n{proc.stdout}\n{proc.stderr}")
    return proc.stderr.strip().splitlines()


def decision(run):
    q = run / Q
    emp = q / "qc_empirical.json"
    path = q / "qc_decision.json"
    dec = load(path)
    ts = datetime.fromisoformat(dec["timestamp_utc"].replace("Z", "+00:00"))
    require(ts.tzinfo and mtime(emp) < ts <= datetime.now(timezone.utc) and mtime(path) > mtime(emp),
            "QC decision must be dated after the empirical audit and cannot be future-dated")
    require(isinstance(dec["reason"], str) and len(dec["reason"].strip()) >= 40,
            "Give a reason citing the observed QC")
    require(dec["empirical_sha256"] == digest(emp), "Decision is for different QC evidence")
    f = dec["filter"]
    require(set(f) == {"min_completeness", "min_per_group"}
            and type(f["min_completeness"]) in (int, float) and 0 < f["min_completeness"] <= 1
            and type(f["min_per_group"]) is int and f["min_per_group"] >= 2, "Invalid completeness thresholds")
    require(type(dec.get("trend", False)) is bool, "trend must be boolean")
    require(dec["normalization"] in ("median_ratio", "median", "quantile") and dec["imputation"] in ("none", "left_censored"),
            "Choose median_ratio/median/quantile and none/left_censored explicitly")
    return dec


def check_sources(run):
    d, q = run / D, run / Q
    cfg = load(d / "proteomics_config.json")
    for name, sha in load(d / "manifest.json")["files"].items():
        require(Path(name).name == name and digest(d / name) == sha, f"Intake changed: {name}")
    for name, sha in load(q / "qc_empirical.json")["evidence_sha256"].items():
        require(digest(q / name) == sha, f"Empirical evidence changed: {name}")
    return cfg


def normalization_warning(method):
    if method == "quantile":
        return ("Quantile normalization can create rank-dependent shifts in unchanged proteins, "
                "especially on small panels or when changes cluster by intensity.")
    if method == "median":
        return ("Sample medians can shift when proteins cross the median, even with equal numbers "
                "of increases and decreases. Inspect offsets on a stable reference set.")
    return ""


def approve(run):
    d, q = run / D, run / Q
    require(not (q / "threshold_gate.json").exists(), "Already approved. Start another run to change QC")
    design = load(d / "design_gate.json")
    require(design["inputs"]["metadata"]["sha256"] == digest(d / "samples.csv")
            and design["inputs"]["counts"]["sha256"] == digest(d / RAW), "Stale intake design")
    preflight(run, "stage1")
    cfg = check_sources(run)
    dec = decision(run)
    save(q / "qc_thresholds.json", dec["filter"])
    warning = normalization_warning(dec["normalization"])
    if warning:
        print("QC warning:", warning)
        event(run, "qc-analyst", "warning", warning)
    execute_r(run, "approve-qc")
    register(run, cfg, approved=True)
    inputs = {p.name: p for p in (q / "qc_decision.json", q / "qc_empirical.json", q / "matrix_registry.json",
                                   q / "filter_audit.csv", q / "observed_log2.csv", q / MODEL,
                                   d / "manifest.json", d / "proteomics_config.json", d / RAW, run / "execution_plan.json")}
    gate(run, cfg, q / MODEL)
    gate(run, cfg, extra=inputs)
    preflight(run, "stage2")


def read_de(path):
    frame = pd.read_csv(path, dtype={"feature_id": str}, keep_default_na=False, float_precision="round_trip")
    require(frame.feature_id.is_unique and len(frame) and frame.pvalue.between(0, 1).all(),
            f"Malformed model result: {path.name}")
    bh = false_discovery_control(frame.pvalue.to_numpy(), method="bh")
    np.testing.assert_allclose(frame.padj, bh, rtol=1e-11, atol=0)
    return frame


def select_claims(de):
    return de.assign(magnitude=de.log2FoldChange.abs()).sort_values(
        ["padj", "magnitude", "feature_id"], ascending=[True, False, True]
    ).head(6)[["feature_id", "log2FoldChange", "lfcSE", "padj"]]


def model(run):
    d, q, out, rev = (run / name for name in (D, Q, OUT, REV))
    cfg = check_sources(run)
    dec = decision(run)
    preflight(run, "stage2")
    blockers = load_tier_a_blockers(run, "stage2", [])
    require(not blockers, f"Stale design or thresholds: {blockers}")
    design = load(d / "design_gate.json")
    registry = load(q / "matrix_registry.json")
    canonical = [record["path"] for record in registry["matrices"] if record.get("canonical")]
    require(canonical == [f"{Q}/{MODEL}"] and all(
        (record.get("modality"), record.get("unit_level"), record.get("unit_col")) ==
        ("proteomics", "donor", "unit") for record in (registry, design)),
        "Expected a donor-level proteomics registry and matching design")
    require(design["inputs"]["counts"]["sha256"] == digest(q / MODEL)
            and load(q / "qc_thresholds.json") == dec["filter"], "Model matrix or thresholds differ from approval")
    scripts = out / "scripts"
    scripts.mkdir(exist_ok=True)
    for name in ("run_proteomics.py", "proteomics_report.py", "validate_design.py", "stage_preflight.py",
                 "run_critic.py", "agent_events.py"):
        shutil.copy2(ROOT / "scripts" / name, scripts)
    (scripts / "02_proteomics_limma.R").write_text(R_SCRIPT)
    warnings = execute_r(run, "model")
    trend = dec.get("trend", False)
    warning = normalization_warning(dec["normalization"])
    if warning:
        warnings.append(warning)
    de = read_de(out / DE)
    proteins = table(q / MODEL, ",").feature_id
    require(de.feature_id.equals(proteins), "Model feature IDs differ from QC")
    select_claims(de).to_csv(out / "claims_table.csv", index=False)
    sens = {}
    for method, enabled in (("qfeatures_limma", cfg["peptides"]), ("no_imputation", dec["imputation"] != "none")):
        if enabled:
            alt = read_de(out / f"{method}.csv")
            both = de.merge(alt, on="feature_id", suffixes=("", "_alt"), validate="1:1")
            require(len(both) == len(alt) > 0, "Sensitivity comparison lacks matched groups")
            sens[method] = {"shared": len(both), "alt_bh_lt_005": int((alt.padj < .05).sum()),
                            "same_direction": int((np.sign(both.log2FoldChange) == np.sign(both.log2FoldChange_alt)).sum()),
                            "shared_bh_lt_005": int(((both.padj < .05) & (both.padj_alt < .05)).sum())}
    save(out / "sensitivity_summary.json", sens)
    units = load(d / "feasibility_report.json")["biological_units_per_condition"]
    reasons = small_sample_reasons(run, design)
    if de.residual_df.min() <= 3:
        reasons.append(f"minimum protein residual_df {int(de.residual_df.min())}")
    caveat = ""
    if reasons:
        counts = ", ".join(f"{name} ({count})" for name, count in units.items())
        caveat = (f"Small-sample caveat. The design has {design['residual_df']} residual degrees of freedom "
                  f"with biological units by condition of {counts}. The minimum residual degrees of freedom "
                  f"among fitted proteins is {int(de.residual_df.min())}. Effects and adjusted p-values are provisional.")
    contrast = [cfg["contrast"][k] for k in ("numerator", "denominator")]
    save(out / "runtime.json", {"model_warnings": warnings, "contrast": contrast, "design": cfg["design"],
         "python": sys.version, "numpy": np.__version__, "pandas": pd.__version__, "R": (out / "R_session.txt").read_text(),
         "engine": "limma eBayes robust=TRUE", "trend": trend, "imputation": dec["imputation"], "normalization": dec["normalization"]})
    summary = {"modality": "proteomics", "design": cfg["design"], "contrast": contrast, "samples": sum(units.values()),
               "biological_units_per_condition": units, "residual_df": design["residual_df"], "caveat": caveat,
               "trend": trend, "normalization_warning": warning,
               "features_source": load(q / "qc_empirical.json")["source_feature_count"], "features_tested": len(de),
               "features_fdr_lt_0_05": int((de.padj < .05).sum()), "sensitivity": sens}
    save(out / "analysis_summary.json", summary)
    (rev / "stage2_proposal.md").write_text(
        f"# {cfg['accession']} | Bulk proteomics\n\n{cfg['question']}\n\n"
        f"{contrast[0]} versus {contrast[1]}. Model {cfg['design']}, independent units {units}. "
        "Repeated units are fixed blocks. See run/01_download/manifest.json for exclusions, quantity and "
        "precursor/protein q-value evidence (both <= 0.01). Upstream cutoffs are export attestations where used. "
        f"See run/02_qc_and_prep/qc_decision.json for completeness and the empirical rationale. "
        f"Observed log2 values use {dec['normalization']} normalization and {dec['imputation']} imputation. "
        f"{warning} "
        "Intensity dependence cannot identify MAR or MNAR. Left-censoring, when selected, draws below each "
        "sample's first percentile using a half-normal of scale 0.3 SD (seed 1729). Single imputation ignores "
        "imputation uncertainty. Only observed-data full-rank groups with residual df enter the model.\n\n"
        f"limma moderated t, robust empirical Bayes (trend={trend}), BH across {len(de)} protein groups. "
        "mean_intensity is on the fitted log2 scale. See run/04_results/differential_expression.csv. "
        "The first six by BH, absolute effect descending, then ID are numerical examples only. "
        "Sensitivity fits have their own BH families. QFeatures, when supplied, takes per-sample median "
        f"log2 precursor intensity per group before the same normalization and limma fit. Checks: {sens}. "
        f"See run/04_results/runtime.json for warnings.\n\n{caveat}\n")
    save(out / "proteomics_audit.json", {"BH_recalculated": True, "matching_feature_ids": len(de),
         "source_hash": digest(d / "source.tsv"), "model_hash": digest(q / MODEL), "results_hash": digest(out / DE)})
    # Bind the actual results to the existing Tier A report so stale results stop before reviewer dispatch.
    refs = {f"model/{p.relative_to(out)}": p for p in out.rglob("*") if p.is_file()}
    refs["proposal"] = rev / "stage2_proposal.md"
    gate(run, cfg, q / MODEL, refs)
    preflight(run, "gate_a")


def critic(run, *args):
    subprocess.run([sys.executable, "-B", "scripts/run_critic.py", "--stage", "stage2",
                    "--run-dir", str(run), *args], cwd=ROOT, check=True, stdout=subprocess.DEVNULL)


def handoff(run, fixture=False):
    cfg = check_sources(run)
    require(fixture == cfg.get("fixture", False), "Fixture and production modes differ")
    critic(run, "--verify-approved", *(["--fixture"] if fixture else []))
    record = verify_gate(run, "stage2", fixture=fixture, project_root=ROOT)
    preflight(run, "stage5", fixture)
    decision(run)
    claims = select_claims(read_de(run / OUT / DE))
    require(claims.to_csv(index=False) == (run / OUT / "claims_table.csv").read_text(),
            "Stage 2 claims do not match model estimates")
    from proteomics_report import package
    package(run, cfg, record)


def phase(args):
    run = args.run_dir.resolve()
    name = args.command
    if name == "prepare":
        run.mkdir(parents=True, exist_ok=False)
    require(run.is_dir() and not (run / "final_handoff").exists(), "Missing run or already packaged")
    role = {"prepare": "gatekeeper-scout", "approve-qc": "qc-analyst",
            "model": "stat-modeler", "handoff": "handoff-compiler"}[name]
    event(run, role, "start", name)
    try:
        if name == "prepare":
            prepare(run, args)
            role = "qc-analyst"
        elif name == "approve-qc":
            approve(run)
        elif name == "model":
            model(run)
        else:
            handoff(run, args.fixture)
    except Exception as exc:
        event(run, role, "blocked", str(exc))
        raise
    event(run, role, "done", name)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--self-test", action="store_true", help="Synthetic offline workflow with mock reviewers")
    parser.add_argument("--keep-test-dir", type=Path, help="Keep self-test outputs in a fresh directory")
    parser.add_argument("--with-peptides", action="store_true", help="Also test permanent QFeatures and original normalization stress cases")
    sub = parser.add_subparsers(dest="command")
    for name in ("prepare", "approve-qc", "model", "handoff"):
        cmd = sub.add_parser(name)
        cmd.add_argument("--run-dir", type=Path, required=True)
        if name == "prepare":
            for key in ("config", "source", "samples", "prefilter", "peptides"):
                cmd.add_argument("--" + key, type=Path, required=key in ("config", "source", "samples"))
        if name == "handoff":
            cmd.add_argument("--fixture", action="store_true", help="TEST_PASS only, requires a fixture config")
    args = parser.parse_args()
    if args.self_test and not args.command:
        sys.path.insert(0, str(ROOT / "studies/proteomics"))
        from synthetic import exercise
        if args.keep_test_dir:
            args.keep_test_dir.mkdir(parents=True, exist_ok=False)
            exercise(args.keep_test_dir.resolve(), args.with_peptides)
        else:
            with tempfile.TemporaryDirectory(prefix="proteomics-") as tmp:
                exercise(Path(tmp), args.with_peptides)
    elif args.command and not (args.self_test or args.keep_test_dir or args.with_peptides):
        phase(args)
    else:
        parser.error("Choose a phase or --self-test")


if __name__ == "__main__":
    main()
