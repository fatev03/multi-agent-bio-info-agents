#!/usr/bin/env python3
"""Offline consensus-peak analysis. See .claude/agents/epigenomics-analyst.md."""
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
import pyarrow
import scipy
from scipy.stats import false_discovery_control

from agent_events import append as event
from run_critic import load_tier_a_blockers, sha256_file as digest, verify_gate
from stage_preflight import mtime, run_preflight, small_sample_reasons
from stats_diagnostics import acquisition_audit
from validate_design import validate

import data_forensics as integrity

ROOT = Path(__file__).resolve().parents[1]
D, Q, OUT, REV = "01_download", "02_qc_and_prep", "04_results", "05_review"
MODEL, DE = "peaks_qced.csv", "differential_expression.csv"
ASSAYS = ("bulk_atac", "chipseq", "cutandrun", "cutandtag")
COORD = ["chr", "start", "end"]
METHODS = ("TMM", "cyclic_loess", "background_tmm", "background_loess")

# Calibration and the CLI execute exactly the same R fitting function.
ENGINE = r"""
options(warn=2)
.libPaths(c(Sys.getenv("EPIGENOMICS_R_LIB"), .libPaths()))
suppressPackageStartupMessages(library(edgeR))
fit_peaks <- function(x, design, method, bins=NULL, need_se=TRUE) {
    stopifnot(identical(colnames(x), rownames(design)), all(colSums(x)>0),
              qr(design)$rank == ncol(design), nrow(design)>ncol(design))
    anchored <- startsWith(method, "background_")
    nonlinear <- method %in% c("cyclic_loess","background_loess")
    reference <- if (anchored) bins else x
    stopifnot(!is.null(reference), identical(colnames(reference), colnames(x)))
    # Place reference library sizes on the geometric mean scale of peak counts.
    lib <- colSums(reference) * calcNormFactors(reference, method="TMM")
    lib <- lib * exp(mean(log(colSums(x))) - mean(log(lib)))
    y <- DGEList(x, lib.size=lib)
    offsets <- matrix(log(lib), nrow(x), ncol(x), byrow=TRUE)
    if (nonlinear) {
        logcpm <- function(z) log2(sweep(z+0.5, 2, lib+1, "/") * 1e6)
        a <- logcpm(reference)
        delta <- a - normalizeCyclicLoess(a, method="fast")
        if (anchored) {
            # Interpolate bias from independent bins, holding the endpoints fixed.
            target <- rowMeans(logcpm(x))
            delta <- apply(delta, 2, function(d)
                approx(rowMeans(a), d, xout=target, rule=2, ties=mean)$y)
        }
        offsets <- offsets + log(2)*delta
        y$offset <- offsets
    }
    y <- estimateDisp(y, design, robust=TRUE)
    fit <- glmQLFit(y, design, robust=TRUE)
    k <- ncol(design)
    q <- glmQLFTest(fit, coef=k)$table
    se <- rep(NA_real_, nrow(x))
    if (need_se) {
        # Approximate QL Wald SE from expected NB information, in log2 units.
        # Regularize zero fitted means with the edgeR logFC prior count.
        mu <- pmax(fit$fitted.values, 0.125)
        w <- mu/(1 + mu*fit$dispersion)
        se <- vapply(seq_len(nrow(x)), function(i) {
            info <- crossprod(design, design*w[i,])
            sqrt(solve(info)[k,k]*fit$var.post[i])/log(2)
        }, numeric(1))
    }
    v <- voom(x, design, lib.size=lib,
              normalize.method=if (method=="cyclic_loess") "cyclicloess" else "none")
    # For bin-based loess use voom precision weights from the initial library scale.
    if (method=="background_loess") v$E <- v$E - delta
    vf <- eBayes(lmFit(v, design), robust=TRUE)
    result <- function(fc, err, p) data.frame(feature_id=rownames(x), log2FoldChange=fc,
        lfcSE=err, pvalue=p, padj=p.adjust(p,"BH"),
        baseMean=rowMeans(x*exp(mean(log(lib))-offsets)), row.names=NULL)
    list(primary=result(q$logFC, se, q$PValue),
         voom=result(vf$coefficients[,k], vf$stdev.unscaled[,k]*sqrt(vf$s2.post), vf$p.value[,k]),
         lib=lib, offsets=offsets)
}
"""

DRIVER = r"""
read_csv <- function(f) read.csv(f, check.names=FALSE, colClasses="character", na.strings=NULL)
counts <- function(f) {
    z <- read_csv(f)
    x <- as.matrix(z[,-1,drop=FALSE])
    rownames(x) <- z[[1]]
    storage.mode(x) <- "double"
    x
}
m <- read_csv("01_download/samples.csv")
cfg <- jsonlite::read_json("02_qc_and_prep/model_config.json", simplifyVector=TRUE)
m$condition <- factor(m$condition, levels=c(cfg$contrast$denominator,cfg$contrast$numerator))
design <- model.matrix(as.formula(cfg$design), data=m)
rownames(design) <- m$sample_id
stopifnot(nrow(design)-ncol(design)==cfg$residual_df)
x <- counts("02_qc_and_prep/peaks_qced.csv")
bins <- if (startsWith(cfg$normalization,"background_")) counts("02_qc_and_prep/bins.csv") else NULL
res <- fit_peaks(x, design, cfg$normalization, bins)
out <- "04_results/"
for (method in c("primary","voom"))
    write.csv(res[[method]], paste0(out,method,".csv"),row.names=FALSE)
write.csv(data.frame(sample_id=m$sample_id, effective_library_size=res$lib,
          min_log_offset=apply(res$offsets,2,min), max_log_offset=apply(res$offsets,2,max)),
          paste0(out,"normalization.csv"),row.names=FALSE)
writeLines(capture.output(sessionInfo()), paste0(out,"sessionInfo.txt"))
jsonlite::write_json(list(R=R.version.string,edgeR=as.character(packageVersion("edgeR")),
    limma=as.character(packageVersion("limma"))),paste0(out,"versions.json"),auto_unbox=TRUE)
"""


def execute(script, directory, *args):
    subprocess.run(["Rscript", "--vanilla", str(script), *map(str, args)], cwd=directory,
                   env={**os.environ, "EPIGENOMICS_R_LIB": str(ROOT / ".geo-qc/R-library")}, check=True)


def require(ok, message):
    if not ok:
        raise ValueError(message)


def load(path):
    return json.loads(path.read_text())


def save(path, data):
    path.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")


def table(path):
    if path.suffix == ".parquet":
        frame = pd.read_parquet(path, engine="pyarrow")
    else:
        require(path.suffix in (".csv", ".tsv"), "Expected CSV, TSV or Parquet")
        sep = "," if path.suffix == ".csv" else "\t"
        with path.open(encoding="utf-8-sig", newline="") as stream:
            header = next(csv.reader(stream, delimiter=sep), [])
        require(header and len(header) == len(set(header)), "Duplicate or missing headers")
        frame = pd.read_csv(path, sep=sep, dtype=str, keep_default_na=False)
    require(len(frame) and isinstance(frame.index, pd.RangeIndex) and frame.columns.is_unique
            and not frame.isna().any().any(), f"Empty, malformed or missing data in {path.name}")
    return frame


def labels(frame, keys):
    for k in keys:
        v = frame[k].astype(str)
        require((v == v.str.strip()).all() and not v.str.lower().isin(["", "na", "nan", "null", "none"]).any()
                and not v.str.contains(r"""["'`\r\n\t]""").any(), f"Invalid {k}")
        frame[k] = v


def numeric(frame, keys, integer=False):
    for key in keys:
        v = pd.to_numeric(frame[key], errors="raise")
        require(v.dtype.kind in "iuf" and np.isfinite(v).all() and (v >= 0).all(), f"Invalid {key}")
        if integer:
            require((v <= 2**53-1).all() and (v == np.floor(v)).all(), f"Expected integral {key}")
            v = v.astype("int64")
        frame[key] = v


def intervals(frame):
    labels(frame, ["chr"])
    numeric(frame, ["start", "end"], True)
    require((frame.start < frame.end).all(), "Expected zero-based, half-open intervals")


def overlaps(peaks, bed):
    """For every peak find the furthest blacklist end among intervals starting before its end."""
    hit = pd.Series(False, index=peaks.index)
    mask = pd.read_csv(bed, sep="\t", header=None, usecols=[0, 1, 2], dtype=str,
                       comment="#", keep_default_na=False)
    mask.columns = COORD
    intervals(mask)
    require(set(mask.chr) & set(peaks.chr), "No matching blacklist chromosome names, check assembly")
    for chrom, group in mask.groupby("chr"):
        group = group.sort_values("start")
        part = peaks.loc[peaks.chr == chrom]
        k = np.searchsorted(group.start.to_numpy(), part.end.to_numpy(), side="left")
        hit.loc[part.index] = np.r_[0, group.end.cummax().to_numpy()][k] > part.start.to_numpy()
    return hit


def intake(args):
    cfg = load(args.config)
    assay = cfg.get("assay", cfg.get("modality"))
    require(assay in ASSAYS, f"Choose assay from {ASSAYS}")
    question = cfg.get("study_question", cfg.get("question"))
    require(isinstance(question, str) and question.strip(), "Supply study_question")
    require(re.fullmatch(r"[a-zA-Z0-9_.-]+", cfg["accession"]) and type(cfg["ncbi_taxon_id"]) is int
            and cfg["ncbi_taxon_id"] > 0, "Invalid accession or taxon")
    cfg.update(assay=assay, study_question=question, modality="bulk_atac",
               estimand_scope=cfg.get("estimand_scope", "associational"))
    require(cfg["estimand_scope"] in ("associational", "descriptive_fixed_order", "descriptive"),
            "Unsupported estimand scope")
    require(type(cfg.get("fixture", False)) is bool, "Invalid fixture")
    meta = table(args.samples)
    metrics = table(args.metrics)
    for frame in (meta, metrics):
        labels(frame, ["sample_id"])
        require(frame.sample_id.is_unique, "Duplicate sample")
    require(set(meta.sample_id) == set(metrics.sample_id), "QC sample mismatch")
    for k in ("batch", "acquisition_order", "injection_timestamp"):
        if k in metrics:
            supplied = metrics.set_index("sample_id").loc[meta.sample_id, k].astype(str).to_numpy()
            require(k not in meta or (meta[k].astype(str) == supplied).all(), f"Conflicting {k}")
            meta[k] = supplied
    labels(meta, ["condition", "donor"] + (["batch"] if "batch" in meta else []))
    require(not meta.duplicated(["condition", "donor"]).any(), "Combine technical replicates before intake")
    c = cfg["contrast"]
    require(set(c) == {"numerator", "denominator"} and len(set(c.values())) == 2
            and set(meta.condition) == set(c.values()), "Specify exactly two observed conditions")
    ids = meta.sample_id.tolist()
    require(not set(ids) & set(COORD + ["peak_id", "blacklist", "bin_id", "feature_id"]), "Reserved sample ID")
    peaks = table(args.source)
    require(set(peaks) - {"blacklist"} == set(COORD + ["peak_id"] + ids), "Counts and samples differ")
    labels(peaks, ["peak_id"])
    intervals(peaks)
    require(peaks.peak_id.is_unique and not peaks.duplicated(COORD).any() and not peaks.peak_id.isin(ids).any(),
            "Ambiguous peak coordinates or IDs")
    numeric(peaks, ids, True)
    require((peaks[ids].sum() > 0).all(), "Empty library")
    cfg["blacklist_audited"] = "blacklist" in peaks or bool(args.blacklist)
    if "blacklist" in peaks:
        flag = peaks.blacklist.astype(str).str.lower().map({"true": True, "false": False, "0": False, "1": True})
        require(flag.notna().all(), "Invalid blacklist flag")
        peaks["blacklist"] = flag
    else:
        peaks["blacklist"] = False
    if args.blacklist:
        peaks["blacklist"] |= overlaps(peaks, args.blacklist)
    bins = None
    if args.background:
        bins = table(args.background)
        require(set(bins) == set(ids + ["bin_id"]) and len(bins) >= 2, "Background bin sample mismatch")
        labels(bins, ["bin_id"])
        numeric(bins, ids, True)
        require(bins.bin_id.is_unique and (bins[ids].sum() > 0).all(), "Invalid background bins")
    return cfg, meta, peaks, metrics.set_index("sample_id").loc[ids], bins


METRIC_NAMES = {k: k for k in ("frip", "nsc", "rsc", "tss_enrichment", "mt_fraction", "blacklist_fraction",
                              "nfr_fraction", "mono_fraction")} | {"mitochondrial_fraction": "mt_fraction"}


def canonical_metrics(metrics):
    """Map supported QC headers to one spelling, ignoring case. Intake and exclusion checks share this."""
    metrics = metrics.rename(columns=lambda name: METRIC_NAMES.get(str(name).lower(), name))
    require(metrics.columns.is_unique, "Duplicate metric")
    return metrics


def qc_metrics(metrics, fragments, assay):
    metrics = canonical_metrics(metrics)
    hist = None
    spacing = {}
    if fragments:
        hist = table(fragments)
        labels(hist, ["sample_id"])
        numeric(hist, ["length_bp", "count"], True)
        require(set(hist.sample_id) == set(metrics.index) and (hist.length_bp > 0).all(), "Invalid fragment IDs or lengths")
        total = hist.groupby("sample_id")["count"].transform("sum")
        require((total > 0).all(), "Empty fragment histogram")
        hist["fraction"] = hist["count"] / total
        for key, mask in (("nfr_fraction", hist.length_bp < 100),
                          ("mono_fraction", hist.length_bp.between(180, 247))):
            metrics[key] = hist.fraction.where(mask, 0).groupby(hist.sample_id).sum()
        # Descriptive spacing only. A window maximum need not be a periodic peak.
        for sid, group in hist.groupby("sample_id"):
            curve = group.groupby("length_bp")["count"].sum()
            mono, di = curve.loc[180:247], curve.loc[360:494]
            if mono.sum() and di.sum():
                spacing[sid] = int(di.idxmax() - mono.idxmax())
    fractions = ["frip", "mt_fraction", "blacklist_fraction", "nfr_fraction", "mono_fraction"]
    numeric(metrics, fractions + ["tss_enrichment", "nsc"])
    metrics["rsc"] = pd.to_numeric(metrics.rsc, errors="raise")
    require(np.isfinite(metrics.rsc).all() and (metrics[fractions] <= 1).all().all()
            and (metrics.nfr_fraction + metrics.mono_fraction <= 1+1e-10).all(), "Invalid QC fractions or RSC")
    records = []
    for sid, v in metrics.iterrows():
        flags = []
        if assay == "bulk_atac" and v.tss_enrichment < 6:
            flags.append("low_TSS")
        if v.frip < .15:
            flags.append("low_FRiP")
        if v.nsc < 1.05:
            flags.append("low_NSC")
        if v.rsc < .8:
            flags.append("low_RSC")
        records.append(dict(sample_id=sid, flags=flags, **{k: float(v[k]) for k in fractions + ["tss_enrichment", "nsc", "rsc"]},
                            strong_TSS=bool(v.tss_enrichment > 10) if assay == "bulk_atac" else None,
                            good_FRiP=bool(v.frip > .30),
                            mono_di_mode_spacing_bp=spacing.get(sid),
                            nfr_to_mono=float(v.nfr_fraction/v.mono_fraction) if v.mono_fraction else None))
    return records, hist


def preflight(run, stage, fixture=False):
    report = run_preflight(run, stage, fixture=fixture)
    (run / ".preflight").mkdir(exist_ok=True)
    save(run / ".preflight" / f"{stage}.json", report)
    require(report["status"] == "PASS", str(report["errors"]))
    if not fixture:
        for warning in report["warnings"]:
            print(f"{stage} warning: {warning}", file=sys.stderr)
    return report


def bind(path, sources):
    return {key: {"path": os.path.relpath(src, path.parent), "sha256": digest(src)}
            for key, src in sources.items()}


def design(cfg, matrix, metadata, meta):
    units = meta.groupby("condition").donor.nunique().to_dict()
    require(len(units) == 2 and min(units.values()) >= 2, "Need two donors per condition")
    paired = not meta.donor.is_unique
    batch = "batch" in meta and meta.batch.nunique() > 1
    terms = (["donor"] if paired else []) + (["batch"] if batch else []) + ["condition"]
    code, report = validate(matrix, metadata, "sample_id", "condition", "batch" if batch else None,
                            donor_col="donor" if paired else None, modality="bulk_atac", unit_col="donor",
                            **cfg["contrast"])
    require(code == 0, f"Blocked design {report['errors']}")
    report.update(biological_units_per_condition=units, design="~ " + " + ".join(terms),
                  acquisition_order=acquisition_audit(meta, cfg["contrast"]))
    return report


def publish(run, cfg, meta, matrix, gate, excluded):
    d = run / D
    meta.to_csv(d / "samples.csv", index=False)
    save(d / "manifest.json", {"included": meta.to_dict("records"), "excluded": excluded,
                               "intake_sha256": digest(d / "intake_manifest.json"),
                               "samples_sha256": digest(d / "samples.csv")})
    save(d / "feasibility_report.json", {"verdict": "GO_WITH_CAVEATS",
         "biological_units_per_condition": gate["biological_units_per_condition"], "question": cfg["study_question"]})
    save(run / "execution_plan.json", {**(integrity.vg.read_json(run/integrity.PLAN) or {}), "runner": "scripts/run_epigenomics.py", "assay_id": cfg["accession"],
         "fixture": cfg.get("fixture", False), "design": gate["design"], **{k: cfg[k] for k in ("modality", "assay", "ncbi_taxon_id", "study_question",
                                                           "estimand_scope", "contrast")}})
    path = d / "design_gate.json"
    gate["inputs"] = bind(path, {"counts": matrix, "metadata": d / "samples.csv",
                                 "manifest": d / "manifest.json", "intake": d / "intake_manifest.json",
                                 "empirical": run / Q / "qc_empirical.json"})
    save(path, gate)
    preflight(run, "stage1")


def prepare(run, args):
    from epigenomics_report import plots

    d, q = run / D, run / Q
    d.mkdir()
    q.mkdir()
    cfg = load(args.config)
    integrity.preregister(run, "peaks", cfg.get("filter"), cfg.get("exclude_samples"))
    cfg, meta, peaks, metrics, bins = intake(args)
    records, hist = qc_metrics(metrics, args.fragments, cfg["assay"])
    ids = meta.sample_id.tolist()
    x = peaks.set_index("peak_id")[ids]
    for row, sample in zip(records, meta.to_dict("records"), strict=True):
        require(row["sample_id"] == sample["sample_id"], "QC order mismatch")
        row.update({k: sample[k] for k in ("donor", "condition", "batch", "acquisition_order", "injection_timestamp")
                    if k in sample})
        row["counts_in_regions"] = int(x[row["sample_id"]].sum())
    x.to_csv(d / "counts.csv")
    meta.to_csv(d / "intake_samples.csv", index=False)
    peaks[["peak_id", *COORD, "blacklist"]].to_csv(d / "regions.csv", index=False)
    if bins is not None:
        bins[["bin_id", *ids]].to_csv(d / "background.csv", index=False)
    save(d / "config.json", cfg)
    for name in ("source", "samples", "metrics", "blacklist", "fragments", "config", "background"):
        path = getattr(args, name)
        if path:
            shutil.copyfile(path, d / ("original_" + name + path.suffix))
    save(d / "intake_manifest.json", {p.name: digest(p) for p in sorted(d.iterdir())})
    gate = design(cfg, d / "counts.csv", d / "intake_samples.csv", meta)
    pd.DataFrame({"feature_id": x.index, "na_fraction": 0., "zero_fraction": (x == 0).mean(axis=1),
                  "blacklist": peaks.blacklist.to_numpy()}).to_csv(q / "zero_audit.csv", index=False)
    plots(q, x, meta, records, hist)
    save(q / "qc_empirical.json", {"source_feature_count": len(peaks), "assay": cfg["assay"],
         "samples": records, "acquisition_order": gate["acquisition_order"],
         "blacklist_audited": cfg["blacklist_audited"],
         "blacklist_overlap": int(peaks.blacklist.sum()) if cfg["blacklist_audited"] else None,
         "fragment_source": "histogram" if hist is not None else "supplied fractions",
         "evidence_sha256": {p.name: digest(p) for p in sorted(q.iterdir())}})
    publish(run, cfg, meta, d / "counts.csv", gate, {})


def exclusions(dec):
    items = dec.get("exclude_samples", {})
    if isinstance(items, dict):
        items = [{"sample_id": k, "reason": v} for k, v in items.items()]
    require(isinstance(items, list), "Invalid exclusions")
    result = {}
    for item in items:
        if isinstance(item, str):
            item = {"sample_id": item, "reason": dec.get("exclusion_reason")}
        require(isinstance(item, dict), "Invalid exclusion")
        key, reason = item.get("sample_id"), item.get("reason")
        require(isinstance(key, str) and key not in result and isinstance(reason, str)
                and reason.strip().lower() not in ("", "na", "n/a", "none", "null", "nan"),
                "Each exclusion requires a sample and written reason")
        result[key] = reason.strip()
    return result


def verify_files(folder, hashes):
    for name, sha in hashes.items():
        require(Path(name).name == name and digest(folder / name) == sha, f"Changed evidence {name}")


def approve(run):
    d, q = run / D, run / Q
    require(not (q / "threshold_gate.json").exists(), "Already approved")
    gate = load(d / "design_gate.json")
    for item in gate["inputs"].values():
        require(digest(d / item["path"]) == item["sha256"], "Intake changed")
    verify_files(d, load(d / "intake_manifest.json"))
    emp = load(q / "qc_empirical.json")
    verify_files(q, emp["evidence_sha256"])
    dec = load(q / "qc_decision.json")
    ts = datetime.fromisoformat(dec["timestamp_utc"])
    require(ts.tzinfo and mtime(q / "qc_empirical.json") <= ts <= datetime.now(timezone.utc)
            and isinstance(dec.get("reason"), str) and len(dec["reason"].strip()) >= 40,
            "QC decision needs a current timestamp and empirical rationale")
    method = dec["normalization"]
    require(method in METHODS, f"Choose normalization from {METHODS}")
    cfg = load(d / "config.json")
    excluded = exclusions(dec)
    require(dec["filter"] == cfg["filter"], "Filter differs from intake policy")
    meta = table(d / "intake_samples.csv")
    require(set(excluded) <= set(meta.sample_id), "Unknown excluded sample")
    meta = meta.loc[~meta.sample_id.isin(excluded)].reset_index(drop=True)
    ids = meta.sample_id.tolist()
    filters = dec["filter"]
    require(set(filters) == {"min_count", "min_samples"} and all(type(v) is int and v > 0 for v in filters.values())
            and filters["min_samples"] <= len(ids), "Invalid count filter")
    regions = table(d / "regions.csv")
    x = table(d / "counts.csv").set_index("peak_id")[ids].astype("int64")
    require(x.index.equals(pd.Index(regions.peak_id)), "Coordinate order mismatch")
    low = (x >= filters["min_count"]).sum(axis=1) < filters["min_samples"]
    black = regions.blacklist.eq("True").to_numpy()
    regions["reason"] = np.select([black, low], ["blacklist", "low_count"], default="kept")
    x = x.loc[~black & ~low]
    require(len(x) >= 2 and (x.sum() > 0).all(), "Insufficient peaks or empty retained library")
    if method.startswith("background_"):
        require((d / "background.csv").exists(), "Supply independent background bins at intake")
        bins = table(d / "background.csv")[["bin_id", *ids]]
    with tempfile.TemporaryDirectory(dir=q) as temp:
        path = Path(temp)
        x.to_csv(path / MODEL)
        meta.to_csv(path / "samples.csv", index=False)
        gate = design(cfg, path / MODEL, path / "samples.csv", meta)
        integrity.register(run, "peaks", filters, excluded)
        if method.startswith("background_"):
            bins.to_csv(q / "bins.csv", index=False)
        (path / MODEL).replace(q / MODEL)
    regions.to_csv(q / "filter_audit.csv", index=False)
    cfg.update(normalization=method, design=gate["design"], residual_df=gate["residual_df"])
    save(q / "model_config.json", cfg)
    save(q / "qc_thresholds.json", filters)
    source = next(d.glob("original_source.*"))
    inputs = [{"path": f"{D}/{source.name}", "scale": "consensus region counts", "canonical": False,
               "permitted_use": "source replay", "format": source.suffix[1:], "sha256": digest(source)}]
    if method.startswith("background_"):
        inputs.append({"path": f"{Q}/bins.csv", "scale": "background counts", "canonical": False,
                       "permitted_use": "normalization only", "format": "csv", "sha256": digest(q / "bins.csv")})
    save(q / "matrix_registry.json", {"modality": "bulk_atac", "unit_col": "donor", "unit_level": "donor",
         "matrices": inputs + [{"path": f"{Q}/{MODEL}", "scale": "raw integer fragment counts", "canonical": True,
                       "permitted_use": "edgeR QL and limma-voom", "format": "csv", "n_obs": len(ids),
                       "n_vars": len(x), "sha256": digest(q / MODEL)}]})
    publish(run, cfg, meta, q / MODEL, gate, excluded)
    integrity.declare_bulk(run, d / "counts.csv", q / MODEL, excluded)
    thresholds = q / "qc_thresholds.json"
    code, report = validate(None, None, "sample_id", "condition", None, thresholds)
    require(not code, str(report["errors"]))
    path = q / "threshold_gate.json"
    refs = {str(p.relative_to(run)): p for folder in (q, d) for p in folder.iterdir()
            if p.is_file() and p.name != "design_gate.json"}
    report["inputs"] = bind(path, {**refs, "thresholds": thresholds, "plan": run / "execution_plan.json"})
    save(path, report)
    preflight(run, "stage2")


def read_fit(path, coords):
    fit = pd.read_csv(path, dtype={"feature_id": str}, keep_default_na=False, float_precision="round_trip")
    require(fit.feature_id.tolist() == coords.peak_id.tolist() and fit.pvalue.between(0, 1).all()
            and np.isfinite(fit.iloc[:, 1:]).all().all() and (fit.lfcSE > 0).all(), "Invalid model output")
    np.testing.assert_allclose(fit.padj, false_discovery_control(fit.pvalue), rtol=1e-10, atol=0)
    return pd.concat([fit[["feature_id"]], coords[COORD], fit.iloc[:, 1:]], axis=1)


def model(run):
    with integrity.attempt(run):
        _model(run)
    d, out = run / D, run / OUT
    gate = load(d / "design_gate.json")
    path = run / REV / "stage2_proposal.md"
    integrity.disclose(run, path)
    refs = {f"model/{p.relative_to(out)}": p for p in out.rglob("*") if p.is_file()}
    gate["inputs"].update(bind(d / "design_gate.json", {**refs, "proposal": path}))
    save(d / "design_gate.json", gate)
    preflight(run, "gate_a")


def _model(run):
    from epigenomics_report import proposal

    d, q, out, rev = (run / name for name in (D, Q, OUT, REV))
    preflight(run, "stage2")
    blockers = load_tier_a_blockers(run, "stage2", [])
    require(not blockers, f"Stale inputs {blockers}")
    gate = load(d / "design_gate.json")
    cfg = load(q / "model_config.json")
    require(gate["inputs"]["counts"]["sha256"] == digest(q / MODEL), "Design matrix changed")
    require(not (rev / "stage2_proposal.md").exists(), "Already modeled")
    scripts = out / "scripts"
    scripts.mkdir(parents=True, exist_ok=True)
    rev.mkdir(exist_ok=True)
    for name in ("run_epigenomics.py", "epigenomics_report.py", "validate_design.py",
                 "stage_preflight.py", "stats_diagnostics.py", "run_critic.py", "visual_gate.py", "gate_verify.py"):
        shutil.copyfile(ROOT / "scripts" / name, scripts / name)
    script = scripts / "model.R"
    script.write_text(ENGINE + DRIVER)
    execute(script, run)
    audit = table(q / "filter_audit.csv")
    coords = audit.loc[audit.reason == "kept"].reset_index(drop=True)
    de = read_fit(out / "primary.csv", coords)
    alt = read_fit(out / "voom.csv", coords)
    de.to_csv(out / DE, index=False)
    alt.to_csv(out / "limma_voom.csv", index=False)
    claims = de.assign(magnitude=de.log2FoldChange.abs()).sort_values(
        ["padj", "magnitude", "feature_id"], ascending=[True, False, True]).head(6)
    claims.drop(columns="magnitude").to_csv(out / "claims_table.csv", index=False)
    attrition = {"input": len(audit), "blacklist": int((audit.reason == "blacklist").sum()),
                 "low_count": int((audit.reason == "low_count").sum()), "modeled": len(de),
                 "post_filter_exclusions": len(coords)-len(de)}
    save(out / "model_attrition.json", attrition)
    a, b = de.padj < .05, alt.padj < .05
    sensitivity = {"primary_hits": int(a.sum()), "voom_hits": int(b.sum()), "shared_hits": int((a & b).sum()),
                   "direction_concordance": float((np.sign(de.log2FoldChange) == np.sign(alt.log2FoldChange)).mean())}
    save(out / "sensitivity_summary.json", sensitivity)
    emp = load(q / "qc_empirical.json")
    reasons = small_sample_reasons(run, gate)
    summary = {"features_tested":len(de), "assay": cfg["assay"], "normalization": cfg["normalization"], "attrition": attrition,
               "sensitivity": sensitivity, "biological_units_per_condition": gate["biological_units_per_condition"],
               "acquisition_order": gate["acquisition_order"], "excluded": load(d / "manifest.json")["excluded"],
               "residual_df": gate["residual_df"], "blacklist_audited": emp["blacklist_audited"],
               "caveat": (f"Small-sample caveat. The design has {gate['residual_df']} residual degrees of freedom. "
                          "Dispersion estimates and adjusted p-values are provisional." if reasons else "")}
    save(out / "analysis_summary.json", summary)
    save(out / "runtime.json", {**load(out / "versions.json"), "python": sys.version.split()[0],
         "numpy": np.__version__, "pandas": pd.__version__, "scipy": scipy.__version__,
         "pyarrow": pyarrow.__version__, "model_warnings": [], "normalization": cfg["normalization"],
         "model_sha256": digest(q / MODEL), "residual_df": gate["residual_df"], "BH_recalculated": True})
    path = rev / "stage2_proposal.md"
    path.write_text(proposal(cfg, summary, emp))


def critic(run, *args):
    proc = subprocess.run([sys.executable, "-B", "scripts/run_critic.py", "--stage", "stage2",
                           "--run-dir", str(run), *args], cwd=ROOT, capture_output=True, text=True)
    require(proc.returncode == 0, proc.stderr or proc.stdout)


def handoff(run, fixture=False):
    cfg = load(run / Q / "model_config.json")
    require(fixture == cfg.get("fixture", False), "Fixture and production modes differ")
    critic(run, "--verify-approved", *(["--fixture"] if fixture else []))
    record = verify_gate(run, "stage2", fixture=fixture, project_root=ROOT)
    preflight(run, "stage5", fixture)
    require(digest(ROOT / "scripts/epigenomics_report.py") == digest(run / OUT / "scripts/epigenomics_report.py"),
            "Report renderer changed since review")
    from epigenomics_report import package
    with tempfile.TemporaryDirectory(dir=run) as temp:
        folder = Path(temp) / "handoff"
        folder.mkdir()
        package(run, folder, cfg, record)          # seals final_handoff/ (visual_gate.seal_handoff)


def phase(args):
    run = args.run_dir.resolve()
    name = args.command
    if name == "prepare":
        run.mkdir(parents=True, exist_ok=False)
    require(run.is_dir() and not (run / "final_handoff").exists(), "Run missing or already packaged")
    role = {"prepare": "gatekeeper-scout", "approve-qc": "qc-analyst",
            "model": "stat-modeler", "handoff": "handoff-compiler"}[name]
    event(run, role, "start", name)
    try:
        if name == "prepare":
            prepare(run, args)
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
    parser.add_argument("--self-test", action="store_true")
    parser.add_argument("--keep-test-dir", type=Path)
    sub = parser.add_subparsers(dest="command")
    for name in ("prepare", "approve-qc", "model", "handoff"):
        cmd = sub.add_parser(name)
        cmd.add_argument("--run-dir", type=Path, required=True)
        if name == "prepare":
            for key in ("config", "source", "samples", "metrics", "blacklist", "fragments", "background"):
                cmd.add_argument("--" + key, type=Path, required=key in ("config", "source", "samples", "metrics"))
        if name == "handoff":
            cmd.add_argument("--fixture", action="store_true")
    args = parser.parse_args()
    if args.self_test and not args.command:
        sys.path.insert(0, str(ROOT / "studies/epigenomics"))
        from synthetic import exercise
        from test_anchors import isolated_anchors
        with isolated_anchors():
            if args.keep_test_dir:
                args.keep_test_dir.mkdir(parents=True, exist_ok=False)
                exercise(args.keep_test_dir.resolve())
            else:
                with tempfile.TemporaryDirectory(prefix="epigenomics-") as tmp:
                    exercise(Path(tmp))
    elif args.command and not args.self_test and not args.keep_test_dir:
        phase(args)
    else:
        parser.error("Choose a phase or --self-test")


if __name__ == "__main__":
    main()
