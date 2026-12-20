#!/usr/bin/env python3
"""Stage 3 integration for verified parents. See studies/integration/README.md."""
import argparse
from datetime import datetime, timezone
from importlib.metadata import version, PackageNotFoundError
from itertools import combinations
from functools import lru_cache
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control, spearmanr

import data_forensics as integrity

from agent_events import append as event
from run_critic import verify_gate
from stage_preflight import mtime, run_preflight
import stats_diagnostics as stats
import validate_integration as vi

ROOT = vi.ROOT
H, O, V = "02_harmonization", "04_results", "05_review"
LOCK = "harmonized_manifest_locked.json"
AUDIT = "integration_audit.json"
DECISION = "integration_decision.json"
PAIRED = ("B1", "B2")
NO_POOL = "NO_STATISTICAL_POOLING"


def require(ok, message):
    if not ok:
        raise ValueError(message)


def read(path):
    return json.loads(path.read_text())


def save(path, data):
    path.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")


def parent(entry):
    return vi.resolve_run(entry, ROOT)


def validate_manifest(run, fixture, publish=False):
    """Only the validator writes the Tier A gate. Subsequent phases recheck it in memory."""
    manifest = read(run/vi.MANIFEST_REL)
    problems = vi.schema_errors(manifest)
    require(not problems, str(problems))
    entries = manifest["upstream_runs"]
    for entry in entries:
        base = parent(entry)
        require((base/entry["primary_table"]).resolve().is_relative_to(base), "Table outside its parent")
        require(entry["assay_id"] not in (".", ".."), "Unsafe assay ID")
    if publish:
        cmd = [sys.executable, "-B", "scripts/validate_integration.py", "--run-dir", run, "--check-engine"]
        proc = subprocess.run(cmd + (["--fixture"] if fixture else []), cwd=ROOT, text=True, capture_output=True)
        require(proc.returncode == 0, proc.stderr or proc.stdout)
        report = read(run/vi.GATE_REL)
    else:
        report = vi.validate(run, ROOT, fixture, check_engine=True)
    require(report["status"] == "PASS", "; ".join(report["errors"]))
    regime = manifest["regime"]
    require(regime in ("A", *PAIRED, "C"), f"Unsupported model regime {regime}")
    if regime in PAIRED:
        require(manifest["container"] == "MultiAssayExperiment", "Matched models require MultiAssayExperiment")
        if regime == "B1":
            require(manifest["engine"] == "MOFA2", "Declare the R MOFA2 engine")
    sets = []
    for e in entries:
        base = parent(e)
        gate = read(base/"01_download/design_gate.json")
        evidence = read(base/e["stage2_gate_file"].replace("critic_gate_", "evidence_manifest_"))
        approved = {i["path"] for i in evidence["files"]}
        for name in ("01_download/samples.csv", "04_results/fdr_audit.csv", "04_results/wnn_weights.csv"):
            if (base/name).exists():
                require("run/"+name in approved, f"{name} outside Gate A evidence")
        units, col = vi.unit_ids(base, e)
        unit = gate.get("unit_col") or gate.get("donor_col")
        require(col not in ("condition", "batch", "cell_id") and (not unit or unit == col),
                f"Incorrect biological unit column {col} for {e['assay_id']}")
        require(units and (not e.get("unit_column") or col == e["unit_column"]), "Unverifiable unit column")
        require(all(u.strip() == u and u.lower() not in ("", "na", "null", "none", "nan") for u in units),
                "Missing or malformed donor IDs")
        if regime in PAIRED:
            require(col != "sample_id" or e.get("unit_column") == col, "Declare the biological unit explicitly")
        if regime == "A":
            require(not any(units & other for other in sets), "Regime A requires pairwise donor independence")
        sets.append(units)
    overlap = set.intersection(*sets)
    declared = manifest["donor_overlap_audit"]
    require(len(overlap) == declared["n_shared_units"], "Incorrect overlap count")
    if "shared_units" in declared:
        require(sorted(declared["shared_units"]) == sorted(overlap), "Incorrect shared donor IDs")
    return report


def effects(entry, meta=True):
    """Reconstruct eligibility per feature, including every flag, not just validator examples."""
    base = parent(entry)
    path = base/entry["primary_table"]
    table = stats.table(path, metadata=True)
    id_col = "feature_id" if "feature_id" in table else table.columns[0]
    table.index = stats.ids(table[id_col], "feature IDs").rename("feature_id")
    rule = entry.get("row_eligibility", {})
    def numeric(name):
        require(name in table, f"Missing required effect-table column {name}")
        return pd.to_numeric(table[name], errors="coerce").astype(float)

    result = pd.DataFrame({"effect": numeric(entry.get("effect_column", "log2FoldChange"))})
    reasons = pd.Series("eligible", index=table.index)
    reasons[~np.isfinite(result.effect)] = "invalid_effect"
    if meta:
        result["se"] = numeric(entry.get("se_column", "lfcSE"))
        reasons[~np.isfinite(result.se) | (result.se <= 0)] = "invalid_se"
    flagged = pd.Series(False, index=table.index)
    if "pvalue" in table:
        p = numeric("pvalue")
        flagged = ~p.between(0, 1)
        reasons[flagged] = "withheld_p"
    audit_path = base/O/"fdr_audit.csv"
    if audit_path.is_file():
        fdr = stats.table(audit_path, metadata=True)
        fdr.index = stats.ids(fdr.feature_id, "FDR audit IDs")
        reason = fdr.eligibility_reason.str.strip().reindex(table.index)
        excluded = reason.notna() & reason.ne("eligible")
        flagged |= excluded
        reasons[excluded] = reason[excluded].replace("", "empty_audit_reason")
    if meta and (flagged & np.isfinite(result).all(axis=1)).any():
        require(rule.get("exclude_influence_flagged") is True, "Missing row_eligibility.exclude_influence_flagged")
    for col in rule.get("require_finite_columns", []):
        reasons[(reasons == "eligible") & ~np.isfinite(numeric(col))] = "nonfinite_"+col
    return result.loc[reasons == "eligible"], reasons


def check_plan(plan, regime, codes):
    require(plan["regime"] == regime, "Wrong regime")
    require(isinstance(plan.get("reason"), str) and len(plan["reason"].strip()) >= 40, "Explain the reviewed plan")
    expected = "equal_variance" if regime in PAIRED else "none"
    require(plan["view_scaling"] == expected, f"Expected view_scaling {expected}")
    if regime in PAIRED:
        require(plan["feature_selection"] in ("top_variance", "all_variable"), "Choose a variance-based rule")
        if plan["feature_selection"] == "top_variance":
            require(type(plan.get("max_features")) is int and plan["max_features"] >= 2, "Invalid max_features")
        require(type(plan.get("components", 2)) is int and plan.get("components", 2) >= 1, "Invalid components")
    else:
        require(plan["feature_selection"] == "eligible_intersection", "Require eligible_intersection")
    acknowledged = plan.get("acknowledged_caveats", [])
    require(isinstance(acknowledged, list) and all(isinstance(s, str) for s in acknowledged),
            "acknowledged_caveats must be a list of codes")
    missing = sorted(set(codes)-set(acknowledged))
    require(not missing, f"Acknowledge {missing}")


def run_r(code, cwd, *args):
    env = dict(os.environ, RETICULATE_PYTHON=str(ROOT/".venv/bin/python"),
               RETICULATE_USE_MANAGED_VENV="no", OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
               VECLIB_MAXIMUM_THREADS="1", PYTHONHASHSEED="0", PYTHONDONTWRITEBYTECODE="1")
    cmd = ["Rscript", "--vanilla", *(["-e", code] if isinstance(code, str) else [code]), *args]
    p = subprocess.run(cmd, cwd=cwd, env=env, text=True, capture_output=True)
    require(p.returncode == 0, f"R failed\n{p.stdout[-1500:]}\n{p.stderr[-3000:]}")
    return p


@lru_cache(maxsize=1)
def capabilities():
    code = r"""
    packages <- c("metafor","MultiAssayExperiment","MOFA2","mixOmics","Seurat","reticulate")
    versions <- setNames(lapply(packages, function(p)
        if(length(find.package(p, quiet=TRUE))) as.character(packageVersion(p)) else NULL),packages)
    backend <- tryCatch({
        stopifnot(!is.null(versions$MOFA2), file.exists(Sys.getenv("RETICULATE_PYTHON")))
        mod <- reticulate::import("mofapy2.run.entry_point")
        v <- reticulate::import("importlib.metadata")$version("mofapy2")
        list(ready=TRUE,python=reticulate::py_config()$python,mofapy2=v)
    },error=function(e) list(ready=FALSE,reason=conditionMessage(e)))
    cat(jsonlite::toJSON(list(R=as.character(getRversion()),engines=versions,backend=backend),
        auto_unbox=TRUE, null="null"))
    """
    info = json.loads(run_r(code, ROOT).stdout)
    info["python"] = {"executable": sys.executable, "version": sys.version.split()[0]}
    for pkg in ("pandas", "numpy", "scipy", "pyarrow", "jsonschema", "matplotlib", "reportlab", "mofapy2"):
        try:
            info["python"][pkg] = version(pkg)
        except PackageNotFoundError:
            info["python"][pkg] = None
    return info


ENGINE = r"""
args <- commandArgs(trailingOnly=TRUE)
set.seed(87121)
options(warn=1)
read_table <- function(f) read.csv(f, colClasses="character", na.strings=NULL, check.names=FALSE)
cfg <- jsonlite::read_json("02_harmonization/integration_decision.json",simplifyVector=TRUE)
root <- "02_harmonization/model_inputs/"
out <- "04_results/"
if (cfg$regime=="A") {
    data <- read_table(paste0(root,"effects.csv"))
    ids <- unique(data$feature_id)
    studies <- unique(data$study)
    k <- length(studies)
    stopifnot(nrow(data)==k*length(ids), !anyDuplicated(data[c("feature_id","study")]))
    y <- matrix(as.numeric(data$effect), ncol=k)
    s <- matrix(as.numeric(data$se), ncol=k)
    stopifnot(identical(data$feature_id,rep(ids,k)), identical(data$study,rep(studies,each=length(ids))))
    fit <- function(i, j) metafor::rma(yi=y[i,j],sei=s[i,j],method="REML",test="knha",control=list(maxiter=1000))
    estimates <- lapply(seq_along(ids), function(i) {
        f <- fit(i,seq_len(k))
        data.frame(feature_id=ids[i],log2FoldChange=as.numeric(f$b),lfcSE=f$se,
            ci_lower=f$ci.lb,ci_upper=f$ci.ub,pvalue=f$pval,I2=f$I2,tau2=f$tau2,Q=f$QE,
            direction_concordance=mean(sign(y[i,])==sign(as.numeric(f$b))),n_studies=k)
    })
    ans <- do.call(rbind,estimates)
    ans$padj <- p.adjust(ans$pvalue,"BH")
    write.csv(ans,paste0(out,"meta_results.csv"),row.names=FALSE)
    loso <- do.call(rbind,lapply(seq_len(k),function(j) {
        lfc <- if(k==2) y[,-j] else vapply(seq_along(ids),function(i) as.numeric(fit(i,seq_len(k)[-j])$b),numeric(1))
        data.frame(feature_id=ids,omitted=studies[j],remaining=k-1,log2FoldChange=lfc)
    }))
    write.csv(loso,paste0(out,"leave_one_out.csv"),row.names=FALSE)
} else {
    suppressPackageStartupMessages(library(MultiAssayExperiment))
    mae_path <- paste0(root,"matched.rds")
    if(args[1]=="container") {
        m <- read_table(paste0(root,"donors.csv"))
        names <- read_table(paste0(root,"assays.csv"))$assay
        x <- setNames(lapply(names, function(n) {
            df <- read_table(paste0(root,n,".matrix.csv"))
            z <- as.matrix(df[,-1,drop=FALSE])
            storage.mode(z) <- "double"
            rownames(z) <- df[[1]]
            stopifnot(identical(colnames(z),m$donor),all(is.finite(z)))
            z
        }),names)
        cd <- S4Vectors::DataFrame(m,row.names=m$donor)
        sm <- do.call(rbind,lapply(names,function(n) data.frame(assay=n,primary=m$donor,colname=m$donor)))
        prep <- prepMultiAssay(x,cd,sm)
        mae <- do.call(MultiAssayExperiment,prep)
        stopifnot(validObject(mae),length(experiments(mae))==length(names),nrow(colData(mae))==nrow(m))
        saveRDS(mae,mae_path)
        quit(save="no")
    }
    mae <- readRDS(mae_path)
    x <- as.list(experiments(mae))
    donors <- rownames(colData(mae))
    ncomp <- if(is.null(cfg$components)) 2L else as.integer(cfg$components)
    totals <- vapply(x,function(z) sum(apply(z,1,var)),numeric(1))
    stopifnot(max(totals)/min(totals)<1.000001,
              all(vapply(x,function(z) identical(colnames(z),donors),logical(1))))
    if(cfg$regime=="B2") {
        y <- factor(colData(mae)$condition)
        design <- matrix(.1,length(x),length(x),dimnames=list(names(x),names(x)))
        diag(design) <- 0
        keep <- lapply(x,function(z) rep(min(30L,nrow(z)),ncomp))
        fit <- mixOmics::block.splsda(X=lapply(x,t),Y=y,ncomp=ncomp,design=design,
                                      keepX=keep,scale=FALSE,max.iter=1000)
        scores <- fit$variates[names(x)]
        weights <- fit$loadings[names(x)]
    } else {
        suppressPackageStartupMessages(library(MOFA2))
        # Prefix internal features to prevent MOFA from conflating equal names across assays.
        internal <- lapply(seq_along(x),function(i) {
            z <- x[[i]]
            rownames(z) <- paste0("v",i,"f",seq_len(nrow(z)))
            z
        })
        names(internal) <- names(x)
        obj <- create_mofa_from_matrix(internal)
        opts <- get_default_model_options(obj)
        opts$num_factors <- ncomp
        opts$likelihoods[] <- "gaussian"
        tr <- get_default_training_options(obj)
        tr$seed <- 87121L
        tr$maxiter <- 500L
        tr$weight_views <- TRUE
        obj <- prepare_mofa(obj,model_options=opts,training_options=tr)
        fit <- run_mofa(obj,outfile=normalizePath(file.path(out,"model.hdf5"),mustWork=FALSE),
                        use_basilisk=FALSE)
        Z <- get_factors(fit)[[1]]
        stopifnot(setequal(rownames(Z),donors))
        scores <- lapply(x,function(z) Z[donors,,drop=FALSE])
        W <- get_weights(fit)
        weights <- lapply(names(x),function(n) W[[n]][rownames(internal[[n]]),,drop=FALSE])
        names(weights) <- names(x)
    }
    # Marginal R2 from orthogonal projection onto each fitted score, common to both engines.
    # Joint R2 uses the score span. Marginal R2 values need not add.
    tables <- lapply(names(x), function(n) {
        X <- t(x[[n]])
        Z <- scores[[n]]
        W <- weights[[n]]
        stopifnot(nrow(W)==ncol(X),nrow(Z)==nrow(X),all(is.finite(Z)),all(is.finite(W)))
        fit_r2 <- function(z) 1-sum(qr.resid(qr(cbind(1,z)),X)^2)/sum(X^2)
        r2 <- c(apply(Z,2,fit_r2),fit_r2(Z))
        factors <- paste0("F",seq_len(ncol(Z)))
        list(score=data.frame(view=n,donor=donors,factor=rep(factors,each=nrow(Z)),score=as.vector(Z)),
             loading=data.frame(view=n,feature_id=colnames(X),factor=rep(factors,each=ncol(X)),loading=as.vector(W)),
             variance=data.frame(view=n,factor=c(factors,"joint"),R2=as.numeric(r2)))
    })
    for(key in c("score","loading","variance")) {
        tab <- do.call(rbind,lapply(tables,function(item) item[[key]]))
        write.csv(tab,paste0(out,key,".csv"),row.names=FALSE)
    }
}
writeLines(capture.output(sessionInfo()),paste0(out,"R_session.txt"))
"""


def hashes(run, files):
    return {p.relative_to(run).as_posix(): vi.sha256(p) for p in sorted(files) if p.is_file()}


def verify_hashes(run, mapping):
    for name, digest in mapping.items():
        p = run/name
        require(p.resolve().is_relative_to(run) and p.is_file() and vi.sha256(p) == digest,
                f"Changed evidence {name}")


def preflight(run, stage, fixture):
    report = run_preflight(run, stage, fixture, ROOT)
    (run/".preflight").mkdir(exist_ok=True)
    save(run/".preflight"/f"{stage}.json", report)
    require(report["status"] == "PASS", str(report["errors"]))


def diagnostic_views(doc, fixture=False):
    """For A/C, inspect the Gate A design matrices, never treat effect columns as donors. Single-cell parents of a
    matched model come from the shared donor-view resolver, without cell-level weights."""
    paired = doc["regime"] in PAIRED
    views, weights = [], {}
    for entry in doc["upstream_runs"]:
        base, aid = parent(entry), entry["assay_id"]
        if vi.needs_donor_view(entry, ROOT, doc["regime"], fixture):
            require(paired, "Donor views are inputs of matched models only")
            views.append(stats.donor_view(entry, ROOT, fixture))
            continue
        d = base/"01_download"
        gate = read(d/"design_gate.json")
        source = gate["inputs"]["counts"]
        path = base/entry["primary_table"] if paired else (d/source["path"]).resolve()
        meta = None if path.suffix in (".h5ad", ".h5mu") else d/"samples.csv"
        units, col = vi.unit_ids(base, entry)
        for view in stats.authorize_views(stats.read_views(aid, path, meta, col), base, path):
            if view.allow_missing:
                require(entry.get("modality") == view.modality, "Parent missingness policy mismatch")
            require(set(view.meta.donor) == units, "View and approved donor ledger disagree")
            if not view.meta.donor.is_unique and not paired:
                # A/C leverage is descriptive and independent of outcome labels.
                view.x = view.x.T.groupby(view.meta.donor, sort=True).mean().T
                view.meta = pd.DataFrame({"donor": view.x.columns}, index=view.x.columns)
            views.append(view)
        w = base/O/"wnn_weights.csv"
        if w.is_file():
            weights[aid] = w
    stats.ids([v.name for v in views], "view names")
    require(not (weights and any(v.donor_level for v in views)), stats.NO_CELL_WEIGHTS)
    return views, weights


def diagnostics(doc, fixture=False):
    # Route independent DE parents through their verified donor profiles. No effect or
    # uncertainty column can become an observation in a donor leverage calculation.
    views, weights = diagnostic_views(doc, fixture)
    report = dict(audit="integration-audit", views={}, findings=[], scale="linear")
    if stats.forensic_scan(views, argparse.Namespace(fixture=fixture), report):
        return report
    stats.integrate(views, "linear", False, weights, report)
    statuses = {f["severity"] for f in report["findings"]}
    report["status"] = "BLOCK" if "BLOCK" in statuses else "WARN" if statuses else "PASS"
    return report


def prepare(run, manifest, fixture, max_features=None):
    from integration_report import plot_audit
    h, out = run/H, run/O
    for folder in (h, out, run/V):
        folder.mkdir()
    shutil.copyfile(manifest, run/vi.MANIFEST_REL)
    doc = read(run/vi.MANIFEST_REL)
    policy = dict(regime=doc["regime"], feature_selection=(
        "all_variable" if doc["regime"] in PAIRED else "eligible_intersection"))
    if max_features is not None:
        require(doc["regime"] in PAIRED and max_features >= 2, "Invalid pre-QC variance cap")
        policy.update(feature_selection="top_variance",max_features=max_features)
    integrity.preregister(run,"integration",policy)
    validated = validate_manifest(run, fixture, publish=True)
    preflight(run, "stage3", fixture)
    env = capabilities()
    if doc["regime"] in PAIRED:
        require(env["engines"]["MultiAssayExperiment"], "Missing MultiAssayExperiment")
    if doc["regime"] == "B1":
        require(env["backend"]["ready"], f"MOFA2 backend unavailable {env['backend']}")
    save(out/"integration_env.json", env)
    if doc["regime"] in PAIRED:
        proc = subprocess.run([sys.executable, "-B", "scripts/stats_diagnostics.py", "integration-audit",
                               "--integration-dir", run, "--out", h/"diagnostics",
                               *(["--fixture"] if fixture else [])], cwd=ROOT,
                              text=True, capture_output=True)
        require(proc.returncode in (0, 1) and (h/"diagnostics/report.json").is_file(), proc.stderr)
        report = read(h/"diagnostics/report.json")
        if report["status"] == "BLOCK":
            save(h/AUDIT, report)
            raise ValueError(str(report["findings"]))
        expected = set.intersection(*(vi.unit_ids(parent(e), e)[0] for e in doc["upstream_runs"]))
        require(sorted(expected) == report["matched_donors"], "Diagnostic overlap differs from verified donors")
    else:
        report = diagnostics(doc, fixture)
        if report["status"] == "BLOCK":
            save(h/AUDIT, report)
            integrity.vg._mark(run, "SANITY_FAIL.json", report["findings"], {})
            raise ValueError(str(report["findings"]))
    report.update(regime=doc["regime"], fixture=fixture, validator_notes=validated["warnings"])
    report["caveats"] = sorted({f["code"] for f in report["findings"]})
    if doc["regime"] in ("A", "C"):
        for e in doc["upstream_runs"]:
            tab, rules = effects(e, doc["regime"] == "A")
            require(len(tab), "No eligible features")
            report["views"][e["assay_id"]]["eligibility"] = rules.value_counts().to_dict()
        if doc["regime"] == "A" and len(doc["upstream_runs"]) == 2:
            report["caveats"].append("K2")
        if doc["regime"] == "C":
            report["caveats"].append(NO_POOL)
    else:
        require(set(report["views"]) == {e["assay_id"] for e in doc["upstream_runs"]},
                "Matched integration requires one feature matrix per declared view")
        report["caveats"].append("EXPLORATORY_FACTORS")
    save(h/AUDIT, report)
    (h/"integration_audit.md").write_text(stats.markdown(report))
    require(report["status"] != "BLOCK", str(report["findings"]))
    plot_audit(report, h)
    evidence = hashes(run, [*out.iterdir(), *h.rglob("*")])
    save(out/"audit_receipt.json", evidence)
    print("Review", h/AUDIT, "and acknowledge", report["caveats"])


def check_audit(run, fixture):
    verify_hashes(run, read(run/O/"audit_receipt.json"))
    report = read(run/H/AUDIT)
    require(report["fixture"] is fixture and report["status"] != "BLOCK", "Fixture mismatch or blocked audit")
    validated = validate_manifest(run, fixture)
    original = read(run/vi.GATE_REL)
    require(all(original[k] == v for k, v in validated.items() if k != "checked_at_utc"),
            "Integration gate no longer matches validation")
    return read(run/vi.MANIFEST_REL), report


def effect_inputs(doc, folder):
    tables, reasons, counts = {}, {}, {}
    for e in doc["upstream_runs"]:
        aid = e["assay_id"]
        table, why = effects(e, doc["regime"] == "A")
        tables[aid] = table
        reasons[aid] = why
    shared = sorted(set.intersection(*(set(tab.index) for tab in tables.values())))
    require(len(shared) >= (2 if doc["regime"] == "C" else 1), "Too few shared eligible features")
    inputs, audit = [], []
    for aid, tab in tables.items():
        why = reasons[aid]
        why.loc[(why == "eligible") & ~why.index.isin(shared)] = "outside_intersection"
        counts[aid] = dict(input=len(why), retained=len(shared), reasons=why.value_counts().to_dict())
        inputs.append(tab.loc[shared].reset_index().assign(study=aid))
        audit.append(why.rename("reason").reset_index().assign(study=aid))
    pd.concat(inputs).to_csv(folder/"effects.csv", index=False)
    pd.concat(audit).to_csv(folder/"row_eligibility.csv", index=False)
    return counts, len(shared)


def matched_inputs(doc, plan, report, folder):
    views, _ = diagnostic_views(doc, report["fixture"])
    donors = report["matched_donors"]
    ncomp = plan.get("components", 2)
    require(ncomp < len(donors) and (doc["regime"] != "B1" or 4*ncomp <= len(donors)),
            "Too many components for the matched sample size")
    ledger = pd.DataFrame(index=pd.Index(donors, name="donor"))
    counts = {}
    for v in views:
        require(v.cells is None, "Use a reviewed donor-level matrix per view for B1/B2")
        meta = v.meta.set_index("donor", verify_integrity=True).loc[donors]
        if "condition" in meta:
            if "condition" in ledger:
                require(ledger.condition.equals(meta.condition), "Inconsistent condition labels")
            ledger["condition"] = meta.condition
        if "batch" in meta:
            ledger[f"batch_{v.name}"] = meta.batch
        x = v.x.set_axis(v.meta.donor, axis=1).loc[:, donors]
        variable = x.var(axis=1)
        usable = x.notna().all(axis=1) & (variable > 0)
        chosen = variable[usable].sort_index().sort_values(ascending=False, kind="stable")
        if plan["feature_selection"] == "top_variance":
            chosen = chosen.head(plan["max_features"])
        require(len(chosen) >= max(2, ncomp), f"Insufficient complete variable features in {v.name}")
        sub = x.loc[chosen.index]
        # Center and standardize each feature, then give every view unit total variance.
        z = sub.sub(sub.mean(axis=1), axis=0).div(np.sqrt(chosen * len(chosen)), axis=0)
        total = float(z.var(axis=1).sum())
        require(np.isfinite(z.values).all() and np.isclose(total, 1), "Unbalanced scaled view")
        z.to_csv(folder/f"{v.name}.matrix.csv", index_label="feature_id")
        counts[v.name] = dict(input=len(x), retained=len(z), incomplete=int(x.isna().any(axis=1).sum()),
                              constant=int((x.notna().all(axis=1) & ~usable).sum()),
                              beyond_cap=int(usable.sum()-len(z)), scaled_variance=total,
                              donors=len(v.meta), unmatched=len(v.meta)-len(donors))
    if doc["regime"] == "B2":
        contrast = doc["upstream_runs"][0]
        require("condition" in ledger and set(ledger.condition) == {contrast["contrast_numerator"],
                contrast["contrast_denominator"]} and ledger.condition.value_counts().min() >= 2,
                "B2 requires replicated matched donors in both declared outcome groups")
    ledger.to_csv(folder/"donors.csv")
    pd.DataFrame({"assay": list(counts)}).to_csv(folder/"assays.csv", index=False)
    return counts, len(donors)


def approve(run, fixture):
    h, out = run/H, run/O
    require(not (h/LOCK).exists(), "Already locked")
    doc, audit = check_audit(run, fixture)
    plan = read(h/DECISION)
    stamp = datetime.fromisoformat(plan["timestamp_utc"])
    require(stamp.tzinfo and mtime(h/AUDIT) <= stamp <= datetime.now(timezone.utc), "Decision predates audit or is in future")
    check_plan(plan, doc["regime"], audit["caveats"])
    if not (run/integrity.PLAN).exists():
        save(run/integrity.PLAN, dict(fixture=fixture, runner="scripts/run_integration.py"))
    integrity.register(run, "integration", plan)
    folder = h/"model_inputs"
    folder.mkdir(exist_ok=True)
    script = folder/"03_integration.R"
    script.write_text(ENGINE)
    if doc["regime"] in PAIRED:
        counts, common = matched_inputs(doc, plan, audit, folder)
        proc = run_r(script, run, "container")
        (folder/"container.log").write_text(proc.stdout+proc.stderr)
    else:
        counts, common = effect_inputs(doc, folder)
    inputs = hashes(run, [*folder.iterdir(), h/DECISION, out/"audit_receipt.json", *[run/k for k in read(out/"audit_receipt.json")]])
    save(h/LOCK, dict(manifest=doc, decision=plan, fixture=fixture, counts=counts, common=common, sha256=inputs))
    # Gate B hashes 04_results but not 02_harmonization. Freeze the reviewed lock and audit there too.
    for name in (LOCK, AUDIT, "integration_audit.md", "variance.png", "leverage.png"):
        shutil.copyfile(h/name, out/name)
    views = diagnostic_views(doc, fixture)[0] if doc["regime"] in PAIRED else []
    integrity.declare_integration(run, doc, plan, fixture, views)


def locked(run, fixture):
    h = run/H
    require(vi.sha256(h/LOCK) == vi.sha256(run/O/LOCK), "Harmonization lock changed")
    lock = read(h/LOCK)
    verify_hashes(run, lock["sha256"])
    for name in (AUDIT, "integration_audit.md", "variance.png", "leverage.png"):
        require(vi.sha256(run/H/name) == vi.sha256(run/O/name), "Copied audit evidence changed")
    doc, audit = check_audit(run, fixture)
    require(lock["fixture"] is fixture and lock["manifest"] == doc and lock["decision"] == read(h/DECISION),
            "Plan differs from lock")
    check_plan(lock["decision"], doc["regime"], audit["caveats"])
    require((h/"model_inputs/03_integration.R").read_text() == ENGINE, "Engine changed since approval")
    return lock


def concordance(folder, out):
    frame = stats.table(folder/"effects.csv", True)
    wide = frame.pivot(index="feature_id", columns="study", values="effect").astype(float)
    wide.to_csv(out/"shared_effects.csv")
    rows = []
    for a, b in combinations(wide.columns, 2):
        x, y = wide[a], wide[b]
        rho = float(spearmanr(x, y).statistic) if min(x.nunique(),y.nunique()) > 1 else None
        rows.append(dict(study_a=a, study_b=b, shared=len(x), spearman_r=rho,
                         sign_agreement=float((np.sign(x)==np.sign(y)).mean()), scope=NO_POOL))
    pd.DataFrame(rows).to_csv(out/"concordance.csv", index=False)
    return rows


def latent_results(folder, out):
    for name, dest in (("score", "factor_scores"), ("loading", "loadings"), ("variance", "variance_explained")):
        (out/f"{name}.csv").replace(out/f"{dest}.csv")
    w = stats.table(out/"loadings.csv", True)
    top = w.assign(magnitude=w.loading.astype(float).abs()).sort_values(
        ["view", "factor", "magnitude", "feature_id"], ascending=[True, True, False, True])
    top.groupby(["view","factor"]).head(10).drop(columns="magnitude").to_csv(out/"top_loadings.csv", index=False)
    scores = stats.table(out/"factor_scores.csv", True)
    ledger = stats.table(folder/"donors.csv", True).set_index("donor")
    batch = []
    for (view, factor), group in scores.groupby(["view","factor"]):
        z = group.set_index("donor").score.astype(float).loc[ledger.index]
        require(np.isfinite(z).all() and z.var() > 0, "Degenerate factor")
        for key in ledger.filter(regex="^batch_"):
            if 1 < ledger[key].nunique() < len(z):
                fitted = z.groupby(ledger[key]).transform("mean")
                batch.append(dict(view=view, factor=factor, batch=key, R2=float(fitted.var()/z.var())))
    save(out/"factor_batch_audit.json", batch)
    r2 = stats.table(out/"variance_explained.csv", True)
    require(r2.R2.astype(float).between(-1e-10, 1+1e-10).all(), "Invalid score projection R2")
    return dict(joint_R2={r.view: float(r.R2) for r in r2.itertuples() if r.factor=="joint"},
                max_batch_R2=max((b["R2"] for b in batch), default=None))


def model(run, fixture):
    with integrity.attempt(run):
        _model(run, fixture)
    for name in ("stage3_proposal.md", "gate_b_proposal.md"):
        integrity.disclose(run, run/V/name)


def _model(run, fixture):
    from integration_report import proposal, model_plot
    out, review, folder = run/O, run/V, run/H/"model_inputs"
    require(not (review/"stage3_proposal.md").exists(), "Already modeled")
    lock = locked(run, fixture)
    doc = lock["manifest"]
    regime = doc["regime"]
    scripts = out/"scripts"
    scripts.mkdir(exist_ok=True)
    for name in ("run_integration.py", "integration_report.py", "validate_integration.py", "stats_diagnostics.py",
                 "run_critic.py", "visual_gate.py", "gate_verify.py"):
        shutil.copyfile(ROOT/"scripts"/name, scripts/name)
    shutil.copyfile(folder/"03_integration.R", scripts/"03_integration.R")
    if regime != "C":
        proc = run_r(scripts/"03_integration.R", run, "model")
        (out/"engine.log").write_text(proc.stdout+proc.stderr)
    if regime in PAIRED:
        metrics = latent_results(folder, out)
    else:
        shutil.copyfile(folder/"row_eligibility.csv", out/"row_eligibility.csv")
        if regime == "C":
            metrics = {"pairs": concordance(folder, out), "scope": NO_POOL}
        else:
            result = stats.table(out/"meta_results.csv", True).set_index("feature_id").astype(float)
            require(len(result) == lock["common"] and result.index.is_unique and np.isfinite(result.values).all().all()
                    and (result.n_studies == len(doc["upstream_runs"])).all(), "Invalid pooled estimates")
            np.testing.assert_allclose(result.padj, false_discovery_control(result.pvalue), rtol=1e-10, atol=0)
            metrics = dict(BH_hits=int((result.padj < .05).sum()), median_I2=float(result.I2.median()),
                           direction_conflicts=int((result.direction_concordance < 1).sum()))
    attrition = dict(regime=regime, views=lock["counts"], common=lock["common"],
                     common_unit="donors" if regime in PAIRED else "features")
    save(out/"model_attrition.json", attrition)
    save(out/"analysis_summary.json", metrics)
    model_plot(out, folder, regime)
    text = proposal(lock, read(out/AUDIT), metrics)
    for name in ("stage3_proposal.md", "gate_b_proposal.md"):
        (review/name).write_text(text)
    preflight(run, "gate_b", fixture)


def handoff(run, fixture):
    flags = ["--fixture"] if fixture else []
    p = subprocess.run([sys.executable, "-B", "scripts/run_critic.py", "--stage", "stage3", "--run-dir",
                        run, "--verify-approved", *flags], cwd=ROOT, text=True, capture_output=True)
    require(p.returncode == 0, p.stderr or p.stdout)
    record = verify_gate(run, "stage3", fixture=fixture, project_root=ROOT)
    preflight(run, "stage5", fixture)
    lock = locked(run, fixture)
    for name in ("run_integration.py", "integration_report.py"):
        require(vi.sha256(ROOT/"scripts"/name) == vi.sha256(run/O/"scripts"/name), "Renderer or runner changed")
    require(vi.sha256(run/V/"stage3_proposal.md") == vi.sha256(run/V/"gate_b_proposal.md"), "Proposal changed")
    from integration_report import package
    with tempfile.TemporaryDirectory(dir=run) as tmp:
        dest = Path(tmp)/"handoff"
        dest.mkdir()
        manifest = read(run/V/f"evidence_manifest_stage3_r{record['round']}.json")
        reviewed = {f["path"] for f in manifest["files"]}
        from integration_report import parent_unit_sets
        units = parent_unit_sets(lock["manifest"]["upstream_runs"], parent)
        package(run, dest, lock, record, reviewed, units)        # seals final_handoff/ (visual_gate.seal_handoff)
        shutil.copyfile(run/"final_handoff/integration_schematic.html", run/V/"integration_schematic.html")


def scout(summary, candidates):
    """Metadata-only screening, deliberately blind to significance and effect direction."""
    def norm(v):
        return "" if v is None else " ".join(str(v).casefold().split())

    def tokens(obj, field):
        value = obj.get(field, [])
        items = value if isinstance(value, list) else str(value or "").split(";")
        return {norm(v) for v in items if norm(v)}

    def profile(obj):
        return [norm(obj.get("ncbi_taxon_id") or obj.get("species")), norm(obj.get("tissue")),
                norm(obj.get("sort_gate")), norm(obj.get("assay") or obj.get("modality"))]

    target = profile(summary)
    sources = tokens(summary, "accessions") | tokens(summary, "accession")
    require(sources and all(target), "Supply source accession, species, tissue, sort_gate and assay")
    ranked, seen = [], set()
    for c in candidates:
        aid = norm(c["accession"])
        require(aid and aid not in seen, "Missing or duplicate candidate accession")
        seen.add(aid)
        reasons, review = [], []
        if aid in sources or tokens(c,"accessions") & sources:
            reasons.append("same accession")
        source_ids, ids = tokens(summary,"donors"), tokens(c,"donors")
        if source_ids & ids or norm(c.get("donor_overlap")) in ("true", "yes", "1", "shared"):
            reasons.append("shared donors")
        elif not (source_ids and ids) and norm(c.get("independent")) not in ("true", "yes", "1"):
            review.append("independence unresolved")
        flags = [norm(c[k]) for k in ("batch_aliased", "batch_aliasing", "aliased", "confounded", "batch_confounded") if k in c]
        if any(f in ("true", "yes", "1", "block", "aliased") for f in flags) or tokens(c, "red_flags"):
            reasons.append("batch or aliasing red flag")
        elif not flags or any(f not in ("no", "false", "0") for f in flags):
            review.append("batch status unresolved")
        score = 0
        for expected, value, label, points in zip(target, profile(c), ("species","tissue","sort_gate","assay"),
                                                  (25,20,20,15)):
            if expected == value:
                score += points
            elif value:
                reasons.append(f"{label} mismatch")
            else:
                review.append(f"unknown {label}")
        size = int(c.get("sample_size") or c.get("n_donors") or 0)
        require(size >= 0, "Invalid cohort size")
        if not size:
            review.append("sample size unknown")
        status = "EXCLUDE" if reasons else "REVIEW" if review else "CANDIDATE"
        ranked.append(dict(accession=c["accession"], status=status, score=score+min(size,20)-100*bool(reasons),
                           sample_size=size, reasons=reasons+review))
    require(ranked, "No candidates")
    return sorted(ranked, key=lambda x: (["CANDIDATE","REVIEW","EXCLUDE"].index(x["status"]),
                                         -x["score"], -x["sample_size"], norm(x["accession"])))


def phase(args):
    run, name = args.run_dir.resolve(), args.command
    if name == "prepare":
        run.mkdir(parents=True, exist_ok=False)
    require(run.is_dir() and not (run/"final_handoff").exists(), "Missing or already packaged run")
    role = "handoff-compiler" if name == "handoff" else "integration-specialist"
    event(run, role, "start", name)
    try:
        if name == "prepare":
            prepare(run, args.manifest, args.fixture, getattr(args,"max_features",None))
        else:
            {"approve-plan":approve, "model":model, "handoff":handoff}[name](run, args.fixture)
    except Exception:
        event(run, role, "blocked", name)
        raise
    event(run, role, "done", name)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--self-test", action="store_true")
    parser.add_argument("--keep-test-dir", type=Path)
    parser.add_argument("--check-env", action="store_true")
    sub = parser.add_subparsers(dest="command")
    for name in ("prepare", "approve-plan", "model", "handoff"):
        cmd = sub.add_parser(name)
        cmd.add_argument("--run-dir", type=Path, required=True)
        cmd.add_argument("--fixture", action="store_true", help="Synthetic TEST_PASS only")
        if name == "prepare":
            cmd.add_argument("--manifest", type=Path, required=True)
            cmd.add_argument("--max-features",type=int,help="Pre-register a top-variance cap for matched views")
    cmd = sub.add_parser("scout")
    for key in ("summary","candidates","out"):
        cmd.add_argument("--"+key, type=Path, required=True)
    args = parser.parse_args()
    if args.check_env:
        print(json.dumps(capabilities(), indent=2))
    elif args.self_test:
        sys.path.insert(0, str(ROOT/"studies/integration"))
        from synthetic import exercise
        from test_anchors import isolated_anchors
        with isolated_anchors():
            if args.keep_test_dir:
                args.keep_test_dir.mkdir(parents=True)
                exercise(args.keep_test_dir.resolve())
            else:
                with tempfile.TemporaryDirectory(prefix="stage3-") as tmp:
                    exercise(Path(tmp))
    elif args.command=="scout":
        path = args.candidates
        rows = read(path) if path.suffix==".json" else stats.table(path, True).to_dict("records")
        if isinstance(rows, dict):
            rows = rows["candidates"]
        save(args.out, scout(read(args.summary), rows))
    elif args.command:
        phase(args)
    else:
        parser.error("Choose a phase, scout, --check-env or --self-test")


if __name__ == "__main__":
    main()
