"""Model boundary, source-backed numeric evidence and release checks."""
from collections import Counter
from contextlib import contextmanager
import csv
import json
import math
from pathlib import Path
import os
import re
import stat
import shutil
import subprocess

import visual_gate as vg

D, Q, OUT = "01_download", "02_qc_and_prep", "04_results"
PLAN = "execution_plan.json"
LEDGER = OUT + "/conservation_ledger.json"
RECEIPT = OUT + "/data_forensics.json"
SUMMARY = OUT + "/analysis_summary.json"
LOCK = "numeric_plan_lock.json"
CHECKPOINT = "attempt_checkpoint.json"
MARK = "ATTEMPT_TAMPERED.json"
ATTEMPTS = "attempt_ledger"
TITLE = "Null, Excluded & Discordant"
MARKERS = re.compile(r"(?<![a-z0-9])(synthetic|placeholder|simulated|dummy|mock|fake|prng)(?![a-z0-9])", re.I)
ERRORS = (ValueError, KeyError, TypeError, OSError, AttributeError, IndexError, csv.Error, ArithmeticError)


def require(ok, message):
    if not ok:
        raise ValueError(f"SANITY_FAIL {message}")


def read(run, name):
    record = vg.load_receipt_file(vg.safe_path(run, name))
    json.dumps(record, allow_nan=False)
    return record


def digest(run, name):
    path = vg.safe_path(run, name)
    require(stat.S_ISREG(path.lstat().st_mode), f"nonregular input {name}")
    return vg.sha256_file(path)


def rows(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t" if path.suffix.lower() == ".tsv" else ",")
        require(reader.fieldnames and len(set(reader.fieldnames)) == len(reader.fieldnames), f"bad header {path}")
        for row in reader:
            require(None not in row and None not in row.values(), f"malformed row in {path}")
            yield row


def finding(code, detail, view="model", severity="SANITY_FAIL"):
    return dict(code=code, detail=str(detail), view=view, severity=severity)


def scan(x, name, conditions=None, *, fixture=False, allowed=(), missing=False, excluded_features=()):
    """Samples are columns. Pearson screening in blocks bounds memory for large cohorts."""
    import numpy as np
    issues = []
    if not fixture:
        markers = {m.lower() for label in (name, *x.columns, *x.index)
                   for m in MARKERS.findall(str(label))} - set(allowed)
        if markers:
            issues.append(finding("SYNTHETIC", sorted(markers), name))
    values = x.to_numpy(dtype=float)
    # Multiplicative clones only. An additive offset changes the ratio and is out of scope.
    if missing and not np.isinf(values).any() and np.isnan(values).any():
        # Only the locked raw protein matrix may contain rows already rejected
        # by QC. Keep every observed raw value in the pairwise clone screen.
        retained = values[~x.index.isin(excluded_features)]
        for axis, matrix in ((0, values), (1, retained)):
            if ((np.isfinite(matrix).sum(axis=axis) < 2).any() or
                    (np.nanmax(matrix, axis) == np.nanmin(matrix, axis)).any()):
                return issues + [finding("DEGENERATE", "Insufficient observed variation", name)]
        # Keep the missing mask intact. Compare each pair on their common observed support.
        for i, a in enumerate(values.T):
            for j in range(i):
                b = values[:, j]
                valid = np.isfinite(a) & np.isfinite(b)
                if valid.sum() < 3 or not np.ptp(a[valid]) or not np.ptp(b[valid]):
                    continue
                pair = x.iloc[valid, [j, i]]
                hits = scan(pair, name, fixture=True)
                if hits:
                    return issues + hits
        if conditions is not None and conditions.nunique() > 1:
            means = x.T.groupby(conditions, observed=True).mean().T
            issues.extend(scan(means, name, fixture=True, missing=True, excluded_features=excluded_features))
        return issues
    if not np.isfinite(values).all():
        return issues + [finding("NONFINITE", "Non-finite measurement", name)]
    if not values.size or min(values.shape) < 2 or not np.ptp(values, axis=1).any():
        issues.append(finding("DEGENERATE", "No between-sample variation or insufficient dimensions", name))
    if not values.size:
        return issues

    def pairs(matrix, labels, kind):
        variable = np.ptp(matrix, axis=0) > 0
        if not variable.all():
            issues.append(finding("DEGENERATE", f"Constant {kind} profile", name))
        z = matrix - matrix.mean(axis=0)
        z /= np.where(variable, np.linalg.norm(z, axis=0), 1)
        for start in range(0, len(labels), 256):
            corr = z[:, start:start+256].T @ z
            for i, j in zip(*np.where(np.abs(corr) > .9999)):
                i += start
                if i >= j:
                    continue
                a, b = matrix[:, i], matrix[:, j]
                if not np.array_equal(a != 0, b != 0):
                    continue
                ratio = b[a != 0] / a[a != 0]
                if abs(ratio.mean()) and ratio.std() <= 1e-6 * abs(ratio.mean()):
                    code = "DUPLICATE" if np.array_equal(a, b) else "LINEAR_CLONE"
                    issues.append(finding(code, f"{kind} {labels[i]} and {labels[j]}", name))
                    return
    pairs(values, x.columns, "sample")
    if conditions is not None and conditions.nunique() > 1:
        means = x.T.groupby(conditions, observed=True).mean().T
        pairs(means.to_numpy(), means.columns, "condition")
    return issues


def receipt(run, findings, **fields):
    status = "BLOCK" if any(f["severity"] != "WARN" for f in findings) else "WARN" if findings else "PASS"
    body = dict(status=status, findings=findings, **fields)
    vg.write_json(vg.safe_path(run, RECEIPT), dict(body, sha256=vg.canonical_sha256(body)))


def provenance():
    def git(*args):
        return subprocess.check_output(["git", *args], cwd=Path(__file__).resolve().parents[1],
                                       text=True, stderr=subprocess.PIPE).strip()
    try:
        return dict(git_sha=git("rev-parse", "HEAD"), git_dirty=bool(git("status", "--porcelain")))
    except (OSError, subprocess.CalledProcessError):
        return dict(git_sha=None, git_dirty=True)


def raw_hashes(run):
    result = {}
    folder = vg.safe_path(run, "00_raw")
    for path in sorted(folder.rglob("*")):
        require(not path.is_symlink(), "symlink in raw inputs")
        if not path.is_dir():
            key = path.relative_to(run).as_posix()
            result[key] = digest(run, key)
    return result


def transition(before, after, causes):
    before, after = list(before), list(after)
    left, right = set(before), set(after)
    require(len(left) == len(before) and len(right) == len(after) and right <= left and
            left - right == set(causes) and all(str(v).strip() for v in causes.values()),
            "conservation violation: missing, repeated or unaccounted IDs")
    return dict(input=sorted(left), retained=sorted(right), excluded=causes,
                N_input=len(left), N_retained=len(right), N_excluded_by_predeclared_rule=dict(Counter(causes.values())))


def cohort(before, after, excluded):
    samples = transition(before, after, excluded)
    require(all(before[k] == v for k, v in after.items()), "donor reassignment")
    lost = set(before.values()) - set(after.values())
    donors = transition(set(before.values()), set(after.values()),
                        {d: ", ".join(sorted({excluded[k] for k in excluded if before[k] == d})) for d in lost})
    annotate(samples, "approved_sample", {k:dict(approved=1) for k in excluded})
    annotate(donors, "no_retained_samples", {d:dict(input_samples=list(before.values()).count(d),
             retained_samples=0) for d in lost})
    return dict(samples=samples, donors=donors)


def metadata(path):
    result = {}
    for row in rows(path):
        key = row["sample_id"]
        donor = row.get("unit", row.get("donor", row.get("donor_id", key)))
        require(key and donor and key not in result, "invalid sample or donor")
        result[key] = donor
    return result


def anchor(run):
    """The trusted operator controls this directory independently of the run."""
    try:
        base = Path(os.environ.get("BIOINFO_ANCHORS", Path.home()/".local/state/bioinfo/attempts"))
        require(base.is_absolute() and ".." not in base.parts, "unsafe commitment root")
        trusted = run.resolve(strict=True)
        run_stat = trusted.stat()
        current = Path(base.anchor)
        for part in base.parts[1:]:
            current /= part
            try:
                info = current.lstat()
                mode = info.st_mode
            except FileNotFoundError:
                continue
            if stat.S_ISLNK(mode):
                import sys
                require(sys.platform == "darwin" and current != base and
                        str(current) in ("/var", "/tmp") and
                        os.readlink(current) in ("private/"+part, "/private/"+part),
                        "symlink in commitment root")
                current = Path("/private")/part
            else:
                require(stat.S_ISDIR(mode), "invalid commitment directory")
            require(not os.path.samestat(run_stat, current.stat() if stat.S_ISLNK(mode) else info),
                    "unsafe commitment root alias")
        folded = Path(str(current.resolve()).casefold())
        require(not folded.is_relative_to(Path(str(trusted).casefold())), "unsafe commitment root")
        folder = vg.safe_path(current, vg.canonical_sha256(str(run.resolve())))
        folder.mkdir(mode=0o700, parents=True, exist_ok=True)
        return folder
    except (ValueError, OSError, RuntimeError) as exc:
        vg._mark(run, MARK, [str(exc)], {})
        raise ValueError(f"SANITY_FAIL unsafe commitment root: {exc}") from exc


def commit_event(run, name, body):
    folder = anchor(run)
    with vg.file_lock(vg.safe_path(folder, ".lock")):
        vg.write_new_json(folder/name, body)
        fd = os.open(folder, os.O_RDONLY)
        try:
            os.fsync(fd)
        finally:
            os.close(fd)


PREDICATES = {
    "low_count": "support(count >= min_count) < min_samples",
    "blacklist": "blacklist == true",
    "min_completeness": "observed / libraries < min_completeness",
    "min_per_group": "min(group_observed) < min_per_group",
    "rank_deficient": "observed_rank < design_rank",
    "no_residual_df": "observed - observed_rank <= 0",
    "cell_qc": "outside registered metric limits or no retained library",
    "unsupported_stratum": "below feature support, blacklisted, empty stratum or unestimable design",
    "outside_intersection": "views < required",
    "eligibility": "eligible_views < required",
    "variance_cap": "incomplete, variance <= 0 or rank > max_features",
    "approved_sample": (
        "sample_id and reason match frozen intake exclusion with source measurement count and total; "
        "protein requires observed nonzero signals < input features; "
        "peaks require FRiP < 0.15, NSC < 1.05, RSC < 0.8 or bulk ATAC TSS enrichment < 6"
    ),
    "no_retained_samples": "retained_samples == 0",
}


def preregister(run, kind, thresholds, samples=None):
    """Commit the permitted predicates before any empirical measurements are evaluated."""
    rules = {
        "bulk": ["low_count"],
        "peaks": ["blacklist", "low_count"],
        "protein": ["min_completeness", "min_per_group", "rank_deficient", "no_residual_df"],
        "cell": ["cell_qc", "unsupported_stratum"],
        "integration": ["outside_intersection", "eligibility", "variance_cap"]
    }[kind]
    require(isinstance(thresholds,dict) and thresholds, "supply pre-QC filter thresholds")
    if kind != "integration":
        from validate_design import check_thresholds
        check_thresholds(thresholds)
    require(not any((run/path).exists() for path in (Q+"/qc_empirical.json",Q+"/qc_decision.json",
            "02_harmonization/integration_audit.json",LOCK)),
            "cannot register rules after empirical QC")
    require(isinstance(samples or {},dict) and all(isinstance(v,str) and v.strip() for v in (samples or {}).values()),
            "invalid predeclared exclusions")
    rules.extend(["approved_sample", "no_retained_samples"])
    commit_event(run,"policy.json",dict(kind=kind, thresholds=thresholds, samples=samples or {},
                 predicates={key:PREDICATES[key] for key in rules}))


def policy_thresholds(kind, thresholds):
    if kind == "integration":
        return {k:thresholds[k] for k in ("regime","feature_selection","max_features") if k in thresholds}
    return thresholds


def register(run, kind, thresholds, excluded=None):
    """Bind the dated approval to the earlier policy without extending the allowed rules."""
    plan = read(run, PLAN)
    require("rule_registry" not in plan and "numeric_integrity" not in plan, "rules already locked")
    require((anchor(run)/"policy.json").is_file(), "missing pre-QC policy")
    policy = read(anchor(run),"policy.json")
    require(policy["kind"] == kind and policy["thresholds"] == policy_thresholds(kind,thresholds),
            "thresholds differ from pre-QC registration")
    require(policy["samples"] == (excluded or {}), "sample exclusion absent from pre-QC registration")
    rules = list(policy["predicates"])
    for key in ("thresholds", "qc_thresholds", "filter"):
        if key in plan:
            require(plan[key] == thresholds, "QC thresholds differ from execution plan")
    decision = Q+"/qc_decision.json"
    registry = dict(kind=kind, thresholds=thresholds, samples=excluded or {},
                    decision_sha256=digest(run,decision) if (run/decision).is_file() else None,
                    raw=raw_hashes(run), git=provenance(), initial_plan_sha256=digest(run,PLAN),
                    rules=rules, policy_sha256=digest(anchor(run),"policy.json"))
    if (run/RECEIPT).is_file():
        prior = read(run, RECEIPT)
        require(prior.get("plan_sha256") == registry["initial_plan_sha256"], "diagnostic plan changed")
    plan["rule_registry"] = registry
    commit_event(run, "registry.json", registry)
    vg.write_json(run/PLAN, plan)


def validate_registry(run, plan, axes, parameters):
    registry = plan.get("rule_registry")
    require(registry and registry == read(anchor(run), "registry.json"), "missing or changed rule registry")
    policy = read(anchor(run),"policy.json")
    require(registry["policy_sha256"] == digest(anchor(run),"policy.json") and
            policy["kind"] == registry["kind"] and policy["samples"] == registry["samples"] and
            policy["thresholds"] == policy_thresholds(registry["kind"],registry["thresholds"]) and
            policy["predicates"] == {rule:PREDICATES[rule] for rule in registry["rules"]},
            "invalid pre-QC policy binding")
    if registry["decision_sha256"]:
        require(digest(run,Q+"/qc_decision.json")==registry["decision_sha256"],"changed QC decision")
    require(registry["raw"] == raw_hashes(run), "raw inputs changed since registration")
    require(registry["thresholds"] == parameters.get("thresholds", parameters.get("decision")),
            "thresholds differ from registry")
    kind = registry["kind"]
    require(parameters["kind"] == (kind if kind in ("cell","integration") else "bulk"), "rule family")
    if kind != "integration":
        require(axes["samples"]["excluded"] == registry["samples"], "undeclared sample exclusion")
    if parameters["kind"] == "bulk":
        matrices = parameters["matrices"]
        if matrices:
            require(len(matrices)>=2, "missing source or filtered matrix")
            extra = []
            if (run/D/"study_config.json").exists():
                extra = [r for r in read(run,D+"/study_config.json")["samples"] if not r["include"]]
            rebuilt, _, _ = bulk_evidence(run,vg.safe_path(run,matrices[0]),vg.safe_path(run,matrices[1]),
                                          registry["samples"],extra)
            require(rebuilt == axes, "source exclusion evidence mismatch")
        else:
            require(not any(a["excluded"] for a in axes.values()), "missing exclusion source")
    elif kind == "cell":
        validate_cell_evidence(run,axes,parameters)
    elif kind == "integration":
        from run_integration import diagnostic_views
        doc = read(run,OUT+"/harmonized_manifest_locked.json")["manifest"]
        fixture = plan.get("fixture",False)
        views = diagnostic_views(doc,fixture)[0] if parameters["matrices"] else []
        rebuilt = integration_evidence(run,doc,parameters["decision"],views)
        require(rebuilt == axes, "integration trigger mismatch")
    for axis, record in axes.items():
        for key, reason in record["excluded"].items():
            item = record["evidence"][key]
            rule = item["rule_id"]
            require(rule in registry["rules"] and item["reason"] == reason and item["trigger"],
                    "undeclared exclusion rule")
            if axis == "features" and kind in ("protein","bulk","peaks"):
                require(rule == reason, "invalid filter rule")


def annotate(axis, rule, triggers):
    axis["N_excluded_by_predeclared_rule"] = dict(Counter(rule or reason for reason in axis["excluded"].values()))
    axis["evidence"] = {key: dict(rule_id=rule or reason, reason=reason, trigger=triggers[key])
                        for key, reason in axis["excluded"].items()}


def declare(run, axes, sources, matrices, **parameters):
    """One-time declaration at QC approval, before any modeling attempt."""
    plan = read(run, PLAN)
    require("numeric_integrity" not in plan and not (run/LOCK).exists(), "plan already locked")
    for key in ("thresholds", "qc_thresholds", "filter"):
        if key in plan and "thresholds" in parameters:
            require(plan[key] == parameters["thresholds"], "QC thresholds differ from execution plan")
    if "exclude_samples" in plan:
        require(plan["exclude_samples"] == parameters.get("excluded", {}), "exclusions differ from execution plan")
    paths = [p.relative_to(run).as_posix() for p in sources]
    for key in (Q+"/qc_empirical.json", Q+"/qc_decision.json", Q+"/model_config.json", Q+"/deep_qc_summary.json", D+"/study_config.json", D+"/manifest.json"):
        if (run/key).is_file():
            paths.append(key)
    if (run/Q/"qc_decision.json").is_file() and "thresholds" in parameters:
        decision = read(run, Q+"/qc_decision.json")
        require(decision.get("filter", parameters["thresholds"]) == parameters["thresholds"], "QC decision mismatch")
    require(not os.path.lexists(run/"SANITY_FAIL.json"), "pre-model diagnostics blocked")
    if (run/RECEIPT).is_file():
        prior = read(run, RECEIPT)
        require(prior.pop("sha256") == vg.canonical_sha256(prior), "pre-model receipt changed")
        require(prior["status"] in ("PASS", "WARN"), "pre-model diagnostics blocked")
        require(prior.get("raw", {}) == raw_hashes(run), "raw files changed after diagnostics")
        parameters["diagnostics"] = prior["findings"]
    validate_registry(run, plan, axes, dict(parameters, matrices=matrices))
    if (run/RECEIPT).is_file():
        require(prior["attempts"] == 0 and prior.get("plan_sha256") in
                (plan["rule_registry"]["initial_plan_sha256"], digest(run, PLAN))
                and all(item["severity"] == "WARN" for item in prior["findings"]), "stale pre-model receipt")
        parameters["pre_model"] = prior
        parameters["pre_model_plan_sha256"] = prior["plan_sha256"]
        if not plan.get("fixture"):
            require(prior["fixture"] is False and prior["git_dirty"] is False and
                    prior["git_sha"] == provenance()["git_sha"], "dirty or stale diagnostics")
    plan["numeric_integrity"] = dict(parameters, axes_sha256=vg.canonical_sha256(axes),
                                     matrices=matrices, raw=raw_hashes(run),
                                     inputs={key: digest(run, key) for key in paths})
    vg.write_json(run/PLAN, plan)
    commitment = dict(plan_sha256=digest(run, PLAN), axes_sha256=vg.canonical_sha256(axes))
    commit_event(run, "plan.json", commitment)
    vg.write_new_json(run/LOCK, dict(plan_sha256=digest(run, PLAN), axes=axes))
    vg.write_new_json(run/CHECKPOINT, dict(count=0, head=None))
    vg.safe_path(run, ATTEMPTS).mkdir()


def bulk_evidence(run, raw, matrix, excluded=None, extra=()):
    from stats_diagnostics import table
    from validate_design import check_thresholds
    d, q = run/D, run/Q
    meta = d/"samples.csv"
    intake = d/"intake_samples.csv"
    intake = intake if intake.exists() else meta
    before, after = metadata(intake), metadata(meta)
    x, y = table(raw), table(matrix)
    require(set(before) == set(x) and set(after) == set(y), "sample count or ID mismatch")
    sources = [raw, matrix, intake, meta, q/"qc_thresholds.json"]
    for row in extra:
        key = row["sample_id"]
        require(key not in before, "duplicate intake ID")
        before[key] = row.get("unit") or key
    axes = cohort(before, after, excluded or {})
    intake_values = x
    if extra:
        from run_geo import read_counts, subset
        cfg = read(run,D+"/study_config.json")
        archive = vg.safe_path(d,read(run,D+"/manifest.json")["archived_path"])
        require(vg.sha256_file(archive) == cfg["file"]["sha256"], "changed intake archive")
        sources.append(archive)
        intake_values = subset(read_counts(archive,cfg),cfg["samples"])
        require(intake_values[list(x)].eq(x).all().all(), "selected counts differ from source")
    for key, item in axes["samples"]["evidence"].items():
        require(key in intake_values, "missing excluded sample source")
        item["trigger"].update(measurements=int(intake_values[key].notna().sum()),
                               input_total=float(intake_values[key].sum()))
    if excluded and matrix.name == "peaks_qced.csv":
        source = next(d.glob("original_metrics.*"))
        sources.append(source)
        from run_epigenomics import canonical_metrics, table as peak_table
        metrics = canonical_metrics(peak_table(source)).set_index("sample_id")
        for key in excluded:
            values = {k:float(metrics.loc[key,k]) for k in ("frip","tss_enrichment","nsc","rsc")}
            require(values["frip"] < .15 or values["nsc"] < 1.05 or values["rsc"] < .8 or
                    (read(run,D+"/config.json")["assay"] == "bulk_atac" and values["tss_enrichment"] < 6),
                    "no source QC flag for excluded library")
            axes["samples"]["evidence"][key]["trigger"].update(values)
    if excluded and matrix.name == "intensities_qced.csv":
        for key in excluded:
            observed = int((x[key].notna() & x[key].ne(0)).sum())
            require(observed < len(x), "excluded injection lacks missing-signal evidence")
            axes["samples"]["evidence"][key]["trigger"].update(observed=observed, required=len(x))
    thresholds = read(run, Q+"/qc_thresholds.json")
    check_thresholds(thresholds)
    audit = q/"filter_audit.csv"
    if matrix.name in ("peaks_qced.csv", "intensities_qced.csv"):
        require(audit.is_file(), "missing per-feature exclusion evidence")
        sources.append(audit)
        allowed = ({"blacklist", "low_count"} if matrix.name == "peaks_qced.csv" else
                   {"min_completeness", "min_per_group", "rank_deficient", "no_residual_df"})
        decisions = list(rows(audit))
        require([r.get("feature_id", r.get("peak_id")) for r in decisions] == list(x.index), "incomplete filter audit")
        removed = {r.get("feature_id", r.get("peak_id")): r["reason"] for r in decisions if r["reason"] != "kept"}
        require(set(removed.values()) <= allowed, "undeclared filter rule")
        if matrix.name == "peaks_qced.csv":
            black = {r["peak_id"] for r in rows(d/"regions.csv") if r["blacklist"] == "True"}
            sources.extend([d/"regions.csv", d/"intake_manifest.json"])
            support = (x[list(y)] >= thresholds["min_count"]).sum(axis=1)
            require(removed == {k:"blacklist" if k in black else "low_count" for k,n in support.items()
                                if k in black or n < thresholds["min_samples"]}, "peak filter trigger mismatch")
        else:
            observed = x[list(y)].notna() & x[list(y)].ne(0)
            groups = {}
            for row in rows(meta):
                groups.setdefault(row["condition"], []).append(row["sample_id"])
            contrast = read(run,Q+"/model_config.json")["contrast"]
            complete = observed.mean(axis=1) >= thresholds["min_completeness"]
            sufficient = [observed[groups[contrast[k]]].sum(axis=1) >= thresholds["min_per_group"]
                          for k in ("numerator","denominator")]
            import numpy as np
            import pandas as pd
            cfg = read(run,Q+"/model_config.json")
            frame = pd.DataFrame(rows(meta)).set_index("sample_id").loc[list(y)]
            terms = (["unit"] if cfg["use_donor_block"] else []) + (["batch"] if cfg["adjust_for_batch"] else []) + ["condition"]
            design = pd.get_dummies(frame[terms],drop_first=True,dtype=float)
            design["intercept"] = 1.
            design_rank = design.shape[1]
            require(design_rank == len(y.columns)-int(read(run,D+"/design_gate.json")["residual_df"]),
                    "protein design mismatch")
            for key, decision in zip(x.index, decisions):
                n = int(observed.loc[key].sum())
                require(n == int(decision["observed"]), "invalid protein observed count")
                if not complete[key]:
                    reason = "min_completeness"
                elif not all(mask[key] for mask in sufficient):
                    reason = "min_per_group"
                else:
                    rank = int(np.linalg.matrix_rank(design.loc[observed.loc[key]].to_numpy()))
                    require(rank == int(decision["observed_rank"]), "protein rank mismatch")
                    reason = ("rank_deficient" if rank < design_rank else
                              "no_residual_df" if n <= rank else "kept")
                require(reason == decision["reason"], "protein filter trigger mismatch")
    else:
        if (d/"study_config.json").exists():
            from run_geo import expression_filter, validate_config
            cfg = read(run, D+"/study_config.json")
            keep, _ = expression_filter(x, validate_config(cfg), cfg, thresholds)
        else:
            keep = (x[list(y)] >= thresholds["min_count"]).sum(axis=1) >= thresholds["min_samples"]
        removed = dict.fromkeys(x.index[~keep], "low_count")
    axes["features"] = transition(x.index, y.index, removed)
    if audit.exists() and matrix.name in ("peaks_qced.csv", "intensities_qced.csv"):
        triggers = {k:dict(row, observed_samples=int(x.loc[k].notna().sum()))
                    for k,row in zip(x.index, decisions) if k in removed}
    else:
        triggers = {k:dict(observed_counts=x.loc[k,list(y)].tolist()) for k in removed}
    annotate(axes["features"], None, triggers)
    matrices = [raw, matrix]
    if (d/"salmon_gene_estimates.csv").is_file():
        sources.append(d/"salmon_gene_estimates.csv")
        matrices.append(d/"salmon_gene_estimates.csv")
    return axes, sources, matrices


def declare_bulk(run, raw, matrix, excluded=None, extra=()):
    axes, sources, matrices = bulk_evidence(run,raw,matrix,excluded,extra)
    declare(run, axes, sources, [p.relative_to(run).as_posix() for p in matrices],
            thresholds=read(run,Q+"/qc_thresholds.json"), excluded=excluded or {}, kind="bulk")


def locked(run):
    lock = read(run, LOCK)
    require(lock["plan_sha256"] == digest(run, PLAN), "execution plan changed")
    plan = read(run, PLAN)
    config = plan["numeric_integrity"]
    require(vg.canonical_sha256(lock["axes"]) == config["axes_sha256"], "conservation baseline changed")
    require(read(anchor(run), "plan.json") == dict(plan_sha256=lock["plan_sha256"],
            axes_sha256=config["axes_sha256"]), "execution plan changed outside approval")
    require(config["raw"] == raw_hashes(run), "raw inputs changed")
    for key, value in config["inputs"].items():
        require(value == digest(run, key), f"locked input changed {key}")
    validate_registry(run, plan, lock["axes"], config)
    return plan, lock["axes"]


def chain(run, expected=None):
    """Caller holds the attempt lock. A discovered rollback remains fatal after restoration."""
    marker = vg.safe_path(run, MARK)
    store = anchor(run)
    require(not marker.exists() and not (store/MARK).exists(), "attempt ledger tampered")
    try:
        folder = vg.safe_path(run, ATTEMPTS)
        state = read(run, CHECKPOINT)
        names = {p.name for p in folder.iterdir()}
        require(type(state["count"]) is int and state["count"] == len(names), "attempt count changed")
        events = {"policy.json","registry.json","plan.json",".lock"}
        head = last = None
        for seq in range(1, len(names)+1):
            path = folder / f"attempt_{seq:04d}.json"
            last = vg.load_receipt_file(path)
            require(last["seq"] == seq and last["previous"] == head and last["status"] in ("SUCCESS", "FAILED"),
                    "broken chain")
            start_path = f"attempt_starts/start_{seq:04d}.json"
            start = read(run, start_path)
            require(last["start_sha256"] == digest(run, start_path)
                    and all(last[k] == v for k, v in start.items()), "changed attempt start")
            head = vg.sha256_file(path)
            for phase, value in (("start", last["start_sha256"]), ("finish", head)):
                name = f"{seq:08d}.{phase}"
                events.add(name)
                require(read(store,name) == dict(count=seq,head=value), "forked attempt commitment")
        starts = vg.safe_path(run, "attempt_starts")
        require(not starts.exists() or sum(1 for _ in starts.iterdir()) == state["count"], "missing attempt outcome")
        require(head == state["head"] and (expected is None or expected == state), "attempt rollback")
        require({p.name for p in store.iterdir()} == events, "attempt commitment rollback")
        return state, last
    except ERRORS as exc:
        vg._mark(run, MARK, [str(exc)], {})
        vg._mark(store, MARK, [str(exc)], {})
        raise ValueError(f"SANITY_FAIL attempt ledger tampered: {exc}") from exc


def attempt_lock(run):
    return vg.file_lock(vg.safe_path(run, ".attempts.lock"))


def begin(run):
    state, _ = chain(run)
    seq = state["count"]+1
    entry = dict(seq=seq, previous=state["head"], started=vg.now_utc(),
                 plan_sha256=digest(run, PLAN), parameters=read(run, PLAN), **provenance())
    if (run/Q/"qc_thresholds.json").is_file():
        entry["thresholds"] = read(run, Q+"/qc_thresholds.json")
    path = vg.safe_path(run, f"attempt_starts/start_{seq:04d}.json")
    vg.write_new_json(path, entry)
    commit_event(run, f"{seq:08d}.start", dict(count=seq,head=vg.sha256_file(path)))
    return dict(entry, start_sha256=vg.sha256_file(path))


def finish(run, entry, status, message=""):
    seq = entry["seq"]
    path = vg.safe_path(run, f"{ATTEMPTS}/attempt_{seq:04d}.json")
    vg.write_new_json(path, dict(entry, status=status, detail=message, ended=vg.now_utc(),
                                 summary_sha256=digest(run, SUMMARY) if (run/SUMMARY).is_file() else None,
                                 receipt_sha256=digest(run, RECEIPT) if (run/RECEIPT).is_file() else None))
    state = dict(count=seq, head=vg.sha256_file(path))
    commit_event(run, f"{seq:08d}.finish", state)
    vg.write_json(run/CHECKPOINT, state)


def fresh_output(run):
    files = list((run/OUT).iterdir())
    if not files:
        return "pre_model" not in read(run,PLAN)["numeric_integrity"]
    if files != [run/RECEIPT]:
        return False
    record = read(run, RECEIPT)
    return (record.pop("sha256") == vg.canonical_sha256(record) and record["attempts"] == 0
            and record["status"] in ("PASS", "WARN") and
            record == read(run, PLAN)["numeric_integrity"].get("pre_model"))


def history_check(run):
    for marker in (MARK, "SANITY_FAIL.json"):
        require(not os.path.lexists(run/marker), f"historical block {marker}")
    if any(os.path.lexists(run/k) for k in (LOCK, CHECKPOINT, ATTEMPTS, "attempt_starts", LEDGER)) or (
            anchor(run)/"plan.json").exists():
        with attempt_lock(run):
            state, _ = chain(run)
        plan, _ = locked(run)
        if state["count"] or (run/LEDGER).exists():
            check(run, fixture=plan.get("fixture", False))


def inspect_inputs(run, plan, findings):
    from stats_diagnostics import table
    config = plan["numeric_integrity"]
    fixture = plan.get("fixture") is True
    findings.extend(config.get("diagnostics", []))
    allowed = plan.get("allowed_synthetic_markers", [])
    if not fixture:
        for key in sorted(set(config["raw"]) | set(config["inputs"])):
            path = vg.safe_path(run, key)
            markers = MARKERS.findall(key)
            if path.suffix.lower() in (".csv", ".tsv", ".txt", ".json"):
                with path.open(encoding="utf-8-sig") as stream:
                    for line in stream:
                        markers.extend(MARKERS.findall(line))
            if {m.lower() for m in markers} - set(allowed):
                findings.append(finding("SYNTHETIC", key))
    if config["kind"] == "integration" and not config["matrices"]:
        effects = table(run/"02_harmonization/model_inputs/effects.csv", True)
        profiles = effects.pivot(index="feature_id", columns="study", values="effect").astype(float)
        findings.extend(scan(profiles, "study effects", fixture=fixture, allowed=allowed))
    for key in config["matrices"]:
        x = table(run/key)
        conditions = None
        if config["kind"] == "bulk":
            m = table(run/D/"samples.csv", True).set_index("sample_id")
            if "condition" in m and set(x) <= set(m.index):
                conditions = m.loc[x.columns, "condition"]
        elif config["kind"] == "cell":
            donors = table((run/key).with_name("donors.csv"), True).set_index("donor")
            conditions = donors.loc[x.columns, "condition"]
        protein = plan.get("rule_registry", {}).get("kind") == "protein"
        excluded = ()
        if protein and key == config["matrices"][0]:
            excluded = read(run, LOCK)["axes"]["features"]["excluded"]
        findings.extend(scan(x, key, conditions, fixture=fixture, allowed=allowed,
                             missing=protein, excluded_features=excluded))
    for path in [run/OUT/"integration_audit.json", run/Q/"diagnostics/report.json"]:
        if path.is_file():
            findings.extend(vg.load_receipt_file(path)["findings"])
    gate = run/D/"design_gate.json"
    if gate.is_file():
        findings.extend(finding("DESIGN", text, severity="WARN") for text in vg.load_receipt_file(gate).get("warnings", []))
    require(all(item["severity"] == "WARN" for item in findings), "forensic input check blocked")


@contextmanager
def attempt(run):
    """Persist the start before dispatch. A crash leaves an unmatched immutable start."""
    with attempt_lock(run):
        entry = begin(run)
        findings = []
        try:
            plan, axes = locked(run)
            require(plan.get("fixture") is True or not entry["git_dirty"], "live model requires clean Git checkout")
            require(plan.get("fixture") is True or plan["rule_registry"]["git"] ==
                    {key:entry[key] for key in ("git_sha","git_dirty")}, "code changed since QC")
            require(not os.path.lexists(run/"SANITY_FAIL.json"), "diagnostics blocked")
            inspect_inputs(run, plan, findings)
            yield
            locked(run)
            if not plan.get("fixture"):
                require(provenance() == {k: entry[k] for k in ("git_sha", "git_dirty")}, "code changed during model")
            complete(run, plan, axes, findings, entry)
        except BaseException as exc:
            hard = isinstance(exc, ERRORS) or any(f["severity"] == "SANITY_FAIL" for f in findings)
            findings.append(finding("MODEL_BLOCK", str(exc), severity="SANITY_FAIL" if hard else "WARN"))
            entry["findings"] = findings
            receipt(run, findings, attempts=entry["seq"])
            finish(run, entry, "FAILED", str(exc))
            raise
        else:
            finish(run, entry, "SUCCESS")


def required_counts(summary, axes):
    for key, axis in (("samples", "samples"), ("n_samples", "samples"), ("donors", "donors"),
                      ("n_donors", "donors"), ("biological_units", "donors"), ("biological_n_donors", "donors"),
                      ("n_samples_meta", "samples"), ("n_samples_counts", "samples"), ("cells", "cells")):
        if summary.get(key) is not None:
            require(summary[key] == axes[axis]["N_retained"], f"{key} count mismatch")
    if "features_modeled" in summary:
        require(summary["features_modeled"] == axes["features"]["N_retained"], "modeled count mismatch")
    if "features_source" in summary:
        require(summary["features_source"] == axes["features"]["N_input"], "source count mismatch")
    for key, axis in (("sample_ids", "samples"), ("donor_ids", "donors"), ("feature_ids", "features")):
        if key in summary:
            require(sorted(summary[key]) == axes[axis]["retained"], f"{key} mismatch")


def result_tables(run):
    return {p.relative_to(run).as_posix(): digest(run, p.relative_to(run).as_posix())
            for p in sorted((run/OUT).glob("*")) if (p.suffix.lower() in (".csv", ".tsv") or p.name in ("model_attrition.json","runtime.json","sensitivity_summary.json"))
            and p.name != "scientific_claims.csv"}


def primary_tables(config):
    if config["kind"] == "bulk":
        return ["differential_expression.csv"]
    if config["kind"] == "cell":
        names = {"atac.csv":"differential_accessibility.csv", "rna.csv":"differential_expression.csv",
                 "counts.csv":"differential_expression.csv"}
        primary = sorted({names[Path(p).name] for p in config["matrices"]})
        require(primary and primary == sorted(config["primary"]), "missing assay")
        return primary
    require(config["kind"] == "integration", "unknown model family")
    if config["regime"] == "A":
        return ["meta_results.csv"]
    if config["regime"] == "C":
        return ["shared_effects.csv", "concordance.csv"]
    require(config["regime"] in ("B1","B2","B3","B3_unpaired"), "unknown integration")
    return ["factor_scores.csv","loadings.csv","variance_explained.csv"]


def validate_receipt(run, plan, last, result):
    config = plan["numeric_integrity"]
    require(set(result) == set("status findings attempts features_tested passing discordant artifacts fixture raw "
                               "git_sha git_dirty plan_sha256 skipped".split()), "invalid receipt schema")
    require(result["status"] == ("WARN" if result["findings"] else "PASS")
            and isinstance(result["artifacts"],dict) and type(result["fixture"]) is bool
            and all(set(f)=={"severity","view","detail","code"} and f["severity"]=="WARN"
                    for f in result["findings"]), "invalid finding schema")
    require(type(result["attempts"]) is int and isinstance(result["findings"], list)
            and isinstance(result["discordant"],list) and isinstance(result["skipped"],list)
            and type(result["git_dirty"]) is bool and last["parameters"] == plan
            and result["plan_sha256"] == last["plan_sha256"] and result["raw"] == config["raw"]
            and all(result[k] == last[k] for k in ("git_sha","git_dirty")), "inconsistent provenance")
    if not result["fixture"]:
        require(not result["git_dirty"] and plan["rule_registry"]["git"] ==
                {key:result[key] for key in ("git_sha","git_dirty")}, "dirty or inconsistent live receipt")
        if "pre_model" in config:
            prior = config["pre_model"]
            require(prior["plan_sha256"] == config["pre_model_plan_sha256"]
                    and prior["git_dirty"] is False and prior["fixture"] is False and prior["attempts"] == 0
                    and prior["raw"] == result["raw"] and prior["git_sha"] == result["git_sha"]
                    and prior["status"] in ("PASS","WARN"), "pre-model provenance mismatch")
    for name in primary_tables(config):
        key = OUT+"/"+name
        require(key in result["artifacts"] and digest(run,key) == result["artifacts"][key],
                f"missing or changed primary evidence {name}")
    if config["kind"] == "integration" and config["regime"] != "A":
        require(result["passing"] is None and result["features_tested"] is None, "invalid FDR denominator")
    else:
        require(type(result["features_tested"]) is int and type(result["passing"]) is int
                and 0 <= result["passing"] <= result["features_tested"], "invalid testing totals")


def validate_primary_results(run, plan, axes, result=None):
    """Recompute all denominators and reconcile the locked cohort without publishing evidence.

    Completion uses the returned totals. Both initial review and release call check(),
    which additionally compares those totals and row lists with the sealed receipt.
    """
    summary = read(run, SUMMARY)
    if not plan.get("fixture"):
        markers = {m.lower() for m in MARKERS.findall(json.dumps(summary))}
        require(not markers - set(plan.get("allowed_synthetic_markers", [])), "synthetic result marker")
    config = plan["numeric_integrity"]
    kind = config["kind"]
    tables = result_tables(run)
    primary = primary_tables(config) if kind != "integration" or config["regime"] == "A" else []
    for name in primary_tables(config):
        require(OUT+"/"+name in tables, f"missing primary {name}")
    if kind == "bulk":
        require("features_tested" in summary and ("samples" in summary or "biological_units_per_condition" in summary)
                and "fits" not in summary, "missing or invalid bulk summary")
    skipped, families, eligible = [], Counter(), Counter()
    # The runners export a small exact projection of primary rows. Never use
    # a selected claim as its own evidence, including across assay strata.
    selected = {}
    if OUT+"/claims_table.csv" in tables:
        for claim in rows(run/OUT/"claims_table.csv"):
            key = claim["feature_id"]
            if kind == "cell":
                key = cell_key(claim.get("assay", "rna"), claim["cell_type"], key)
            require(key not in selected, "duplicate selected claim")
            selected[key] = claim
    ids, passing, discordant, signs = [], 0, set(), {}
    for name in primary:
        values = {}
        for row in rows(run/OUT/name):
            key = row["feature_id"]
            if kind == "cell":
                key = cell_key(row.get("assay", "rna"), row["cell_type"], key)
                require(int(row["n_donors"]) == len(config["groups"][row["cell_type"]]), "fit donor mismatch")
                family = (row["cell_type"], row.get("assay","rna"))
                families[family] += 1
            elif "n_donors" in row:
                require(int(row["n_donors"]) == axes["donors"]["N_retained"], "result donor mismatch")
            ids.append(key)
            missing = {c.lower() for c,v in row.items() if v in ("","NA")}
            if missing.intersection(("p","pvalue","p_value","padj","fdr")):
                require(not missing.intersection(("p","pvalue","p_value")) or missing.intersection(("padj","fdr")),
                        "adjusted probability without raw test")
                skipped.append(key)
            elif kind == "cell":
                eligible[family] += 1
            if key in selected:
                require(selected.pop(key).items() <= row.items(), f"claim differs from primary row {key}")
            for column, value in row.items():
                if value.strip().lower() in ("nan", "inf", "infinity", "+inf", "-inf", "+infinity", "-infinity"):
                    require(False, f"nonfinite {column}")
                if column.lower() in ("p", "pvalue", "p_value", "padj", "fdr"):
                    vec = values.setdefault(column, [])
                    if value not in ("", "NA"):
                        number = float(value)
                        require(math.isfinite(number) and 0 <= number <= 1, "invalid probability")
                        vec.append(number)
                        passing += int(column.lower() in ("padj", "fdr") and number < .05)
                if "log2foldchange" in column.lower() and value not in ("", "NA"):
                    effect = float(value)
                    require(math.isfinite(effect), "nonfinite effect")
                    if effect:
                        signs.setdefault(key, set()).add(effect > 0)
            if not missing.intersection(("p", "pvalue", "p_value", "padj", "fdr")):
                raw = [float(v) for k,v in row.items() if k.lower() in ("p","pvalue","p_value")]
                adjusted = [float(v) for k,v in row.items() if k.lower() in ("padj","fdr")]
                if raw and adjusted:
                    require(adjusted[0] >= raw[0] - 1e-12, "adjusted probability below raw p-value")
            if float(row.get("direction_concordance", 1)) < 1:
                discordant.add(key)
        require(sum(k.lower() in ("p", "pvalue", "p_value") for k in values)==1,
                "missing or ambiguous p-value vector")
        require(sum(k.lower() in ("fdr", "padj") for k in values)==1,
                "missing or ambiguous FDR vector")
        for column, vec in values.items():
            adjusted = column.lower() in ("padj","fdr")
            require((adjusted and (not vec or set(vec) == {1.0})) or
                    (vec and len(set(vec)) > 1), f"collapsed {column} vector")
    require(not selected, "claim references missing primary row")
    observed = {}
    if primary:
        require(sorted(ids) == axes["features"]["retained"], "conservation violation: result features differ from QC")
        observed["features"] = sorted(ids)
    if kind == "integration":
        integration_results(run, config, axes, signs)
        if config["matrices"]:
            observed["features"] = sorted({r["view"]+"/"+r["feature_id"] for r in rows(run/OUT/"loadings.csv")})
            observed["donors"] = observed["samples"] = sorted({r["donor"] for r in rows(run/OUT/"factor_scores.csv")})
            r2 = {r["view"]:float(r["R2"]) for r in rows(run/OUT/"variance_explained.csv") if r["factor"]=="joint"}
            require(summary["joint_R2"] == r2 and "max_batch_R2" in summary, "latent summary mismatch")
        else:
            if config["regime"] == "C":
                observed["features"] = sorted(r["feature_id"] for r in rows(run/OUT/"shared_effects.csv"))
                require(summary["pairs"] and all(p["shared"] == len(observed["features"]) for p in summary["pairs"]),
                        "invalid pair summary")
            else:
                require(summary["BH_hits"] == passing and summary["direction_conflicts"] == len(discordant),
                        "invalid meta summary")
            from run_integration import parent
            cohort_ids = {}
            for entry_ref in read(run,OUT+"/harmonized_manifest_locked.json")["manifest"]["upstream_runs"]:
                prefix = entry_ref["assay_id"]+"/"
                cohort_ids.update({prefix+k:prefix+v for k,v in metadata(parent(entry_ref)/D/"samples.csv").items()})
            observed.update(samples=sorted(cohort_ids), donors=sorted(set(cohort_ids.values())))
    for name in ("limma_voom.csv", "edger_results.csv", "left_censored.csv", "no_imputation.csv", "qfeatures_limma.csv", "leave_one_out.csv"):
        if (run/OUT/name).is_file():
            for row in rows(run/OUT/name):
                value = row.get("log2FoldChange")
                if value and value != "NA" and float(value):
                    signs.setdefault(row["feature_id"], set()).add(float(value) > 0)
    discordant.update(k for k, v in signs.items() if len(v) > 1)
    if kind == "bulk":
        actual = metadata(run/D/"samples.csv")
        observed.update(samples=sorted(actual), donors=sorted(set(actual.values())))
        require(sorted(actual) == axes["samples"]["retained"] and
                sorted(set(actual.values())) == axes["donors"]["retained"], "modeled cohort changed")
        if "attrition" in summary:
            attrition = summary["attrition"]
            if plan["rule_registry"]["kind"] == "peaks":
                require(attrition["modeled"] == len(ids) and attrition["input"] == axes["features"]["N_input"],
                        "peak attrition mismatch")
            elif plan["rule_registry"]["kind"] == "protein":
                require(attrition["primary"]["modeled"] == len(ids), "protein attrition mismatch")
        if "biological_units_per_condition" in summary:
            units = {}
            for row in rows(run/D/"samples.csv"):
                units.setdefault(row["condition"], set()).add(actual[row["sample_id"]])
            require({k: len(v) for k, v in units.items()} == summary["biological_units_per_condition"],
                    "per-condition donor mismatch")
    if kind == "cell":
        verify_pseudobulk(run)
        obs = list(rows(run/Q/"obs.csv"))
        observed["cells"] = sorted(r["cell_id"] for r in obs)
        observed["samples"] = observed["donors"] = sorted({r["donor"] for r in obs})
        fits = summary["fits"]
        require(set(fits) == set(config["groups"]), "missing fitted stratum")
        for label, donors in config["groups"].items():
            fit = fits[label]
            if "features" in fit or any(Path(p).name == "counts.csv" for p in config["matrices"]):
                require(fit["features"] == families[label,"rna"], "fit feature mismatch")
            else:
                for group, assay in families:
                    if label == group:
                        require(fit[assay]["eligible"] == families[group,assay] and
                                fit[assay]["tested"] == eligible[group,assay], "assay feature mismatch")
            folder = fits[label]["folder"]
            actual = sorted(r["donor"] for r in rows(vg.safe_path(run, f"{OUT}/{folder}/donors.csv")))
            require(actual == donors and fits[label]["donors"] == len(actual), "fit donor IDs changed")
    require(observed == {k:v["retained"] for k,v in axes.items()}, "result axes mismatch")
    if (run/D/"design_gate.json").exists():
        design = read(run, D+"/design_gate.json")
        if design.get("unit_level") == "cell":
            design.pop("n_samples_counts", None)
            require(design["cell_count"] == axes["cells"]["N_retained"], "cell count mismatch")
        required_counts(design, axes)
        if "biological_units_per_condition" in summary and "biological_units_per_condition" in design:
            require(summary["biological_units_per_condition"] == design.get("biological_units_per_condition"),
                    "per-condition donor mismatch")
    tested = len(ids)-len(skipped) if primary else None
    if not primary:
        passing = None
    require(summary.get("features_modeled", len(ids)) == len(ids), "modeled feature mismatch")
    for field in ("features_tested", "features_fdr_available"):
        require(summary.get(field, tested) == tested and type(summary.get(field,tested)) is type(tested),
                f"{field} mismatch")
    required_counts(summary, axes)
    require(summary.get("features_fdr_lt_0_05", passing) == passing, "FDR count mismatch")
    require(summary.get("features_passing", passing) == passing and
            type(summary.get("features_passing",passing)) is type(passing), "passing count mismatch")
    if result is not None:
        require(result["features_tested"] == tested and result["passing"] == passing and
                result["skipped"] == sorted(skipped) and result["discordant"] == sorted(discordant),
                "primary statistics differ from receipt")
    return tables, observed, tested, passing, skipped, discordant


def complete(run, plan, axes, findings, entry):
    tables, observed, tested, passing, skipped, discordant = validate_primary_results(run, plan, axes)
    for seq in range(1, entry["seq"]):
        earlier = read(run, f"{ATTEMPTS}/attempt_{seq:04d}.json")
        findings.extend(earlier.get("findings", []))
    require(all(f["severity"] == "WARN" for f in findings), "prior SANITY_FAIL")
    for warning in (vg.read_json(run/OUT/"runtime.json") or {}).get("model_warnings", []):
        findings.append(finding("MODEL", warning, severity="WARN"))
    archive = vg.safe_path(run, OUT+"/scripts")
    archive.mkdir(exist_ok=True)
    from gate_verify import AUDITOR_SCRIPTS
    for name in ("data_forensics.py", "numeric_report.py", "stats_diagnostics.py", *AUDITOR_SCRIPTS):
        target = vg.safe_path(run, OUT+"/scripts/"+name)
        source = Path(__file__).with_name(name)
        if source.resolve() != target:
            shutil.copyfile(source, target)
    vg.write_json(vg.safe_path(run, LEDGER), dict(axes=axes, results=observed,
                                                plan_sha256=entry["plan_sha256"]))
    hashes = {k: digest(run, k) for k in (SUMMARY, LEDGER, PLAN)}
    receipt(run, findings, attempts=entry["seq"], features_tested=tested, passing=passing,
            skipped=sorted(skipped), plan_sha256=entry["plan_sha256"],
            discordant=sorted(discordant), artifacts={**hashes, **tables}, fixture=plan.get("fixture", False),
            raw=plan["numeric_integrity"]["raw"], git_sha=entry["git_sha"], git_dirty=entry["git_dirty"])


def exclusions(ledger):
    for axis in sorted(ledger["axes"]):
        for key, reason in ledger["axes"][axis]["excluded"].items():
            yield f"Excluded {axis[:-1]} {key} ({reason})"


def report(run, *, full=False):
    result = read(run, RECEIPT)
    lines = [TITLE]
    if (run/LEDGER).exists() or (run/LOCK).exists():
        ledger = read(run, LEDGER if (run/LEDGER).exists() else LOCK)
        for key in sorted(ledger["axes"]):
            axis = ledger["axes"][key]
            lines.append(f"{key.title()} ingested {axis['N_input']}, analyzed {axis['N_retained']}")
        details = list(exclusions(ledger))
        if not full and (len(details)>20 or sum(map(len,details))>1200):
            lines.append(f"Excluded IDs and reasons ({len(details)} entries) in numeric_integrity.txt")
        else:
            lines.extend(details)
    lines += [f"Features tested {result.get('features_tested', 'unavailable')}, FDR passing {result.get('passing', 'unavailable')} (< 0.05)",
              f"Modeling attempts {result['attempts']}"]
    lines.extend(f"{f['severity']} {f['view']} {f['code']} — {f['detail']}" for f in result["findings"])
    lines.append("Discordant directions — " + (", ".join(result.get("discordant", [])) or "none recorded"))
    if result.get("features_tested", False) is None:
        lines = ["Features tested and FDR passing not applicable" if x.startswith("Features tested ") else x for x in lines]
    if result.get("skipped"):
        lines.append("Skipped probability rows: "+", ".join(result["skipped"]))
    if not full and (sum(map(len, lines)) > 1800 or len(lines) > 32):
        lines = [x for x in lines if " ingested " in x or x.startswith((TITLE,"Features tested","Modeling attempts"))]
        lines.append(f"Findings {len(result['findings'])}, discordant directions {len(result.get('discordant',[]))}")
        lines.append("All counts, exclusions, warnings and directions in numeric_integrity.txt")
    return "\n".join(lines)+"\n"


def disclose(run, proposal):
    with proposal.open("a", encoding="utf-8") as stream:
        stream.write("\n## " + report(run))


def check(run, *, fixture=False, expected=None, staging=None, claim_audit=True):
    """Validate history first, including when a stale evidence manifest would also block.
    claim_audit is passed to audit_claims.numeric_errors."""
    with attempt_lock(run):
        state, last = chain(run, expected and expected["attempt_ledger"])
        require(last and last["status"] == "SUCCESS", "unfinished model")
        require(last["receipt_sha256"] == digest(run, RECEIPT), "receipt changed")
        require(last["summary_sha256"] == digest(run, SUMMARY), "summary changed")
        plan, axes = locked(run)
        result = read(run, RECEIPT)
        require(last["plan_sha256"] == digest(run, PLAN) and result["attempts"] == state["count"],
                "attempt plan or count mismatch")
        require(result.pop("sha256") == vg.canonical_sha256(result), "receipt hash mismatch")
        require(result["status"] in ("PASS", "WARN") and all(f["severity"] == "WARN" for f in result["findings"]),
                "forensics blocked")
        require(result["fixture"] is fixture and plan.get("fixture", False) is fixture, "fixture mismatch")
        require(fixture or (last["git_dirty"] is False and re.fullmatch("[a-f0-9]{40,64}", last["git_sha"])),
                "unversioned code")
        validate_receipt(run, plan, last, result)
        validate_primary_results(run, plan, axes, result)
        ledger = read(run, LEDGER)
        require(ledger["plan_sha256"] == last["plan_sha256"] and ledger["axes"] == axes and ledger["results"] == {k: a["retained"] for k, a in axes.items()},
                "conservation mismatch")
        for axis in axes.values():
            rebuilt = transition(axis["input"], axis["retained"], axis["excluded"])
            evidence = axis.get("evidence", {})
            require(set(evidence) == set(axis["excluded"]), "incomplete exclusion evidence")
            rebuilt["N_excluded_by_predeclared_rule"] = dict(Counter(item["rule_id"] for item in evidence.values()))
            require(rebuilt == {k:v for k,v in axis.items() if k != "evidence"}, "invalid ledger")
        required_counts(read(run, SUMMARY), axes)
        require(not os.path.lexists(run/"SANITY_FAIL.json"), "diagnostics blocked")
        require(result["artifacts"] == {**result_tables(run), **{k: digest(run, k) for k in (PLAN, SUMMARY, LEDGER)}},
                "Reviewed evidence changed: artifact hashes changed")
        from audit_claims import numeric_errors
        errors = numeric_errors(run, staging=staging, claim_audit=claim_audit)
        require(not errors, " / ".join(errors[:5]))
        binding = dict(attempt_ledger=state, git_sha=last["git_sha"], git_dirty=last["git_dirty"],
                       raw_sha256=plan["numeric_integrity"]["raw"], receipt_sha256=last["receipt_sha256"])
        require(expected is None or binding == expected, "different numeric evidence")
        return binding


def review(run, fixture, gate=None, files=None):
    expected = gate.get("numeric_integrity") if gate else None
    if fixture and not expected and not any(os.path.lexists(run/p) for p in (LOCK, RECEIPT, LEDGER, CHECKPOINT, MARK, ATTEMPTS)):
        return None  # pre-existing mock-only fixtures without a model
    require(expected or (run/LOCK).is_file(), "missing numeric plan lock")
    binding = check(run, fixture=fixture, expected=expected)
    if gate is not None:
        require(expected == binding, "missing gate binding")
        evidence = {item["path"]: item["sha256"] for item in files}
        for key in (RECEIPT, LEDGER, CHECKPOINT, LOCK, PLAN, SUMMARY):
            require(evidence.get("run/"+key) == digest(run, key), f"unreviewed {key}")
    return binding


def cell_key(assay, kind, feature):
    return json.dumps([assay, kind, feature], ensure_ascii=False, separators=(",", ":"))


def declare_cell(run, raw, canon, original, filtered, groups, skipped, multi=False):
    """Lock each separate feature-testing family, including unsupported or skipped strata."""
    q = run/Q
    axes = cohort(metadata(run/D/"samples.csv"), {k: k for k in set(filtered.obs.donor)}, {})
    axes["cells"] = transition(original[0].obs_names, filtered.obs_names,
                               dict.fromkeys(set(original[0].obs_names)-set(filtered.obs_names), "cell QC"))
    assays = ("atac", "rna") if multi and original[1] is not None else ("atac",) if multi else ("rna",)
    family, matrices, tested = {}, [], set()
    for group in groups:
        if multi:
            kind, folder, meta, _, data = group
            paths = {k: folder/f"{k}.csv" for k in data}
        else:
            tag, kind, counts, meta, _ = group
            data = {"rna": counts}
            paths = {"rna": q/"model_inputs"/tag/"counts.csv"}
        family[kind] = sorted(meta.index)
        for key, counts in data.items():
            matrices.append(paths[key])
            tested.update(cell_key(key, kind, f) for f in counts.columns)
    before, reasons = [], {}
    for kind in sorted(set(original[0].obs.cell_type)):
        for assay, obj in zip(assays, original):
            for f in obj.var_names:
                key = cell_key(assay, kind, f)
                before.append(key)
                if key not in tested:
                    reasons[key] = skipped.get(kind, {}).get("reason", "cell QC or unsupported pseudobulk stratum")
    axes["features"] = transition(before, tested, reasons)
    qc_source = q/"cell_qc.csv"
    audit = {r["cell_id"]:r for r in rows(qc_source)}
    annotate(axes["cells"], "cell_qc", {k:dict(audit=audit[k], retained=0)
                                      for k in axes["cells"]["excluded"]})
    annotate(axes["features"], "unsupported_stratum", {k:dict(eligible_profiles=len(family.get(json.loads(k)[1], [])),
             tested=0) for k in reasons})
    sources = [raw, canon, run/D/("multiome_config.json" if multi else "sc_config.json"), qc_source, q/"filter_audit.csv", q/"qc_decision.json", q/"qc_thresholds.json", q/"obs.csv", run/D/"samples.csv", *matrices]
    sources.extend(p for p in [q/"zero_audit.csv"] if p.is_file())
    sources.extend(sorted({p.with_name("donors.csv") for p in matrices}))
    declare(run, axes, sources, [p.relative_to(run).as_posix() for p in matrices], kind="cell",
            groups=family, thresholds=read(run, Q+"/qc_thresholds.json"),
            cell_source=raw.relative_to(run).as_posix(), multi=multi,
            primary=["differential_accessibility.csv" if k == "atac" else "differential_expression.csv" for k in assays])


def validate_cell_evidence(run, axes, config):
    """Replay cell, feature and donor support from the original assay, not the keep flags."""
    import numpy as np
    import pandas as pd
    multi, limits = config["multi"], config["thresholds"]
    raw = vg.safe_path(run,config["cell_source"])
    qc = run/Q/"cell_qc.csv"
    audit = {r["cell_id"]:r for r in rows(qc)}
    for cell,item in axes["cells"]["evidence"].items():
        require(item == dict(rule_id="cell_qc",reason="cell QC",trigger=dict(audit=audit[cell],retained=0)),
                "incorrect cell trigger")
    for key,item in axes["features"]["evidence"].items():
        group = json.loads(key)[1]
        require(item["rule_id"]=="unsupported_stratum" and
                item["trigger"]==dict(eligible_profiles=len(config["groups"].get(group,[])),tested=0),
                "incorrect feature support trigger")
    if multi:
        import run_multiome
        from chromatin import metrics, cell_filter, donor_design, unsupported, feature_filter
        from multiome_models import aggregate
        a, rna = run_multiome.read_pair(raw)
        measurements = metrics(a,rna)
        keep = cell_filter(measurements,limits).keep.to_numpy()
        assays = {"atac":(a,feature_filter(a.X[keep],limits["min_cells_per_peak"],a.var.blacklist.to_numpy()))}
        if rna is not None:
            assays["rna"] = (rna,feature_filter(rna.X[keep],limits["min_cells_per_gene"],np.zeros(rna.n_vars,bool)))
    else:
        import run_sc
        a, protein = run_sc.read_pair(raw)
        total = np.asarray(a.X.sum(axis=1)).ravel()
        mt = np.asarray(a.X[:,a.var.mt.to_numpy()].sum(axis=1)).ravel()
        measurements = pd.DataFrame(dict(total_counts=total,n_genes_by_counts=a.X.getnnz(axis=1),
            pct_counts_mt=np.divide(mt,total,out=np.full(len(total),np.nan),where=total>0)*100),index=a.obs_names)
        # Scrublet scores are empirical inputs committed before the decision.
        scores = pd.read_csv(qc,dtype={"cell_id":str},float_precision="round_trip").set_index("cell_id")
        keep = ((total >= limits["min_counts"]) & (a.X.getnnz(axis=1) >= limits["min_genes"]) &
                (measurements.pct_counts_mt.to_numpy() <= limits["max_pct_mt"]) &
                (scores.loc[a.obs_names,"doublet_score"].to_numpy() <= limits["max_doublet_score"]))
        if protein is not None:
            measurements["adt_total_counts"] = np.asarray(protein.X.sum(axis=1)).ravel()
            keep &= measurements.adt_total_counts.to_numpy() >= limits["min_adt_counts"]
        genes = a.X[keep].getnnz(axis=0) >= limits["min_cells_per_gene"]
        keep &= np.asarray(a.X[:,genes].sum(axis=1)).ravel()>0
        assays = {"rna":(a,genes)}
    require(sorted(a.obs_names)==axes["cells"]["input"] and sorted(a.obs_names[keep])==axes["cells"]["retained"],
            "cell QC predicate mismatch")
    for field in measurements:
        if field in ("donor","cell_id","paired") or not pd.api.types.is_numeric_dtype(measurements[field]):
            continue
        actual = np.asarray([float(audit[k][field] or "nan") for k in a.obs_names])
        require(np.allclose(actual,measurements[field],equal_nan=True), "cell source measurement mismatch")
    cfg = read(run,D+("/multiome_config.json" if multi else "/sc_config.json"))
    retained, all_keys, groups = [], [], {}
    for kind in sorted(set(a.obs.cell_type)):
        mask = keep & (a.obs.cell_type.to_numpy()==kind)
        frame = a.obs.loc[mask]
        for assay,(obj,_) in assays.items():
            all_keys.extend(cell_key(assay,kind,k) for k in obj.var_names)
        if frame.empty:
            continue
        if multi:
            try:
                meta, design = donor_design(frame,cfg["contrast"]["numerator"])
            except ValueError:
                continue
        else:
            terms = ["batch"] if cfg["batch"] else []
            meta = frame.groupby("donor",observed=True)[["condition",*terms]].first()
            if meta.condition.nunique()!=2 or meta.condition.value_counts().min()<2:
                continue
            if run_sc.fit_design(meta.to_dict("records"),"condition",terms,**cfg["contrast"])["errors"]:
                continue
        groups[kind] = sorted(meta.index)
        for assay,(obj,selected) in assays.items():
            x = obj.X[mask][:,selected]
            if multi:
                counts = pd.DataFrame(aggregate(x,frame.reset_index(drop=True),meta),index=meta.index)
                supported = ~unsupported(counts,design)
            else:
                supported = np.asarray(x.sum(axis=0)).ravel()>0
            retained.extend(cell_key(assay,kind,k) for k in obj.var_names[selected][supported])
    require(groups == config["groups"] and sorted(all_keys)==axes["features"]["input"] and
            sorted(retained)==axes["features"]["retained"], "feature eligibility mismatch")


def verify_pseudobulk(run):
    for name in read(run, PLAN)["numeric_integrity"]["matrices"]:
        target = OUT+"/"+name.split("/model_inputs/")[1]
        require(digest(run, name) == digest(run, target), f"pseudobulk differs from approved matrix {name}")


def integration_evidence(run, doc, decision, views):
    from stats_diagnostics import table
    folder = run/"02_harmonization/model_inputs"
    paths = sorted(folder.glob("*.matrix.csv"))
    triggers = {}
    if paths:
        samples = set().union(*(set(v.meta.donor) for v in views))
        shared = [r["donor"] for r in rows(folder/"donors.csv")]
        require(set(shared) == set.intersection(*(set(v.meta.donor) for v in views)),
                "matched donor intersection mismatch")
        before, retained = [], []
        for view in views:
            selected = table(folder/f"{view.name}.matrix.csv")
            require(list(selected) == shared, "donor order mismatch")
            x = view.x.set_axis(view.meta.donor, axis=1).loc[:, shared]
            variance = x.var(axis=1)
            usable = x.notna().all(axis=1) & (variance > 0)
            ranked = variance[usable].sort_index().sort_values(ascending=False, kind="stable")
            if decision["feature_selection"] == "top_variance":
                ranked = ranked.head(decision["max_features"])
            require(list(selected.index) == list(ranked.index), "variance selection mismatch")
            observed = x.count(axis=1)
            for k in x.index.difference(ranked.index):
                triggers[f"{view.name}/{k}"] = dict(observed=int(observed[k]), required=len(shared),
                    variance=float(variance[k]) if observed[k] >= 2 else None,
                    selected_features=len(ranked))
            before.extend(f"{view.name}/{k}" for k in view.x.index)
            retained.extend(f"{view.name}/{k}" for k in selected.index)
        removed = dict.fromkeys(set(before)-set(retained), "complete variable features and approved variance cap")
    else:
        samples = {}
        reasons = {}
        eligible = Counter()
        from run_integration import effects
        source = {entry["assay_id"]:effects(entry,doc["regime"]=="A")[1].to_dict()
                  for entry in doc["upstream_runs"]}
        shared = set.intersection(*({k for k,v in why.items() if v=="eligible"} for why in source.values()))
        expected = {(study,k):"outside_intersection" if v=="eligible" and k not in shared else v
                    for study,why in source.items() for k,v in why.items()}
        for row in rows(folder/"row_eligibility.csv"):
            require(expected.pop((row["study"],row["feature_id"]),None)==row["reason"],
                    "incorrect eligibility reason")
            if row["reason"] in ("eligible", "outside_intersection"):
                eligible[row["feature_id"]] += 1
            reasons.setdefault(row["feature_id"], set()).add(row["reason"])
        require(not expected, "incomplete eligibility audit")
        before = list(reasons)
        retained = sorted({r["feature_id"] for r in rows(folder/"effects.csv")})
        required = len(doc["upstream_runs"])
        require(retained == sorted(k for k in reasons if eligible[k] == required),
                "eligible feature intersection mismatch")
        removed = {k: ", ".join(sorted(reasons[k])) for k in reasons.keys() - set(retained)}
        triggers = {k:dict(eligible_views=eligible[k], required=required) for k in removed}
        from run_integration import parent
        for entry in doc["upstream_runs"]:
            prefix = entry["assay_id"]+"/"
            for key, donor in metadata(parent(entry)/D/"samples.csv").items():
                samples[prefix+key] = prefix+donor
    if paths:
        axes = cohort({k: k for k in samples}, {k: k for k in shared},
                      dict.fromkeys(samples-set(shared), "outside matched intersection"))
    else:
        axes = cohort(samples, samples, {})
    axes["features"] = transition(before, retained, removed)
    if paths:
        annotate(axes["samples"], "outside_intersection", {k:dict(views=sum(k in set(v.meta.donor) for v in views),
                 required=len(views)) for k in samples-set(shared)})
    annotate(axes["features"], "variance_cap" if paths else "eligibility",
             triggers)
    return axes


def declare_integration(run, doc, decision, fixture, views):
    folder = run/"02_harmonization/model_inputs"
    paths = sorted(folder.glob("*.matrix.csv"))
    axes = integration_evidence(run,doc,decision,views)
    require(read(run,PLAN).get("fixture",False) is fixture, "integration fixture mismatch")
    declare(run, axes, [*folder.glob("*.csv"), run/OUT/"harmonized_manifest_locked.json", run/OUT/"integration_audit.json"],
            [p.relative_to(run).as_posix() for p in paths], kind="integration", regime=doc["regime"], decision=decision)


def integration_results(run, config, axes, signs):
    if config["matrices"]:
        components = config["decision"].get("components", 2)
        for table, field, axis in (("factor_scores.csv", "donor", "donors"), ("loadings.csv", "feature_id", "features")):
            observed = Counter((r["view"], r["factor"], r[field]) for r in rows(run/OUT/table))
            expected = Counter()
            for path in config["matrices"]:
                view = Path(path).name.removesuffix(".matrix.csv")
                ids = axes[axis]["retained"]
                if axis == "features":
                    ids = [f.removeprefix(view+"/") for f in ids if f.startswith(view+"/")]
                expected.update((view, f"F{i+1}", key) for i in range(components) for key in ids)
            require(observed == expected, f"incomplete integration result {table}")
    else:
        for row in rows(run/"02_harmonization/model_inputs/effects.csv"):
            if float(row["effect"]):
                signs.setdefault(row["feature_id"], set()).add(float(row["effect"]) > 0)
        if config["regime"] == "C":
            require(sorted(r["feature_id"] for r in rows(run/OUT/"shared_effects.csv")) == axes["features"]["retained"],
                    "omitted shared features")
