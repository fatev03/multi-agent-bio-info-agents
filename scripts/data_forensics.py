"""Model boundary, numeric evidence and release checks. Verification uses only the standard library."""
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
        reader = csv.DictReader(stream, delimiter="\t" if path.suffix == ".tsv" else ",")
        require(reader.fieldnames and len(set(reader.fieldnames)) == len(reader.fieldnames), f"bad header {path}")
        for row in reader:
            require(None not in row and None not in row.values(), f"malformed row in {path}")
            yield row


def finding(code, detail, view="model", severity="SANITY_FAIL"):
    return dict(code=code, detail=str(detail), view=view, severity=severity)


def scan(x, name, conditions=None, *, fixture=False, allowed=()):
    """Samples are columns. Pearson screening in blocks bounds memory for large cohorts."""
    import numpy as np
    issues = []
    if not fixture:
        markers = {m.lower() for label in (name, *x.columns, *x.index)
                   for m in MARKERS.findall(str(label))} - set(allowed)
        if markers:
            issues.append(finding("SYNTHETIC", sorted(markers), name))
    values = x.to_numpy(dtype=float)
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
    return dict(samples=samples, donors=donors)


def metadata(path):
    result = {}
    for row in rows(path):
        key = row["sample_id"]
        donor = row.get("unit", row.get("donor", row.get("donor_id", key)))
        require(key and donor and key not in result, "invalid sample or donor")
        result[key] = donor
    return result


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
    for key in (Q+"/qc_decision.json", Q+"/model_config.json", D+"/study_config.json", D+"/manifest.json"):
        if (run/key).is_file():
            paths.append(key)
    if (run/Q/"qc_decision.json").is_file() and "thresholds" in parameters:
        decision = read(run, Q+"/qc_decision.json")
        require(decision.get("filter", parameters["thresholds"]) == parameters["thresholds"], "QC decision mismatch")
    require(not (run/"SANITY_FAIL.json").exists(), "pre-model diagnostics blocked")
    if (run/RECEIPT).is_file():
        prior = read(run, RECEIPT)
        require(prior.pop("sha256") == vg.canonical_sha256(prior), "pre-model receipt changed")
        require(prior["status"] in ("PASS", "WARN"), "pre-model diagnostics blocked")
        require(prior.get("raw", {}) == raw_hashes(run), "raw files changed after diagnostics")
        parameters["diagnostics"] = prior["findings"]
    rules = {key: sorted(set(axis["excluded"].values())) for key, axis in axes.items()}
    plan["numeric_integrity"] = dict(parameters, rules=rules, axes_sha256=vg.canonical_sha256(axes),
                                     matrices=matrices, raw=raw_hashes(run),
                                     inputs={key: digest(run, key) for key in paths})
    vg.write_json(run/PLAN, plan)
    vg.write_new_json(run/LOCK, dict(plan_sha256=digest(run, PLAN), axes=axes))
    vg.write_new_json(run/CHECKPOINT, dict(count=0, head=None))
    vg.safe_path(run, ATTEMPTS).mkdir()


def declare_bulk(run, raw, matrix, excluded=None, extra=()):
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
    thresholds = read(run, Q+"/qc_thresholds.json")
    check_thresholds(thresholds)
    audit = q/"filter_audit.csv"
    if audit.exists() and matrix.name in ("peaks_qced.csv", "intensities_qced.csv"):
        sources.append(audit)
        allowed = ({"blacklist", "low_count"} if matrix.name == "peaks_qced.csv" else
                   {"min_completeness", "min_per_group", "rank_deficient", "no_residual_df"})
        decisions = list(rows(audit))
        require([r.get("feature_id", r.get("peak_id")) for r in decisions] == list(x.index), "incomplete filter audit")
        removed = {r.get("feature_id", r.get("peak_id")): r["reason"] for r in decisions if r["reason"] != "kept"}
        require(set(removed.values()) <= allowed, "undeclared filter rule")
    else:
        if (d/"study_config.json").exists():
            from run_geo import expression_filter, validate_config
            cfg = read(run, D+"/study_config.json")
            keep, _ = expression_filter(x, validate_config(cfg), cfg, thresholds)
        else:
            keep = (x[list(y)] >= thresholds["min_count"]).sum(axis=1) >= thresholds["min_samples"]
        removed = dict.fromkeys(x.index[~keep], "low_count")
    axes["features"] = transition(x.index, y.index, removed)
    matrices = [raw, matrix]
    if (d/"salmon_gene_estimates.csv").is_file():
        sources.append(d/"salmon_gene_estimates.csv")
        matrices.append(d/"salmon_gene_estimates.csv")
    declare(run, axes, sources, [p.relative_to(run).as_posix() for p in matrices],
            thresholds=thresholds, excluded=excluded or {}, kind="bulk")


def locked(run):
    lock = read(run, LOCK)
    require(lock["plan_sha256"] == digest(run, PLAN), "execution plan changed")
    plan = read(run, PLAN)
    config = plan["numeric_integrity"]
    require(vg.canonical_sha256(lock["axes"]) == config["axes_sha256"], "conservation baseline changed")
    for key, axis in lock["axes"].items():
        require(sorted(set(axis["excluded"].values())) == config["rules"][key], "undeclared exclusion rule")
    require(config["raw"] == raw_hashes(run), "raw inputs changed")
    for key, value in config["inputs"].items():
        require(value == digest(run, key), f"locked input changed {key}")
    return plan, lock["axes"]


def chain(run, expected=None):
    """Caller holds the attempt lock. A discovered rollback remains fatal after restoration."""
    marker = vg.safe_path(run, MARK)
    require(not marker.exists(), "attempt ledger tampered")
    try:
        folder = vg.safe_path(run, ATTEMPTS)
        state = read(run, CHECKPOINT)
        names = {p.name for p in folder.iterdir()}
        require(type(state["count"]) is int and state["count"] == len(names), "attempt count changed")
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
        starts = vg.safe_path(run, "attempt_starts")
        require(not starts.exists() or sum(1 for _ in starts.iterdir()) == state["count"], "missing attempt outcome")
        require(head == state["head"] and (expected is None or expected == state), "attempt rollback")
        return state, last
    except ERRORS as exc:
        vg._mark(run, MARK, [str(exc)], {})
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
    return dict(entry, start_sha256=vg.sha256_file(path))


def finish(run, entry, status, message=""):
    seq = entry["seq"]
    path = vg.safe_path(run, f"{ATTEMPTS}/attempt_{seq:04d}.json")
    vg.write_new_json(path, dict(entry, status=status, detail=message, ended=vg.now_utc(),
                                 summary_sha256=digest(run, SUMMARY) if (run/SUMMARY).is_file() else None,
                                 receipt_sha256=digest(run, RECEIPT) if (run/RECEIPT).is_file() else None))
    vg.write_json(run/CHECKPOINT, dict(count=seq, head=vg.sha256_file(path)))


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
        findings.extend(scan(x, key, conditions, fixture=fixture, allowed=allowed))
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
            inspect_inputs(run, plan, findings)
            yield
            locked(run)
            if not plan.get("fixture"):
                require(provenance() == {k: entry[k] for k in ("git_sha", "git_dirty")}, "code changed during model")
            complete(run, plan, axes, findings, entry)
        except BaseException as exc:
            hard = isinstance(exc, ValueError) or any(f["severity"] == "SANITY_FAIL" for f in findings)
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
                      ("n_samples_meta", "samples"), ("n_samples_counts", "samples"), ("features_tested", "features")):
        if summary.get(key) is not None:
            require(summary[key] == axes[axis]["N_retained"], f"{key} count mismatch")
    for key, axis in (("sample_ids", "samples"), ("donor_ids", "donors"), ("feature_ids", "features")):
        if key in summary:
            require(sorted(summary[key]) == axes[axis]["retained"], f"{key} mismatch")


def result_tables(run):
    return {p.relative_to(run).as_posix(): digest(run, p.relative_to(run).as_posix())
            for p in sorted((run/OUT).glob("*")) if p.suffix.lower() in (".csv", ".tsv")
            and p.name not in ("scientific_claims.csv", "claim_audit.csv")}


def complete(run, plan, axes, findings, entry):
    summary = read(run, SUMMARY)
    if not plan.get("fixture"):
        markers = {m.lower() for m in MARKERS.findall(json.dumps(summary))}
        require(not markers - set(plan.get("allowed_synthetic_markers", [])), "synthetic result marker")
    config = plan["numeric_integrity"]
    kind = config["kind"]
    tables = result_tables(run)
    if kind == "bulk":
        primary = ["differential_expression.csv"]
    elif kind == "cell":
        primary = config["primary"]
    else:
        primary = ["meta_results.csv"] if config["regime"] == "A" else []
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
            ids.append(key)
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
            if float(row.get("direction_concordance", 1)) < 1:
                discordant.add(key)
        require(any(k.lower() in ("p", "pvalue", "p_value") for k in values), "missing p-value vector")
        require(any(k.lower() in ("fdr", "padj") for k in values), "missing FDR vector")
        for column, vec in values.items():
            require(vec and (len(ids) == 1 or len(set(vec)) > 1), f"collapsed {column} vector")
    require(not selected, "claim references missing primary row")
    if primary:
        require(sorted(ids) == axes["features"]["retained"], "conservation violation: result features differ from QC")
    if kind == "integration":
        integration_results(run, config, axes, signs)
    for name in ("limma_voom.csv", "edger_results.csv", "left_censored.csv", "no_imputation.csv", "qfeatures_limma.csv", "leave_one_out.csv"):
        if (run/OUT/name).is_file():
            for row in rows(run/OUT/name):
                value = row.get("log2FoldChange")
                if value and value != "NA" and float(value):
                    signs.setdefault(row["feature_id"], set()).add(float(value) > 0)
    discordant.update(k for k, v in signs.items() if len(v) > 1)
    if kind == "bulk":
        actual = metadata(run/D/"samples.csv")
        require(sorted(actual) == axes["samples"]["retained"] and
                sorted(set(actual.values())) == axes["donors"]["retained"], "modeled cohort changed")
        if "biological_units_per_condition" in summary:
            units = {}
            for row in rows(run/D/"samples.csv"):
                units.setdefault(row["condition"], set()).add(actual[row["sample_id"]])
            require({k: len(v) for k, v in units.items()} == summary["biological_units_per_condition"],
                    "per-condition donor mismatch")
    if kind == "cell":
        verify_pseudobulk(run)
        fits = summary["fits"]
        require(set(fits) == set(config["groups"]), "missing fitted stratum")
        for label, donors in config["groups"].items():
            folder = fits[label]["folder"]
            actual = sorted(r["donor"] for r in rows(vg.safe_path(run, f"{OUT}/{folder}/donors.csv")))
            require(actual == donors and fits[label]["donors"] == len(actual), "fit donor IDs changed")
    required_counts(summary, axes)
    if (run/D/"design_gate.json").exists():
        design = read(run, D+"/design_gate.json")
        if design.get("unit_level") == "cell":
            design.pop("n_samples_counts", None)
            require(design["cell_count"] == axes["cells"]["N_retained"], "cell count mismatch")
        required_counts(design, axes)
        if "biological_units_per_condition" in summary and "biological_units_per_condition" in design:
            require(summary["biological_units_per_condition"] == design.get("biological_units_per_condition"),
                    "per-condition donor mismatch")
    require(summary.get("features_fdr_lt_0_05", passing) == passing, "FDR count mismatch")
    for seq in range(1, entry["seq"]):
        earlier = read(run, f"{ATTEMPTS}/attempt_{seq:04d}.json")
        findings.extend(earlier.get("findings", []))
    require(all(f["severity"] == "WARN" for f in findings), "prior SANITY_FAIL")
    for warning in (vg.read_json(run/OUT/"runtime.json") or {}).get("model_warnings", []):
        findings.append(finding("MODEL", warning, severity="WARN"))
    archive = vg.safe_path(run, OUT+"/scripts")
    archive.mkdir(exist_ok=True)
    for name in ("data_forensics.py", "numeric_report.py", "audit_claims.py", "stats_diagnostics.py"):
        target = vg.safe_path(run, OUT+"/scripts/"+name)
        source = Path(__file__).with_name(name)
        if source.resolve() != target:
            shutil.copyfile(source, target)
    vg.write_json(vg.safe_path(run, LEDGER), dict(axes=axes, results={k: v["retained"] for k, v in axes.items()},
                                                plan_sha256=entry["plan_sha256"]))
    hashes = {k: digest(run, k) for k in (SUMMARY, LEDGER, PLAN)}
    receipt(run, findings, attempts=entry["seq"], features_tested=len(ids), passing=passing,
            discordant=sorted(discordant), artifacts={**hashes, **tables}, fixture=plan.get("fixture", False),
            raw=config["raw"], git_sha=entry["git_sha"], git_dirty=entry["git_dirty"])


def exclusions(ledger):
    for axis in ("samples", "donors"):
        for key, reason in ledger["axes"][axis]["excluded"].items():
            yield f"Excluded {axis[:-1]} {key} ({reason})"


def report(run):
    result = read(run, RECEIPT)
    lines = [TITLE]
    if (run/LEDGER).exists() or (run/LOCK).exists():
        ledger = read(run, LEDGER if (run/LEDGER).exists() else LOCK)
        for key in ("samples", "donors", "features"):
            axis = ledger["axes"][key]
            lines.append(f"{key.title()} ingested {axis['N_input']}, analyzed {axis['N_retained']}")
        lines.extend(exclusions(ledger))
    lines += [f"Features tested {result.get('features_tested', 'unavailable')}, FDR passing {result.get('passing', 'unavailable')} (< 0.05)",
              f"Modeling attempts {result['attempts']}"]
    lines.extend(f"{f['severity']} {f['view']} {f['code']} — {f['detail']}" for f in result["findings"])
    lines.append("Discordant directions — " + (", ".join(result.get("discordant", [])) or "none recorded"))
    return "\n".join(lines)+"\n"


def disclose(run, proposal):
    with proposal.open("a", encoding="utf-8") as stream:
        stream.write("\n## " + report(run))


def check(run, *, fixture=False, expected=None):
    """Validate history first, including when a stale evidence manifest would also block."""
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
        ledger = read(run, LEDGER)
        require(ledger["plan_sha256"] == last["plan_sha256"] and ledger["axes"] == axes and ledger["results"] == {k: a["retained"] for k, a in axes.items()},
                "conservation mismatch")
        for axis in axes.values():
            require(transition(axis["input"], axis["retained"], axis["excluded"]) == axis, "invalid ledger")
        required_counts(read(run, SUMMARY), axes)
        require(not (run/"SANITY_FAIL.json").exists(), "diagnostics blocked")
        require(result["artifacts"] == {**result_tables(run), **{k: digest(run, k) for k in (PLAN, SUMMARY, LEDGER)}},
                "artifact hashes changed")
        from audit_claims import numeric_errors
        errors = numeric_errors(run)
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
    sources = [raw, canon, q/"qc_decision.json", q/"qc_thresholds.json", q/"obs.csv", run/D/"samples.csv", *matrices]
    sources.extend(sorted({p.with_name("donors.csv") for p in matrices}))
    declare(run, axes, sources, [p.relative_to(run).as_posix() for p in matrices], kind="cell",
            groups=family, thresholds=read(run, Q+"/qc_thresholds.json"),
            primary=["differential_accessibility.csv" if k == "atac" else "differential_expression.csv" for k in assays])


def verify_pseudobulk(run):
    for name in read(run, PLAN)["numeric_integrity"]["matrices"]:
        target = OUT+"/"+name.split("/model_inputs/")[1]
        require(digest(run, name) == digest(run, target), f"pseudobulk differs from approved matrix {name}")


def declare_integration(run, doc, decision, fixture, views):
    from stats_diagnostics import table
    folder = run/"02_harmonization/model_inputs"
    paths = sorted(folder.glob("*.matrix.csv"))
    if paths:
        samples = set().union(*(set(v.meta.donor) for v in views))
        shared = [r["donor"] for r in rows(folder/"donors.csv")]
        before, retained = [], []
        for view in views:
            selected = table(folder/f"{view.name}.matrix.csv")
            require(list(selected) == shared, "donor order mismatch")
            before.extend(f"{view.name}/{k}" for k in view.x.index)
            retained.extend(f"{view.name}/{k}" for k in selected.index)
        removed = dict.fromkeys(set(before)-set(retained), "complete variable features and approved variance cap")
    else:
        samples = {}
        reasons = {}
        for row in rows(folder/"row_eligibility.csv"):
            reasons.setdefault(row["feature_id"], set()).add(row["reason"])
        before = list(reasons)
        retained = sorted({r["feature_id"] for r in rows(folder/"effects.csv")})
        removed = {k: ", ".join(sorted(v)) for k, v in reasons.items() if k not in retained}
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
    plan = vg.read_json(run/PLAN) or {}
    if not plan:
        vg.write_new_json(run/PLAN, dict(fixture=fixture, runner="scripts/run_integration.py"))
    declare(run, axes, [*folder.glob("*.csv"), run/OUT/"harmonized_manifest_locked.json"],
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
