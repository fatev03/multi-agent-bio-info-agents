"""Numeric counterpart to the hand-built critic records in visual gate tests.

These tests deliberately use placeholder files and do not fit a model. Construct
the small records directly so verification still walks the real hash chain.
"""
from unittest.mock import patch

import data_forensics as df
import visual_gate as vg


def freeze_numeric(run, files, fixture=False):
    if not (run/df.SUMMARY).exists():
        vg.write_json(run/df.SUMMARY, {})
    if not (run/df.PLAN).exists():
        vg.write_json(run/df.PLAN, {"fixture": fixture})
    summary = df.read(run, df.SUMMARY)
    if not (run/df.LOCK).exists():
        table = run/df.OUT/"differential_expression.csv"
        if not table.exists():
            table.write_text("feature_id,pvalue,padj\nf0,0.5,0.6\nf1,0.7,0.8\n")
        meta = run/df.D/"samples.csv"
        if not meta.exists():
            meta.parent.mkdir(exist_ok=True)
            meta.write_text("sample_id,condition,unit\n"+"".join(f"s{i},A,d{i}\n" for i in range(6)))
        samples = df.metadata(meta)
        axes = df.cohort(samples,samples,{})
        features = [row["feature_id"] for row in df.rows(table)]
        axes["features"] = df.transition(features,features,{})
        summary.setdefault("samples",len(samples))
        summary.setdefault("features_tested",len(features))
        vg.write_json(run/df.SUMMARY,summary)
        thresholds = {"min_count":10, "min_samples":2}
        if not (df.anchor(run)/"policy.json").exists():
            df.preregister(run,"bulk",thresholds)
        with patch.object(df, "provenance", return_value=dict(git_sha="1"*40, git_dirty=False)):
            df.register(run, "bulk", thresholds)
        df.declare(run, axes, [], [], kind="bulk", thresholds=thresholds)
        with patch.object(df, "provenance", return_value=dict(git_sha="1"*40, git_dirty=False)):
            entry = df.begin(run)
        df.complete(run,df.read(run,df.PLAN),axes,[],entry)
        df.finish(run, entry, "SUCCESS")
    for key in (df.RECEIPT, df.LEDGER, df.CHECKPOINT, df.LOCK, df.PLAN, df.SUMMARY):
        files.append(dict(path="run/"+key, sha256=df.digest(run, key), bytes=(run/key).stat().st_size, copied=True))
    return df.check(run, fixture=fixture)


def rebind_model(run):
    """Simulate a new fit after a deliberate input mutation in the donor resolver tests."""
    plan = df.read(run, df.PLAN)
    lock = df.read(run, df.LOCK)
    plan["rule_registry"]["git"] = dict(git_sha="1"*40,git_dirty=False)
    # These resolver cases intentionally re-review an edited SC configuration.
    # Preserve the empirical QC and every other input binding.
    key = "01_download/sc_config.json"
    if key in plan["numeric_integrity"]["inputs"]:
        plan["numeric_integrity"]["inputs"][key] = df.digest(run,key)
    vg.write_json(run/df.PLAN,plan)
    vg.write_json(df.anchor(run)/"registry.json",plan["rule_registry"])
    vg.write_json(run/df.LOCK, dict(lock, plan_sha256=df.digest(run, df.PLAN)))
    # This test explicitly simulates a separately authorized copy.
    vg.write_json(df.anchor(run)/"plan.json",dict(plan_sha256=df.digest(run,df.PLAN),
                  axes_sha256=vg.canonical_sha256(lock["axes"])))
    with df.attempt_lock(run):
        with patch.object(df, "provenance", return_value=dict(git_sha="1"*40, git_dirty=False)):
            entry = df.begin(run)
        df.complete(run, plan, lock["axes"], [], entry)
        df.finish(run, entry, "SUCCESS")
    proposal = run/"05_review/stage2_proposal.md"
    proposal.write_text(proposal.read_text().split("## "+df.TITLE)[0])
    df.disclose(run, proposal)
    for name in ("01_download/design_gate.json", "02_qc_and_prep/threshold_gate.json"):
        gate = run/name
        report = vg.load_json_strict(gate)
        for item in report["inputs"].values():
            item["sha256"] = vg.sha256_file(gate.parent/item["path"])
        vg.write_json(gate, report)
