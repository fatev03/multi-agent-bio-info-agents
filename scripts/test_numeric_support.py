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
        axes = {}
        for key, n in (("samples", 6), ("donors", 6), ("features", 1)):
            ids = [f"{key[0]}{i}" for i in range(summary.get("features_tested" if key == "features" else key, n))]
            axes[key] = df.transition(ids, ids, {})
        table = run/df.OUT/"differential_expression.csv"
        if not table.exists():
            table.write_text("feature_id,pvalue,padj\nf0,0.5,0.5\n")
        with patch.object(df, "provenance", return_value=dict(git_sha="1"*40, git_dirty=False)):
            df.register(run, "bulk", {"min_count":10})
        df.declare(run, axes, [], [], kind="bulk", thresholds={"min_count":10})
        with patch.object(df, "provenance", return_value=dict(git_sha="1"*40, git_dirty=False)):
            entry = df.begin(run)
        vg.write_json(run/df.LEDGER, dict(axes=axes, results={k: v["retained"] for k, v in axes.items()},
                                         plan_sha256=entry["plan_sha256"]))
        hashes = {k: df.digest(run, k) for k in (df.SUMMARY, df.LEDGER, df.PLAN)}
        df.receipt(run, [], attempts=1, features_tested=axes["features"]["N_retained"], passing=0,
                   discordant=[], skipped=[], raw=df.raw_hashes(run), git_sha=entry["git_sha"],
                   git_dirty=False, plan_sha256=entry["plan_sha256"], artifacts={**hashes, **df.result_tables(run)}, fixture=fixture)
        df.finish(run, entry, "SUCCESS")
    for key in (df.RECEIPT, df.LEDGER, df.CHECKPOINT, df.LOCK, df.PLAN, df.SUMMARY):
        files.append(dict(path="run/"+key, sha256=df.digest(run, key), bytes=(run/key).stat().st_size, copied=True))
    return df.check(run, fixture=fixture)


def rebind_model(run):
    """Simulate a new fit after a deliberate input mutation in the donor resolver tests."""
    plan = df.read(run, df.PLAN)
    lock = df.read(run, df.LOCK)
    plan["rule_registry"]["git"] = dict(git_sha="1"*40,git_dirty=False)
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
