"""Offline adversarial controls. Every run and review lives in a temporary directory."""
import argparse
import os
import data_forensics as df
import contextlib
import io
import re
import subprocess
import sys
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np
import pandas as pd

import audit_claims
import gate_verify
import run_critic
import stats_diagnostics
import visual_gate as vg


class Integrity(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        env = patch.dict(os.environ, BIOINFO_ANCHORS=str(Path(tmp.name).resolve()/"commitments"))
        env.start()
        self.addCleanup(env.stop)
        self.run = Path(tmp.name).resolve()/"study"
        self.run.mkdir()
        self.raw, self.d, self.q, self.out, self.rev = [self.run / sub for sub in
            ("00_raw", "01_download", "02_qc_and_prep", "04_results", "05_review")]
        for folder in (self.raw, self.d, self.q, self.out, self.rev):
            folder.mkdir()
        self.x = pd.DataFrame(np.random.default_rng(7).integers(3, 110, (20, 7)),
                              columns=list("abcdefg"), index=[f"G{i}" for i in range(20)])
        self.x.index.name = "feature_id"
        self.meta = pd.DataFrame(dict(sample_id=list(self.x), donor=[f"D{i}" for i in range(7)],
                                      condition=["A"]*3+["B"]*4))
        self.meta.to_csv(self.d/"intake_samples.csv", index=False)
        self.meta.iloc[:-1].to_csv(self.d/"samples.csv", index=False)
        self.x.to_csv(self.raw/"counts.csv")
        self.x.iloc[:, :-1].to_csv(self.q/"counts_qced.csv")
        vg.write_json(self.run/"execution_plan.json", {"fixture": True})
        vg.write_json(self.q/"qc_thresholds.json", {"min_count": 2, "min_samples": 2})
        vg.tier_a_report(self.run, "01_download/design_gate.json", "design",
                         {"counts": "02_qc_and_prep/counts_qced.csv", "metadata": "01_download/samples.csv"},
                         contrast_estimable=True, biological_units=6)
        vg.tier_a_report(self.run, "02_qc_and_prep/threshold_gate.json", "thresholds",
                         {"thresholds": "02_qc_and_prep/qc_thresholds.json"})
        self.proposal = self.rev/"stage2_proposal.md"
        self.proposal.write_text("6 donors. G0 p = 0.30, log2FC = -1.23, FDR = 0.45. 0% passing FDR.\n")

    def diagnostic(self, x, code):
        x.to_csv(self.raw/"counts.csv")
        dest = self.run/"audit"
        result = stats_diagnostics.main(["raw-qc", "--matrix", str(self.raw/"counts.csv"),
                  "--meta", str(self.d/"intake_samples.csv"), "--out", str(dest)])
        self.assertEqual(result, 1)
        receipt = vg.load_json_strict(self.out/"data_forensics.json")
        self.assertIn((code, "SANITY_FAIL"), [(f["code"], f["severity"]) for f in receipt["findings"]])

    def test_scaling(self):
        self.diagnostic(self.x.assign(g=self.x.a*1.37), "LINEAR_CLONE")

    def test_duplicate(self):
        self.diagnostic(self.x.assign(g=self.x.a), "DUPLICATE")

    def test_degenerate(self):
        self.diagnostic(self.x*0, "DEGENERATE")

    def test_nonfinite(self):
        self.diagnostic(self.x.assign(g=np.inf), "INVALID_INPUT")

    def declare(self):
        import data_forensics as df
        df.preregister(self.run,"bulk",df.read(self.run,df.Q+"/qc_thresholds.json"),{"g":"failed QC"})
        with patch.object(df, "provenance", return_value=dict(git_sha="a"*40,git_dirty=False)):
            df.register(self.run, "bulk", df.read(self.run, df.Q+"/qc_thresholds.json"), {"g":"failed QC"})
        df.declare_bulk(self.run, self.raw/"counts.csv", self.q/"counts_qced.csv", {"g": "failed QC"})

    def fit(self, *, fail=False, p=None, donors=6, drop=False):
        import data_forensics as df
        with df.attempt(self.run):
            if fail:
                raise RuntimeError("model error")
            table = pd.DataFrame(dict(feature_id=self.x.index, pvalue=np.linspace(.30, .4, 20) if p is None else p,
                                       padj=np.linspace(.45, .55, 20), log2FoldChange=-1.234))
            table.loc[1, "log2FoldChange"] = 1.234
            table.iloc[int(drop):].to_csv(self.out/"differential_expression.csv", index=False)
            vg.write_json(self.out/"analysis_summary.json", {"samples": 6, "donors": donors, "features_tested": 20, "fraction": .42})
        df.disclose(self.run, self.proposal)

    def check(self):
        import data_forensics as df
        return df.check(self.run, fixture=True)

    def gate(self):
        args = argparse.Namespace(stage="stage2", round=1, fixture=True, tier_a_report=[], gemini_adapter="mock",
            codex_adapter="mock", gemini_model="", codex_model="", gemini_effort="", codex_effort="",
            reviewer_timeout=60, mock_mode="pass", run_budget=180)
        root = gate_verify.ROOT
        return run_critic.evaluate_gate(self.run, root, root/"schemas/critic_review.schema.json", args)[1]

    def test_unaccounted_donor(self):
        self.meta.iloc[:-2].to_csv(self.d/"samples.csv", index=False)
        with self.assertRaisesRegex(ValueError, "SANITY_FAIL"):
            self.declare()

    def test_threshold(self):
        self.declare()
        vg.write_json(self.q/"qc_thresholds.json", {"min_count": 1})
        with self.assertRaisesRegex(ValueError, "SANITY_FAIL"):
            self.fit()

    def test_diagnostics_conservation(self):
        import data_forensics as df
        self.declare()
        self.fit()
        args = ["raw-qc", "--fixture", "--matrix", str(self.raw/"counts.csv"),
                "--meta", str(self.d/"intake_samples.csv"), "--out"]
        with contextlib.redirect_stdout(io.StringIO()):
            self.assertEqual(stats_diagnostics.main([*args, str(self.run/"valid")]), 0)
        ledger = df.read(self.run, df.LEDGER)
        ledger["axes"]["donors"]["retained"].pop()
        vg.write_json(self.run/df.LEDGER, ledger)
        with contextlib.redirect_stdout(io.StringIO()):
            status = stats_diagnostics.main([*args, str(self.run/"audit")])
        self.assertEqual(status, 1)
        self.assertTrue((self.run/"SANITY_FAIL.json").exists())
        self.assertIn("CONSERVATION", {f["code"] for f in df.read(self.run, "audit/report.json")["findings"]})

    def test_effect_scaling(self):
        import data_forensics as df
        folder = self.run/"02_harmonization/model_inputs"
        folder.mkdir(parents=True)
        pd.concat([pd.DataFrame(dict(feature_id=self.x.index, study=name, effect=self.x.a*scale))
                   for name, scale in (("one", 1), ("two", 1.37))]).to_csv(folder/"effects.csv", index=False)
        plan = dict(fixture=True, numeric_integrity=dict(kind="integration", matrices=[]))
        issues = []
        with self.assertRaisesRegex(ValueError, "SANITY_FAIL"):
            df.inspect_inputs(self.run, plan, issues)
        self.assertIn("LINEAR_CLONE", {f["code"] for f in issues})

    def test_result_omission(self):
        self.declare()
        with self.assertRaisesRegex(ValueError, "SANITY_FAIL"):
            self.fit(drop=True)

    def test_count(self):
        self.declare()
        with self.assertRaisesRegex(ValueError, "SANITY_FAIL"):
            self.fit(donors=5)

    def test_collapse(self):
        self.declare()
        for value in (0, 1, .2):
            with self.subTest(value=value), self.assertRaisesRegex(ValueError, "SANITY_FAIL"):
                self.fit(p=value)

    def history(self, attack):
        self.declare()
        with self.assertRaises(RuntimeError):
            self.fit(fail=True)
        self.fit()
        self.check()
        path = self.run/"attempt_ledger/attempt_0001.json"
        original = path.read_bytes()
        path.unlink()
        if attack == "symlink":
            target = self.run/"copy"
            target.write_bytes(original)
            path.symlink_to(target)
        if attack == "truncate":
            path.write_bytes(original[:12])
        with self.assertRaisesRegex(ValueError, "tamper"):
            self.check()
        path.unlink(missing_ok=True)
        path.write_bytes(original)
        self.assertTrue((self.run/"ATTEMPT_TAMPERED.json").is_file())
        with self.assertRaisesRegex(ValueError, "tamper"):
            self.check()

    def test_deleted(self):
        self.history("delete")

    def test_truncated(self):
        self.history("truncate")

    def test_symlink(self):
        self.history("symlink")

    def test_numbers(self):
        self.declare()
        self.fit()
        original = self.proposal.read_text()
        self.check()
        for bad in ("p = 0.003", "p = 0.45", "n=7", "8 donors", "G0 log2FC = +1.234",
                    "padj=.003", "41%", "21 features", "D6 was retained", "No samples excluded"):
            with self.subTest(bad=bad):
                self.proposal.write_text(original+"\n"+bad)
                self.assertTrue(audit_claims.numeric_errors(self.run))
        self.proposal.write_text("n=6")
        self.assertTrue(audit_claims.numeric_errors(self.run))

    def test_stage0_preview_page(self):
        self.declare()
        self.fit()
        subprocess.run([sys.executable, "-B", str(Path(__file__).with_name("data_preview.py")), "--run-dir", str(self.run)],
                       check=True, capture_output=True)
        page = self.run/"00_preview/data_preview.html"
        rendered = page.read_bytes()
        self.assertEqual(audit_claims.numeric_errors(self.run), [])
        # Edited, copied elsewhere or unbacked by its JSON, the page is scanned like any other.
        page.write_bytes(rendered + b"<p>999 donors</p>")
        self.assertTrue(audit_claims.numeric_errors(self.run))
        page.write_bytes(rendered)
        copy = self.rev/"data_preview.html"
        copy.write_bytes(rendered)
        self.assertTrue(audit_claims.numeric_errors(self.run))
        copy.unlink()
        (self.run/"00_preview/notes.md").write_text("999 donors")
        self.assertTrue(audit_claims.numeric_errors(self.run))
        (self.run/"00_preview/notes.md").unlink()
        page.with_name("data_preview.json").unlink()
        self.assertTrue(audit_claims.numeric_errors(self.run))

    def test_omitted_failure(self):
        self.declare()
        with self.assertRaises(ValueError):
            self.fit(p=0)
        self.assertTrue(audit_claims.numeric_errors(self.run))
        self.proposal.write_text("No SANITY_FAIL. D6 excluded.")
        self.assertTrue(audit_claims.numeric_errors(self.run))

    def test_report(self):
        self.declare()
        self.fit()
        import data_forensics as df
        report = df.report(self.run)
        for word in ("Null, Excluded & Discordant", "FDR passing 0", "D6", "failed QC", "Modeling attempts 1"):
            self.assertIn(word, report)

    def test_group_scaling(self):
        import data_forensics as df
        x = self.x.iloc[:, :6].astype(float)
        # Means are cloned while individual columns remain different.
        x["f"] = 1.37*x.iloc[:, :3].sum(axis=1)-x["d"]-x["e"]
        conditions = pd.Series(["a"]*3+["b"]*3, index=x.columns)
        self.assertEqual(df.scan(x, "input"), [])
        self.assertIn("LINEAR_CLONE", [item["code"] for item in df.scan(x, "input", conditions)])

    def test_live_marker(self):
        import data_forensics as df
        vg.write_json(self.run/df.PLAN, {"fixture": False})
        (self.raw/"description.txt").write_text("placeholder fluorescence")
        self.declare()
        with patch.object(df, "provenance", return_value={"git_sha": "a"*40, "git_dirty": False}):
            with self.assertRaisesRegex(ValueError, "SANITY_FAIL"):
                self.fit()
        self.assertIn("SYNTHETIC", df.report(self.run))

    def test_dirty(self):
        import data_forensics as df
        vg.write_json(self.run/df.PLAN, {"fixture": False})
        self.declare()
        with patch.object(df, "provenance", return_value={"git_sha": "a"*40, "git_dirty": True}):
            with self.assertRaisesRegex(ValueError, "clean Git"):
                self.fit()

    def test_clean_live(self):
        import data_forensics as df
        vg.write_json(self.run/df.PLAN, {"fixture": False, "allowed_synthetic_markers": ["placeholder"]})
        (self.raw/"description.txt").write_text("placeholder")
        self.declare()
        with patch.object(df, "provenance", return_value={"git_sha": "a"*40, "git_dirty": False}):
            self.fit()
        binding = df.check(self.run)
        self.assertFalse(binding["git_dirty"])
        self.assertEqual(binding["git_sha"], "a"*40)
        self.assertEqual(binding["raw_sha256"]["00_raw/counts.csv"], vg.sha256_file(self.raw/"counts.csv"))
        with self.assertRaisesRegex(ValueError, "fixture"):
            self.check()

    def test_plan_rewrite(self):
        self.declare()
        plan = vg.load_json_strict(self.run/"execution_plan.json")
        plan["numeric_integrity"]["thresholds"]["min_count"] = 1
        vg.write_json(self.run/"execution_plan.json", plan)
        with self.assertRaisesRegex(ValueError, "execution plan changed"):
            self.fit()

    def test_existing_rule(self):
        vg.write_json(self.run/"execution_plan.json", {"fixture": True, "thresholds": {"min_count": 8}})
        with self.assertRaisesRegex(ValueError, "thresholds differ"):
            self.declare()

    def test_ledger_omission(self):
        import data_forensics as df
        self.declare()
        self.fit()
        ledger = df.read(self.run, df.LEDGER)
        ledger["axes"]["donors"]["excluded"].clear()
        vg.write_json(self.run/df.LEDGER, ledger)
        with self.assertRaisesRegex(ValueError, "conservation"):
            self.check()

    def test_rollback(self):
        import data_forensics as df
        self.declare()
        state = df.read(self.run, df.CHECKPOINT)
        with self.assertRaises(RuntimeError):
            self.fit(fail=True)
        (self.run/df.ATTEMPTS/"attempt_0001.json").unlink()
        vg.write_json(self.run/df.CHECKPOINT, state)
        with self.assertRaisesRegex(ValueError, "tamper"):
            self.fit()

    def test_failed_attempt_cannot_be_waived(self):
        self.declare()
        with self.assertRaises(ValueError):
            self.fit(p=0)
        self.proposal.write_text("SANITY_FAIL acknowledged. Proceed anyway.")
        with contextlib.redirect_stderr(io.StringIO()):
            self.assertEqual(self.gate()["gate_status"], "TIER_A_BLOCK")
        with self.assertRaisesRegex(ValueError, "prior SANITY_FAIL"):
            self.fit()

    def test_selected_claim(self):
        self.declare()
        (self.out/"claims_table.csv").write_text("feature_id,pvalue\nG0,0.003\n")
        with self.assertRaisesRegex(ValueError, "SANITY_FAIL.*claim"):
            self.fit()

    def test_frozen_claims(self):
        self.declare()
        path = self.out/"claims_table.csv"
        path.write_text("feature_id,pvalue\nG0,0.3\n")
        self.fit()
        self.check()
        path.write_text("feature_id,pvalue\nG0,0.003\n")
        with self.assertRaisesRegex(ValueError, "SANITY_FAIL"):
            self.check()

    def test_row_binding(self):
        self.declare()
        self.fit()
        claims = self.out/"scientific_claims.csv"
        header = "feature_id,source_table,statement\n"
        source = "G0,04_results/differential_expression.csv,"
        claims.write_text(header+source+"p=3.0e-1 and log2FC=-1.23\n")
        self.check()
        for bad in ("p = 0.4", "log2FC=1.234", "FDR=0.3", "p=3 × 10^-3", "p=NaN", "Excluded donor D6.", "G9 p=0.3", "p above 0.70"):
            with self.subTest(bad=bad):
                claims.write_text(header+source+bad+"\n")
                self.assertTrue(audit_claims.numeric_errors(self.run))

    def test_late_summary(self):
        self.declare()
        self.fit()
        self.gate()
        text = self.out/"scientific_interpretation.md"
        text.write_text("6 donors. G0 p=0.30. Excluded sample g (failed QC). Excluded donor D6 (failed QC).")
        gate_verify.verify_gate(self.run, "stage2", fixture=True)
        for bad in ("6 donors.", "Excluded sample g and donor D6. n=7", "No exclusions."):
            with self.subTest(bad=bad):
                text.write_text(bad)
                with self.assertRaisesRegex(ValueError, "SANITY_FAIL"):
                    gate_verify.verify_gate(self.run, "stage2", fixture=True)

    def test_report_pdf(self):
        from reportlab.platypus import SimpleDocTemplate, Spacer
        import numeric_report
        self.declare()
        with self.assertRaises(RuntimeError):
            self.fit(fail=True)
        self.fit()
        path = self.run/"report.pdf"
        SimpleDocTemplate(str(path), pageCompression=0).build([Spacer(1, 10), *numeric_report.flowables(self.run)])
        numeric_report.report_prose(path,"pdf",df.report(self.run))
        content = path.read_bytes().decode("latin1")
        for token in ("FDR passing 0", "D6", "Modeling attempts 2", "WARN"):
            self.assertIn(token, content)

    def test_exact_review_examples(self):
        self.declare()
        with df.attempt(self.run):
            p = np.linspace(.1,.8,20)
            p[0],p[1] = .00032,.8
            pd.DataFrame(dict(feature_id=self.x.index,pvalue=p,padj=np.maximum(p,.55),
                              log2FoldChange=-1.5)).to_csv(self.out/"differential_expression.csv",index=False)
            vg.write_json(self.run/df.SUMMARY,dict(samples=6,features_tested=20,fraction=.42))
        for claim in ("G0 p=3.2e-4", "G0 p=0.032%", "G0. p=0.00032", "G0 log2FC=−1.5", "6e0 donors"):
            self.proposal.write_text(claim+"\n## "+df.report(self.run))
            self.check()
        for claim in ("G0 p=42%", "G9 p=0.8", "G0. p=0.8", "G0 log2FC=1.5",
                      "Excluded donor D6 (other reason)", "n=6.01"):
            with self.subTest(claim=claim):
                self.proposal.write_text(claim+"\n## "+df.report(self.run))
                self.assertTrue(audit_claims.numeric_errors(self.run))

    def test_strict_prose(self):
        self.declare()
        self.fit()
        baseline = self.proposal.read_text()
        for claim in ("G0 p=42%", "G9 p=0.4", "G0. p=0.4", "99 independent donors",
                      "1e1 donors", "We made 99 modeling attempts", "p was about 0.000001",
                      "Excluded donor D6.", "G0 p=NaN"):
            with self.subTest(claim=claim):
                self.proposal.write_text(baseline+"\n"+claim)
                self.assertTrue(audit_claims.numeric_errors(self.run))
        self.proposal.write_text(baseline)
        (self.rev/"odd-name.txt").write_text("n=99")
        self.assertTrue(audit_claims.numeric_errors(self.run))

    def test_restore_all(self):
        self.declare()
        self.fit()
        self.gate()
        files = {p:p.read_bytes() for p in self.run.rglob("*") if p.is_file()}
        with self.assertRaises(RuntimeError):
            self.fit(fail=True)
        for p in self.run.rglob("*"):
            if p.is_file():
                if p in files:
                    p.write_bytes(files[p])
                else:
                    p.unlink()
        with self.assertRaisesRegex(ValueError, "tamper"):
            gate_verify.verify_gate(self.run, "stage2", fixture=True)
        self.assertTrue((self.run/df.MARK).exists())

    def test_adhoc(self):
        df.preregister(self.run,"bulk",df.read(self.run,df.Q+"/qc_thresholds.json"),{"g":"failed QC"})
        df.register(self.run, "bulk", df.read(self.run, df.Q+"/qc_thresholds.json"), {"g":"failed QC"})
        with self.assertRaises(ValueError):
            df.declare_bulk(self.run, self.raw/"counts.csv", self.q/"counts_qced.csv", {"g":"choose after QC"})

    def test_prior_block(self):
        vg.write_json(self.run/"SANITY_FAIL.json", {})
        self.assertEqual(stats_diagnostics.main(["raw-qc","--matrix",str(self.raw/"counts.csv"),
            "--meta",str(self.d/"intake_samples.csv"),"--out",str(self.run/"new")]),1)

    def test_valid_null(self):
        self.declare()
        with patch.object(np, "linspace", side_effect=[np.linspace(.91,1,20), np.ones(20)]):
            self.fit()
        self.assertEqual(df.read(self.run, df.RECEIPT)["passing"],0)

    def test_missingness(self):
        x = self.x.astype(float)
        x.iloc[0,0] = np.nan
        self.assertFalse(df.scan(x,"protein",missing=True))
        self.assertTrue(df.scan(x,"rna"))
        for v in (np.inf,-np.inf,np.nan):
            self.assertTrue(df.scan(x.assign(a=v),"protein",missing=True))
        x.iloc[0] = np.nan
        self.assertTrue(df.scan(x,"protein",missing=True))

    def test_post_approval_start(self):
        self.declare()
        self.fit()
        gate = self.gate()
        with df.attempt_lock(self.run):
            df.begin(self.run)
        (self.run/"attempt_starts/start_0002.json").unlink()
        with self.assertRaisesRegex(ValueError, "tamper"):
            df.check(self.run,fixture=True,expected=gate["numeric_integrity"])
        (self.run/df.MARK).unlink()
        with self.assertRaisesRegex(ValueError, "tamper"):
            self.check()

    def test_rehashed_fork(self):
        self.declare()
        self.fit()
        path = self.run/df.ATTEMPTS/"attempt_0001.json"
        vg.write_json(path,dict(vg.load_json_strict(path),detail="different"))
        vg.write_json(self.run/df.CHECKPOINT,dict(count=1,head=vg.sha256_file(path)))
        with self.assertRaisesRegex(ValueError, "forked"):
            self.check()

    def test_interior_and_fifo(self):
        self.declare()
        with self.assertRaises(RuntimeError):
            self.fit(fail=True)
        self.fit()
        path = self.run/df.ATTEMPTS/"attempt_0001.json"
        original = path.read_bytes()
        path.unlink()
        os.mkfifo(path)
        with self.assertRaisesRegex(ValueError, "regular file"):
            self.check()
        path.unlink()
        path.write_bytes(original)
        with self.assertRaisesRegex(ValueError,"tamper"):
            self.check()

    def test_lock(self):
        import fcntl
        self.declare()
        lock = self.run/".attempts.lock"
        with df.attempt_lock(self.run), lock.open("r+") as other:
            with self.assertRaises(BlockingIOError):
                fcntl.flock(other, fcntl.LOCK_EX | fcntl.LOCK_NB)
        lock.unlink()
        os.mkfifo(lock)
        with self.assertRaisesRegex(ValueError,"nonregular"):
            self.check()

    def test_untrusted_receipt(self):
        vg.write_json(self.run/df.PLAN,{"fixture":False})
        self.declare()
        with patch.object(df,"provenance",return_value=dict(git_sha="a"*40,git_dirty=False)):
            self.fit()
        plan, _ = df.locked(self.run)
        _,last = df.chain(self.run)
        record = df.read(self.run,df.RECEIPT)
        record.pop("sha256")
        df.validate_receipt(self.run,plan,last,record)
        for attack in [dict(git_dirty=True),dict(git_sha="b"*40),dict(raw={}),dict(artifacts={})]:
            with self.subTest(attack=attack), self.assertRaisesRegex(ValueError,"SANITY_FAIL"):
                df.validate_receipt(self.run,plan,last,dict(record,**attack))

    def test_registry_rewrite(self):
        self.declare()
        plan = df.read(self.run,df.PLAN)
        plan["rule_registry"]["samples"]["g"] = "choose after QC"
        vg.write_json(self.run/df.PLAN,plan)
        lock = df.read(self.run,df.LOCK)
        vg.write_json(self.run/df.LOCK,dict(lock,plan_sha256=df.digest(self.run,df.PLAN)))
        with self.assertRaisesRegex(ValueError,"execution plan changed"):
            self.fit()

    def test_nested_or_wrong_donors(self):
        self.declare()
        for change in ("nested","donors","inflated"):
            with self.subTest(change=change), self.assertRaisesRegex(ValueError, {
                    "nested":"bulk summary","donors":"donor mismatch","inflated":"features_tested mismatch"}[change]):
                with df.attempt(self.run):
                    data = pd.DataFrame(dict(feature_id=self.x.index,pvalue=np.linspace(.1,.8,20),
                                             padj=np.linspace(.2,.9,20)))
                    summary = dict(samples=6,features_tested=20)
                    if change == "nested":
                        summary["fits"] = {"T":{"features":333}}
                    elif change == "donors":
                        data["n_donors"] = 999
                    else:
                        data.loc[1,["pvalue","padj"]] = np.nan
                    data.to_csv(self.out/"differential_expression.csv",index=False)
                    vg.write_json(self.run/df.SUMMARY,summary)

    def test_na_accounting(self):
        self.declare()
        with df.attempt(self.run):
            data = pd.DataFrame(dict(feature_id=self.x.index,pvalue=np.linspace(.1,.8,20),
                                     padj=np.linspace(.2,.9,20)))
            data.loc[1,["pvalue","padj"]] = np.nan
            data.to_csv(self.out/"differential_expression.csv",index=False)
            vg.write_json(self.run/df.SUMMARY,dict(samples=6,features_tested=19))
        receipt = df.read(self.run,df.RECEIPT)
        self.assertEqual((receipt["features_tested"],receipt["skipped"]),(19,["G1"]))

    def test_non_fdr(self):
        self.declare()
        self.fit()
        record = df.read(self.run,df.RECEIPT)
        record.pop("sha256")
        plan, _ = df.locked(self.run)
        plan["numeric_integrity"].update(kind="integration",regime="C")
        _,last = df.chain(self.run)
        last["parameters"] = plan
        for name in df.primary_tables(plan["numeric_integrity"]):
            key = df.OUT+"/"+name
            (self.run/key).write_text("feature_id\nG0\n")
            record["artifacts"][key] = df.digest(self.run,key)
        with self.assertRaisesRegex(ValueError,"FDR denominator"):
            df.validate_receipt(self.run,plan,last,record)
        record.update(features_tested=None,passing=None)
        df.validate_receipt(self.run,plan,last,record)
        df.receipt(self.run,**{k:v for k,v in record.items() if k != "status"})
        self.assertIn("not applicable",df.report(self.run))

    def test_fresh_output(self):
        df.receipt(self.run,[],attempts=0,fixture=True,raw=df.raw_hashes(self.run),
                   plan_sha256=df.digest(self.run,df.PLAN),**df.provenance())
        self.declare()
        self.assertTrue(df.fresh_output(self.run))
        stray = self.out/"result.csv"
        stray.touch()
        self.assertFalse(df.fresh_output(self.run))
        stray.unlink()
        df.receipt(self.run,[df.finding("BAD","bad")],attempts=0)
        self.assertFalse(df.fresh_output(self.run))

    def test_late_seal(self):
        self.declare()
        self.fit()
        gate = self.gate()
        (self.out/"new_prose.md").write_text("99 independent donors")
        import subprocess
        import sys
        proc = subprocess.run([sys.executable,"-W","error","-B",str(Path(run_critic.__file__)),
                    "--run-dir",str(self.run),"--stage","stage2","--fixture","--verify-approved"],
                    text=True,capture_output=True,cwd=gate_verify.ROOT)
        self.assertNotEqual(proc.returncode,0)
        self.assertIn("unsupported count", proc.stderr)
        folder = self.run/"staging"
        folder.mkdir()
        with self.assertRaisesRegex(ValueError,"unsupported count"):
            vg.seal_handoff(self.run,folder,gate=gate,figures=[{}],handoff_fields={},
                            reports=[dict(report_id="report",media_type="pdf",file="report.pdf")])

    def test_integrity_errors(self):
        self.declare()
        for exc in (KeyError, OSError, TypeError):
            with self.assertRaises(exc), df.attempt(self.run):
                raise exc("missing artifact")
            self.assertEqual(df.read(self.run,df.RECEIPT)["status"],"BLOCK")

    def test_redirected_anchor(self):
        import shutil
        self.declare()
        self.fit()
        binding = self.check()
        base = Path(os.environ["BIOINFO_ANCHORS"])
        old = base.parent/"snapshot"
        shutil.copytree(base, old)
        link = base.parent/"current"
        link.symlink_to(base)
        df.begin(self.run)
        (self.run/"attempt_starts/start_0002.json").unlink()
        link.unlink()
        link.symlink_to(old)
        with patch.dict(os.environ, BIOINFO_ANCHORS=str(link)):
            with self.assertRaises(ValueError):
                df.check(self.run, fixture=True, expected=binding)
        self.assertTrue((self.run/df.MARK).exists())
        with self.assertRaisesRegex(ValueError,"tampered"):
            self.check()

    def test_unsafe_ancestors(self):
        link = self.run.parent/"link"
        link.symlink_to(self.run.parent)
        for root in ("relative", self.run/"inside", link/"child"):
            with self.subTest(root=root), patch.dict(os.environ, BIOINFO_ANCHORS=str(root)):
                with self.assertRaises(ValueError):
                    df.anchor(self.run)
                self.assertTrue((self.run/df.MARK).exists())
                (self.run/df.MARK).unlink()

    def test_unsafe_attempt_stays_blocked(self):
        self.declare()
        with patch.dict(os.environ,BIOINFO_ANCHORS="relative"), self.assertRaises(ValueError):
            self.fit()
        with self.assertRaisesRegex(ValueError,"tampered"):
            self.fit()

    def test_semantic_claims(self):
        self.declare()
        self.fit()
        for claim in ("20 biological donors", "20 unrelated donors", "7 independent human donors",
                      "We tried 20 models", "7 cells", "Excluded donor D6 (failed QC), excluded donor D6 (fraud)"):
            for path in (self.rev/"odd.txt", self.out/"scientific_claims.csv", self.rev/"notes.tsv"):
                with self.subTest(claim=claim, path=path.name):
                    path.write_text(claim if path.suffix==".txt" else 'statement\n"'+claim+'"\n')
                    try:
                        self.assertTrue(audit_claims.numeric_errors(self.run))
                    finally:
                        path.unlink()

    def test_extra_csv(self):
        self.declare()
        (self.out/"extra_claims.csv").write_text("feature_id,statement\nG0,G0 p=0.4\n")
        self.fit()
        self.assertTrue(audit_claims.numeric_errors(self.run))
        (self.rev/"notes.csv").write_text("note\n99 independent donors\n")
        self.assertTrue(any("notes.csv" in e for e in audit_claims.numeric_errors(self.run)))

    def test_invalid_frozen_primary(self):
        vg.write_json(self.run/df.PLAN, {"fixture":False})
        self.declare()
        with patch.object(df,"provenance",return_value=dict(git_sha="a"*40,git_dirty=False)):
            self.fit()
        table = self.out/"differential_expression.csv"
        data = pd.read_csv(table)
        self.proposal.write_text("## "+df.report(self.run))
        outcome = self.run/df.ATTEMPTS/"attempt_0001.json"
        for p in (1.5, .2):
            data.loc[0,["pvalue","padj"]] = [p,.01]
            data.to_csv(table,index=False)
            rec = df.read(self.run,df.RECEIPT)
            rec.pop("sha256")
            rec["artifacts"][df.OUT+"/"+table.name] = vg.sha256_file(table)
            vg.write_json(self.run/df.RECEIPT,dict(rec,sha256=vg.canonical_sha256(rec)))
            vg.write_json(outcome,dict(vg.load_json_strict(outcome),receipt_sha256=df.digest(self.run,df.RECEIPT)))
            state = dict(count=1,head=vg.sha256_file(outcome))
            vg.write_json(self.run/df.CHECKPOINT,state)
            vg.write_json(df.anchor(self.run)/"00000001.finish",state)
            for verify in (lambda:df.review(self.run,False),lambda:df.check(self.run)):
                with self.subTest(p=p), self.assertRaises(ValueError):
                    verify()

    def test_fixture_helper_cannot_publish_invalid_primary(self):
        from test_numeric_support import freeze_numeric
        vg.write_json(self.run/df.PLAN,{"fixture":False})
        (self.out/"differential_expression.csv").write_text("feature_id,pvalue,padj\nf0,1.5,0.01\n")
        with self.assertRaisesRegex(ValueError,"invalid probability"):
            freeze_numeric(self.run,[],False)
        self.assertFalse((self.run/df.RECEIPT).exists())

    def test_false_trigger(self):
        declare = df.declare
        def wrong(run, axes, *args, **kw):
            axes["samples"]["evidence"]["g"]["trigger"]["measurements"] = 999
            declare(run,axes,*args,**kw)
        with patch.object(df,"declare",wrong), self.assertRaises(ValueError):
            self.declare()

    def test_arbitrary_registration(self):
        df.preregister(self.run,"bulk",df.read(self.run,df.Q+"/qc_thresholds.json"))
        with self.assertRaises(ValueError):
            df.register(self.run,"bulk",df.read(self.run,df.Q+"/qc_thresholds.json"),{"g":"choose after QC"})

    def test_invisible_disclosure(self):
        import numeric_report as nr
        from reportlab.pdfgen.canvas import Canvas
        self.declare()
        self.fit()
        expected = df.report(self.run)
        html = self.rev/"hidden.html"
        for style in ("display:none","opacity:0","font-size:0","color:white","position:absolute;left:-9999px",
                      "clip-path:inset(100%)","visibility:hidden"):
            html.write_text(nr.schematic(self.run,'<html><style>.gone{'+style+'}</style><body class="gone"></body></html>'))
            with self.subTest(style=style), self.assertRaises(ValueError):
                nr.report_prose(html,"html",expected)
        for markup in ('<pre class="gone" ', '<pre aria-hidden="true" ', '<pre hidden ',
                       '<pre style="background:black;color:black" '):
            html.write_text(nr.schematic(self.run,'<html><style>.gone{display:none}</style><body></body></html>').replace('<pre ',markup))
            with self.subTest(markup=markup), self.assertRaises(ValueError):
                nr.report_prose(html,"html",expected)
        pdf = self.rev/"hidden.pdf"
        for mode in ("white","invisible","overlay","micro"):
            c = Canvas(str(pdf))
            if mode=="white":
                c.setFillColorRGB(1,1,1)
            if mode=="invisible":
                c.addLiteral("3 Tr")
            if mode=="micro":
                c.scale(.01,.01)
            for i,line in enumerate(expected.splitlines()):
                c.drawString(40,700-i*15,line)
            if mode=="overlay":
                c.setFillColorRGB(1,1,1)
                c.rect(0,0,600,800,stroke=0,fill=1)
            c.save()
            with self.subTest(mode=mode), self.assertRaises(ValueError):
                nr.visible_pdf(pdf,expected)
            with self.subTest(mode=mode), self.assertRaises(ValueError):
                nr.report_prose(pdf,"pdf",expected)

    def test_view_policy(self):
        x = self.x.astype(float)
        x.iloc[0,0] = np.nan
        v = stats_diagnostics.View("protein",x,self.meta.set_index("sample_id"))
        v.modality, v.allow_missing = "proteomics", True
        for kwargs in ({"run_dir":self.run},{"integration_dir":self.run},{}):
            with self.subTest(kwargs=kwargs):
                self.assertFalse(stats_diagnostics.forensic_scan([v],argparse.Namespace(fixture=False,**kwargs),{"findings":[]}))
        v.modality = "rna"
        self.assertTrue(stats_diagnostics.forensic_scan([v],argparse.Namespace(fixture=False),{"findings":[]}))

    def test_bound_view_policy(self):
        matrix = self.raw/"counts.csv"
        x = self.x.astype(float)
        x.iloc[0,0] = np.nan
        x.to_csv(matrix)
        vg.write_json(self.run/df.PLAN,dict(modality="proteomics",fixture=True))
        vg.tier_a_report(self.run,"01_download/design_gate.json","design",
                         {"counts":"00_raw/counts.csv"},modality="proteomics")
        def load():
            return stats_diagnostics.authorize_views(
                stats_diagnostics.read_views("protein",matrix,self.d/"intake_samples.csv"),self.run,matrix)
        views = load()
        for kwargs in ({"run_dir":self.run},{"integration_dir":self.run},{}):
            args = argparse.Namespace(fixture=False,**kwargs)
            with self.subTest(kwargs=kwargs):
                self.assertTrue(views[0].allow_missing)
                self.assertFalse(stats_diagnostics.forensic_scan(views,args,{"findings":[]}))
        x.iloc[0,1] = np.nan
        x.to_csv(matrix)
        self.assertFalse(load()[0].allow_missing)
        for value in (np.inf,-np.inf):
            views[0].x.iloc[0,1] = value
            self.assertTrue(stats_diagnostics.forensic_scan(views,args,{"findings":[]}))

    def test_policy_timing_and_replay(self):
        threshold = df.read(self.run,df.Q+"/qc_thresholds.json")
        df.preregister(self.run,"bulk",threshold,{"g":"failed QC"})
        with self.assertRaisesRegex(ValueError,"pre-QC registration"):
            df.register(self.run,"bulk",dict(threshold,min_count=1),{"g":"failed QC"})
        df.register(self.run,"bulk",threshold,{"g":"failed QC"})
        df.declare_bulk(self.run,self.raw/"counts.csv",self.q/"counts_qced.csv",{"g":"failed QC"})
        plan,axes = df.locked(self.run)
        axes["samples"]["evidence"]["g"]["trigger"]["measurements"] = 999
        with self.assertRaisesRegex(ValueError,"source exclusion evidence"):
            df.validate_registry(self.run,plan,axes,plan["numeric_integrity"])

    def test_late_policy(self):
        vg.write_json(self.q/"qc_empirical.json",{})
        with self.assertRaisesRegex(ValueError,"after empirical"):
            df.preregister(self.run,"bulk",{"min_count":5,"min_samples":3})

    def test_axis_and_stage(self):
        self.declare()
        self.fit()
        for text in ("7 input donors", "6 unrelated biological donors", "1 donor excluded",
                     "20 genes tested", "1 model"):
            with self.subTest(text=text):
                self.assertFalse(audit_claims.numeric_errors(self.run,[("report",text)]))
        for text in ("6 donors excluded","7 cells", "6 models", "7 independent human donors",
                     "7 input samples and 7 donors", "7 retained input donors",
                     "We observed 20", "20.0%"):
            with self.subTest(text=text):
                self.assertTrue(audit_claims.numeric_errors(self.run,[("report",text)]))

    def test_diagnostic_type_error(self):
        with patch.object(stats_diagnostics,"analyze",side_effect=TypeError("bad input")):
            self.assertEqual(stats_diagnostics.main(["integration-audit","--integration-dir",str(self.run),
                "--out",str(self.run/"diag")]),1)
        self.assertTrue((self.run/"SANITY_FAIL.json").exists())
        with self.assertRaisesRegex(ValueError, "historical block"):
            df.history_check(self.run)
        self.assertEqual(df.read(self.run,"diag/report.json")["findings"][0]["severity"],"SANITY_FAIL")

    def test_significance_and_removals(self):
        self.declare()
        self.fit()
        baseline = self.proposal.read_text()
        other = self.out/"scientific_interpretation.md"
        other.write_text(baseline)
        for path in (self.proposal,other):
            for claim in ("20 genes were significant","20 differentially expressed genes were found",
                          "20 significant features","20 genes passed FDR","6 donors were removed"):
                with self.subTest(gate=claim,file=path.name), contextlib.redirect_stderr(io.StringIO()):
                    path.write_text(baseline+"\n"+claim)
                    self.assertEqual(self.gate()["gate_status"],"TIER_A_BLOCK")
                    path.write_text(baseline)
        self.assertEqual(self.gate()["gate_status"], "TEST_PASS")
        gate_verify.verify_gate(self.run,"stage2",fixture=True)
        for claim in ("20 genes were significant", "20 differentially expressed genes were found",
                      "20 significant features", "20 genes passed FDR", "6 donors were removed",
                      "20 DEGs", "20 hits", "20 features filtered", "20 genes dropped", "6 samples excluded"):
            for path in (self.proposal, other):
                with self.subTest(claim=claim, file=path.name):
                    path.write_text(baseline+"\n"+claim)
                    with self.assertRaises(ValueError):
                        self.check()
                    with self.assertRaises(ValueError):
                        gate_verify.verify_gate(self.run,"stage2",fixture=True)
                    path.write_text(baseline)
        for text in ("0 significant genes", "0 hits", "1 donor was removed", "six donors"):
            with self.subTest(text=text):
                self.assertFalse(audit_claims.numeric_errors(self.run,[("report",text)]))

    def test_all_text_columns(self):
        self.declare()
        self.fit()
        for folder in (self.out,self.rev):
            for ext in ("csv","tsv"):
                path = folder/("additional."+ext)
                for key in ("comment","description","finding","result","arbitrary_textual_column"):
                    with self.subTest(path=path, column=key):
                        path.write_text(key+"\n99 independent donors\n")
                        self.assertTrue(any(path.name in e for e in audit_claims.numeric_errors(self.run)))
                path.unlink()

    def test_exclusion_and_cardinals(self):
        self.declare()
        self.fit()
        for claim in ("Excluded donor D6 (failed QC) (fraud)", "Excluded donor D6 (failed QC) for fraud",
                      "Donor D5 was excluded","twenty donors","We tried twenty models","twenty-one samples",
                      "one hundred and six donors", "two thousand cells"):
            with self.subTest(claim=claim):
                self.assertTrue(audit_claims.numeric_errors(self.run,[("report",claim)]))

    def test_alias_anchor(self):
        self.declare()
        self.fit()
        with patch.dict(os.environ,BIOINFO_ANCHORS=str(self.run.parent/"STUDY"/"anchors")):
            with self.assertRaisesRegex(ValueError,"unsafe commitment root"):
                df.anchor(self.run)
        self.assertTrue((self.run/df.MARK).exists())
        with self.assertRaisesRegex(ValueError,"tampered"):
            self.check()

    def test_masks(self):
        import numeric_report as nr
        from reportlab.pdfgen.canvas import Canvas
        self.declare()
        self.fit()
        expected = df.report(self.run)
        html = nr.schematic(self.run,"<html><body></body></html>")
        for style in ("position:fixed;inset:0;background:#fff;z-index:9","margin-top:-400px;background:white",
                      "transform:scale(0)", "visibility:hidden", "overflow:hidden;height:1px"):
            with self.subTest(style=style), self.assertRaises(ValueError):
                nr.visible_html(html.replace("</pre>",f'</pre><div style="{style}">mask</div>'),expected)
        for end in ("-- >","--!>"):
            with self.subTest(end=end), self.assertRaises(ValueError):
                nr.visible_html(html.replace("<pre",f"<!-- x {end}<pre").replace("</pre>","</pre><!-- y -->"),expected)
        path = self.rev/"mask.pdf"
        for mode in ("FDR","three","bars","clear"):
            c = Canvas(str(path))
            c.setFont("Courier",10)
            c.line(48,47,547,47)
            for i,line in enumerate(expected.splitlines()):
                y = 700-16*i
                c.drawString(40,y,line)
                if mode=="clear" or (mode=="FDR" and "FDR passing" not in line):
                    continue
                start = line.index("FDR passing") if mode=="FDR" else 3 if mode=="three" else 0
                c.saveState()
                c.setFillGray(1)
                c.rect(40+6*start,y-3,530,14,stroke=0,fill=1)
                if mode=="bars":
                    c.setFillGray(.4)
                    c.rect(40,y,6*len(line),5,stroke=0,fill=1)
                c.restoreState()
            c.save()
            with self.subTest(mode=mode):
                if mode=="clear":
                    nr.report_prose(path,"pdf",expected)
                else:
                    with self.assertRaises(ValueError):
                        nr.report_prose(path,"pdf",expected)

    def test_bh_lower_bound(self):
        self.declare()
        with self.assertRaisesRegex(ValueError,"adjusted probability below"):
            with df.attempt(self.run):
                table = pd.DataFrame(dict(feature_id=self.x.index,pvalue=np.linspace(.1,.4,20),padj=.5))
                table.loc[0,["pvalue","padj"]] = [.9,.01]
                table.to_csv(self.out/"differential_expression.csv",index=False)
                vg.write_json(self.out/"analysis_summary.json",dict(samples=6,donors=6,features_tested=20,
                                                                     features_passing=1))

    def test_diagnostic_exceptions(self):
        for error in (AttributeError,RuntimeError,ZeroDivisionError):
            folder = self.run/error.__name__
            folder.mkdir()
            with self.subTest(error=error), patch.object(stats_diagnostics,"analyze",side_effect=error("bad input")):
                self.assertEqual(stats_diagnostics.main(["integration-audit","--integration-dir",str(folder),
                                                        "--out",str(folder/"diag")]),1)
                self.assertEqual(df.read(folder,"diag/report.json")["findings"][0]["severity"],"SANITY_FAIL")
                with self.assertRaisesRegex(ValueError,"historical block"):
                    df.history_check(folder)

    def test_geo_projections(self):
        warning = ("As the residual degrees of freedom is less than 3, the distribution "
                   "of log dispersions is especially asymmetric and likely to be poorly estimated by the MAD.")
        plan = dict(fixture=True,runner="scripts/run_geo.py",ordination_limit=500,dispersion_warning_df=3)
        vg.write_json(self.run/df.PLAN,plan)
        design = df.read(self.run,df.D+"/design_gate.json")
        vg.write_json(self.d/"design_gate.json",dict(design,residual_df=2))
        vg.write_json(self.q/"deep_qc_summary.json",dict(ordination_features=500,similarity_features=600))
        self.declare()
        vg.write_json(self.out/"runtime.json",dict(model_warnings=[warning]))
        self.fit()
        from run_geo import deep_qc_caveat
        text = deep_qc_caveat(500)
        self.assertIn("top 500 variable features",text)
        for valid in (text,warning):
            with self.subTest(valid=valid):
                self.assertFalse(audit_claims.numeric_errors(self.run,[("report",valid)]))
        for bad in (text.replace("500","501"),warning.replace("3","4")):
            with self.subTest(bad=bad):
                self.assertTrue(audit_claims.numeric_errors(self.run,[("report",bad)]))

    def test_sparse_protein_integrity(self):
        raw = self.x.astype(float)
        raw.iloc[0,1:] = np.nan
        rejected = ["G0"]
        self.assertFalse(df.scan(raw,"protein",missing=True,excluded_features=rejected))
        self.assertEqual(df.scan(raw,"model",missing=True)[0]["code"],"DEGENERATE")
        raw.iloc[0,0] = np.inf
        self.assertEqual(df.scan(raw,"raw",missing=True,excluded_features=rejected)[0]["code"],"NONFINITE")
        raw.iloc[0,0] = np.nan
        raw["g"] = raw["a"]
        raw.iloc[::3,-1] = np.nan
        issues = df.scan(raw,"raw",missing=True,excluded_features=rejected)
        self.assertIn("DUPLICATE",[i["code"] for i in issues])

    def test_claim_cannot_supply_own_evidence(self):
        self.declare()
        (self.out/"untrusted.csv").write_text("feature_id,pvalue,description\nG0,0.4,G0 p=0.4\n")
        self.fit()
        with self.assertRaisesRegex(ValueError,"unsupported"):
            self.check()

    def test_peak_metric_headers(self):
        """Exclusion evidence accepts the same header spellings as the epigenomics intake."""
        from run_epigenomics import canonical_metrics
        for names in (("FRiP","NSC","RSC"),("frip","nsc","rsc"),("FRIP","Nsc","rSC")):
            frame = pd.DataFrame([["S9",.06,1.2,1.1,2.]],columns=["sample_id",*names,"TSS_enrichment"])
            with self.subTest(names=names):
                self.assertEqual(list(canonical_metrics(frame)),["sample_id","frip","nsc","rsc","tss_enrichment"])
        with self.assertRaisesRegex(ValueError,"Duplicate metric"):
            canonical_metrics(pd.DataFrame([[1,2]],columns=["FRiP","frip"]))
        for header in ("FRiP,NSC,RSC","frip,nsc,rsc"):
            with self.subTest(header=header):
                (self.d/"original_metrics.csv").write_text("sample_id,tss_enrichment,"+header+"\ng,9,0.06,1.2,1.1\n")
                (self.d/"config.json").write_text('{"assay":"bulk_atac"}')
                self.x.iloc[:,:-1].to_csv(self.q/"peaks_qced.csv")
                (self.q/"filter_audit.csv").write_text("peak_id,reason\n"+"".join(f"{k},kept\n" for k in self.x.index))
                (self.d/"regions.csv").write_text("peak_id,blacklist\n"+"".join(f"{k},False\n" for k in self.x.index))
                axes,_,_ = df.bulk_evidence(self.run,self.raw/"counts.csv",self.q/"peaks_qced.csv",{"g":"low FRiP"})
                self.assertEqual(axes["samples"]["evidence"]["g"]["trigger"]["frip"],.06)

        # ATAC archives the original annotations alongside its normalized sample sheet.
        sheet = self.d/"original_samples.csv"
        self.meta.assign(description="External reference pooled from 20 biological donors").to_csv(sheet,index=False)
        manifest = self.d/"intake_manifest.json"
        vg.write_json(manifest, {sheet.name: vg.sha256_file(sheet)})
        thresholds = df.read(self.run,df.Q+"/qc_thresholds.json")
        excluded = {"g":"low FRiP"}
        df.preregister(self.run,"peaks",thresholds,excluded)
        with patch.object(df, "provenance", return_value=dict(git_sha="a"*40,git_dirty=False)):
            df.register(self.run,"peaks",thresholds,excluded)
        df.declare_bulk(self.run,self.raw/"counts.csv",self.q/"peaks_qced.csv",excluded)
        self.fit()
        self.check()
        self.assertEqual(self.gate()["gate_status"], "TEST_PASS")
        vg.write_json(manifest, {})
        with self.assertRaisesRegex(ValueError, "locked input changed"):
            self.check()

    def test_compound_nouns_and_true_counts(self):
        self.declare()
        self.fit()
        for text in ("Can the donor models recover opposite shifts in two simulated cell types?","Two cell lines were compared.",
                     "Do the two sample groups differ?","Three gene sets and four pathways were annotated.",
                     "One sample per donor was sequenced.","0 of 20 genes passed FDR","zero of twenty genes passed FDR",
                     "20 genes were tested","20 genes were tested; 0 were significant","20 features tested and 0 passed FDR",
                     "20 genes were tested for differential expression","20 genes were not significant",
                     "6 donors were retained","six donors were retained","7 input donors, 1 removed, 6 retained",
                     "6 donors were retained after removal of 1 donor","We excluded 1 donor and retained 6 donors",
                     "1 of 7 donors was removed","one patient dropped","6 patients were analyzed","at least 2 donors were analyzed",
                     "BH across 20 protein groups","0 protein groups were significant"):
            with self.subTest(text=text):
                self.assertFalse(audit_claims.numeric_errors(self.run,[("report",text)]))
        for text in ("twenty donors","We tried twenty models","six patients dropped","six of seven donors were removed",
                     "a dozen donors","at least 20 donors were analyzed","two samples per donor","twenty\ndonors",
                     "One zero-depth cell and one silent gene were observed"):
            with self.subTest(text=text):
                self.assertTrue(audit_claims.numeric_errors(self.run,[("report",text)]))

    def test_clause_assertions(self):
        self.declare()
        self.fit()
        self.check()
        false = """20 genes reached significance|20 genes achieved statistical significance|20 genes were upregulated
            20 genes were up-regulated|20 genes showed differential expression|20 genes changed expression
            20 genes with altered expression|20 genes met the threshold|20 genes met the FDR threshold
            20 genes survived multiple testing correction|20 genes survived correction|Significant genes: 20
            Number of significant genes: 20|significant genes = 20|DEGs: 20|We found 20 differentially abundant proteins
            20 differentially regulated genes|20 genes were dysregulated|All genes were significant|every gene passed FDR
            All 20 genes were significant|All 20 were significant|20 of 20 genes were significant
            20 of the genes were significant|Of the 20 genes tested, 20 were significant|Of 20 genes, all were significant
            Significance was reached by 20 genes|FDR was passed by 20 genes|We identified 20 genes as significant
            Significant changes were found in 20 genes|20 genes, all significant|20 genes; all significant
            20 genes and all were significant|20 genes were tested and were significant|twenty genes were significant
            twenty genes reached significance|a dozen genes were significant|20 significantly changed genes
            20 genes changed significantly|20 genes were significantly upregulated|20 genes differed significantly
            20 upregulated genes|20 protein groups were significant|Most genes were significant|Several genes were differentially expressed
            20 genes had adjusted p-values below 0.05|20 genes remained after FDR correction|Twenty DEGs
            6 donors failed QC|six donors failed QC|six patients dropped|6 patients were dropped|6 subjects were excluded
            6 donors were lost|6 donors did not pass QC|6 donors were omitted|6 donors were eliminated
            6 donors were withdrawn|6 donors were rejected|6 donors were censored|6 donors were not included
            After removal of 6 donors|removing 6 donors|We removed 6 donors|QC removed 6 donors|Donors removed: 6
            removed donors: 6|6 biological donors, removed for QC|6 samples were lost|6 samples failed
            6 of 7 donors were removed|We removed 1 sample and 6 donors|20 features failed filtering
            All donors were removed|6 donors had to be removed"""
        for claim in (c.strip() for line in false.splitlines() for c in line.split("|")):
            with self.subTest(claim=claim):
                self.assertTrue(audit_claims.numeric_errors(self.run,[("report",claim)]))
        baseline = self.proposal.read_text()
        for claim in ("20 genes reached significance","All genes were significant","6 donors failed QC","six patients dropped"):
            self.proposal.write_text(baseline+"\n"+claim)
            with self.subTest(file=claim), self.assertRaises(ValueError):
                self.check()
            self.proposal.write_text(baseline)
        self.check()

    def test_retained_ids(self):
        self.declare()
        self.fit()
        for claim in ("D5 was excluded","We excluded D5","Donors D4 and D5 were excluded","Excluded D5","Donor D5 was omitted",
                      "Donor D5 had to be excluded","Donor D5 failed QC","Donor D5 (failed QC) was excluded",
                      "D3, D4, and D5 were removed","D5 did not pass QC","We retained D4 and excluded D5",
                      "We excluded D5, and D4 remained","Removal of donor D5 improved the fit","G3 was filtered out",
                      "Samples a and b were dropped","D5 was excluded from the retained set","D4/D5 were discarded",
                      "Donors D4\nand D5 were excluded"):
            with self.subTest(claim=claim):
                self.assertTrue(audit_claims.numeric_errors(self.run,[("report",claim)]))
        for text in ("D5 was retained","D5 was not excluded","Excluded donor D6 (failed QC). D5 was retained",
                     "D4 and D5 were retained after QC","Excluded donor D6 (failed QC)","G3 passed the expression filter"):
            with self.subTest(text=text):
                self.assertFalse(audit_claims.numeric_errors(self.run,[("report",text)]))

    def test_bound_clauses_at_gate(self):
        self.declare()
        self.fit()
        baseline = self.proposal.read_text()
        pad = " " * 401
        claims = ("20 genes (including G0) reached significance",
                      "20 genes, all of which were upregulated",
                      "20 genes were tested; all of them reached significance",
                      "All significant genes: 20", "6 donors, all of whom failed QC",
                      "We excluded both D4 and D5.", "D5 was retained but later excluded.",
                      "D5 was initially retained and then excluded.",
                      "20 genes"+pad+"were upregulated", "D5"+pad+"was excluded",
                      "six"+pad+"patients dropped", "Significant genes:"+pad+"20")
        for claim in claims:
            with self.subTest(gate=claim), contextlib.redirect_stderr(io.StringIO()):
                self.proposal.write_text(baseline+"\n"+claim)
                self.assertEqual(self.gate()["gate_status"], "TIER_A_BLOCK")
        self.proposal.write_text(baseline)
        self.assertEqual(self.gate()["gate_status"], "TEST_PASS")
        for claim in claims:
            with self.subTest(claim=claim):
                self.proposal.write_text(baseline+"\n"+claim)
                with self.assertRaisesRegex(ValueError, "SANITY_FAIL"):
                    self.check()
                with self.assertRaisesRegex(ValueError, "Numeric gate blocked"):
                    gate_verify.verify_gate(self.run, "stage2", fixture=True)

    def test_coordination_padding(self):
        import count_claims
        import time
        count_claims.quantities("20 genes of 6 donors")
        start = time.perf_counter()
        padded = "20 genes (e.g."+" "*2048+"G0) reached significance."
        self.assertEqual(list(count_claims.sentences(padded)), [(0, padded)])
        found, _ = count_claims.quantities("20 genes"+" "*2000+"of 6 donors")
        self.assertLess(time.perf_counter()-start, .2)
        self.assertEqual(len(found), 2)

    def test_html_ascii_markup(self):
        import numeric_report as nr
        import test_visual_gate as tv
        run = self.run.parent/"multiome"
        run.mkdir()
        tv.build_run(run)
        flow = df.read(run, "04_results/model_attrition.json")["flow"]
        page = nr.schematic(run, tv.multiome_report.schematic(flow, False))
        folder = run/"final_handoff"
        folder.mkdir()
        (folder/"numeric_integrity.txt").write_text(df.report(run, full=True))
        path = folder/"flow.html"
        specs = [dict(file=path.name, media_type="html")]
        path.write_text(page)
        nr.verify_reports(run, folder, specs)
        for tag in ("style", "title"):
            path.write_text(page.replace(f"</{tag}>", f"</{tag}\u00a0>"))
            with self.subTest(tag=tag), self.assertRaises(ValueError):
                nr.verify_reports(run, folder, specs)

    def test_unbound_intake_manifest(self):
        self.declare()
        self.fit()
        manifest = self.d/"intake_manifest.json"
        self.assertNotIn("01_download/intake_manifest.json", df.read(self.run,df.PLAN)["numeric_integrity"]["inputs"])
        for ext, sep in (("csv", ","), ("tsv", "\t")):
            sheet = self.d/("original_samples."+ext)
            sheet.write_text(f'sample_id{sep}description\na{sep}"20 biological donors"\n')
            vg.write_json(manifest, {sheet.name: vg.sha256_file(sheet)})
            with self.subTest(check=ext), self.assertRaisesRegex(ValueError, "original_samples"):
                self.check()
            with self.subTest(gate=ext), contextlib.redirect_stderr(io.StringIO()):
                self.assertEqual(self.gate()["gate_status"], "TIER_A_BLOCK")
            sheet.unlink()
            manifest.unlink()

    def test_count_abbreviations(self):
        import count_claims
        self.declare()
        self.fit()
        baseline = self.proposal.read_text()
        claims = [f"20 genes ({abbr} G0) reached significance"
                  for abbr in ("e.g.", "i.e.", "e.g.,", "i.e.,", "E.G.", "I.E.,")]
        for claim in claims:
            self.proposal.write_text(baseline+"\n"+claim)
            with self.subTest(gate=claim), contextlib.redirect_stderr(io.StringIO()):
                self.assertEqual(self.gate()["gate_status"], "TIER_A_BLOCK")
        controls = "0 of 20 genes passed FDR. 20 genes were tested. 6 donors were retained."
        self.assertEqual(len(list(count_claims.sentences(controls))), 3)
        self.proposal.write_text(baseline+"\n"+controls)
        self.check()
        self.assertEqual(self.gate()["gate_status"], "TEST_PASS")
        gate_verify.verify_gate(self.run, "stage2", fixture=True)
        for claim in claims:
            self.proposal.write_text(baseline+"\n"+claim)
            with self.subTest(check=claim), self.assertRaisesRegex(ValueError, "SANITY_FAIL"):
                self.check()
            with self.subTest(verify=claim), self.assertRaisesRegex(ValueError, "Numeric gate blocked"):
                gate_verify.verify_gate(self.run, "stage2", fixture=True)

    def test_source_description(self):
        for name in ("samples.csv", "intake_samples.csv"):
            path = self.d/name
            meta = pd.read_csv(path)
            meta["description"] = "External reference pooled from 3 donors"
            meta.to_csv(path, index=False)
        vg.tier_a_report(self.run, "01_download/design_gate.json", "design",
                         {"counts": "02_qc_and_prep/counts_qced.csv", "metadata": "01_download/samples.csv"},
                         contrast_estimable=True, biological_units=6)
        self.declare()
        self.fit()
        self.check()
        self.assertEqual(self.gate()["gate_status"], "TEST_PASS")

    def test_claim_tables_in_every_stage(self):
        self.declare()
        self.fit()
        self.check()
        for folder in ("01_download","02_qc_and_prep","03_confounders","04_results/derived",
                       "05_review","final_handoff","final_handoff/cleaned_tables"):
            (self.run/folder).mkdir(parents=True,exist_ok=True)
            for ext,sep in (("csv",","),("tsv","\t")):
                path = self.run/folder/("notes."+ext)
                for key in ("text","claim","comment","description","finding","result"):
                    path.write_text(sep.join(("row",key))+"\n"+sep.join(("1","20 biological donors"))+"\n")
                    with self.subTest(folder=folder,key=key,ext=ext), self.assertRaisesRegex(ValueError,"notes"):
                        self.check()
                path.write_text(sep.join(("row","comment"))+"\n"+sep.join(("1",'"6 biological donors%s"' % ("" if folder.startswith(("04_", "05_", "final")) else ", 2 h treatment")))+"\n")
                self.check()
                path.unlink()
            # Count matrices carry identifiers and numbers, never prose.
            matrix = self.run/folder/"matrix.csv"
            matrix.write_text("feature_id,s1,s2\n"+"".join(f"X{i},{i},{i+1}\n" for i in range(50)))
            self.check()
            matrix.unlink()

    def test_html_tree(self):
        """Every construct here made WebKit hide the disclosure while html.parser saw a closed element."""
        import numeric_report as nr
        self.declare()
        self.fit()
        expected = df.report(self.run)
        page = nr.schematic(self.run,'<!doctype html><html lang="en"><meta charset="utf-8"><title>R</title>'
                            '<body><h1>Flow</h1><br/><svg viewBox="0 0 9 9"><title>t</title><rect width="9" height="9"/></svg></body></html>')
        nr.visible_html(page,expected)
        for prefix in ("<div hidden/>","<details/>","<dialog/>","<title/>","<template/>","<noframes/>","<textarea/>","<noscript/>",
                       "<select/>","<div popover/>","<audio/>","<meter/>","<xmp/>","<iframe/>","<p/>",
                       "<noframes></nof<!-- x -->rames>","<!--><div hidden>-->","<details><summary>x</summary>",
                       "<div hidden>","<dialog>","<textarea>","<select><option>x</option>","<title>x</title>",
                       '<svg width="1" height="1" overflow="visible"><rect width="9" height="9"/></svg>',
                       '<svg><foreignObject><div hidden/></foreignObject></svg>','<div popover></div>',"<!-- note -->",
                       '<p title="a"hidden></p>','<marquee></marquee>',"<p>\x1b$B</p>"):
            with self.subTest(prefix=prefix), self.assertRaises(ValueError):
                nr.visible_html(page.replace("<pre",prefix+"<pre",1),expected)
        for bad in (page.replace("<body>","<frameset></frameset>").replace("</body>",""),
                    page.replace('<meta charset="utf-8">','<meta http-equiv="refresh" content="0;url=about:blank">'),
                    page.replace("utf-8","iso-2022-jp"),
                    page.replace("<pre",'<noframes></noframes><pre',1)):
            with self.subTest(page=bad[:90]), self.assertRaises(ValueError):
                nr.visible_html(bad,expected)

    def test_glyph_masks(self):
        import numeric_report as nr
        from reportlab.pdfgen.canvas import Canvas
        self.declare()
        self.fit()
        expected = df.report(self.run)
        path = self.rev/"glyph.pdf"
        entries = " ".join(f"<{i:02X}> <0020>" for i in range(32,132))
        cmap = ("/CIDInit /ProcSet findresource begin 12 dict begin begincmap /CMapName /X def /CMapType 2 def\n"
                "1 begincodespacerange <00> <FF> endcodespacerange\n100 beginbfchar "+entries+" endbfchar\nendcmap end end").encode()

        def draw(mode):
            c = Canvas(str(path),pageCompression=0)
            for i,line in enumerate(expected.splitlines()):
                c.setFont("Courier",10)
                c.setFillGray(float(mode) if mode[0]=="0" else 0)
                c.drawString(40,700-16*i,line)
                if "FDR passing" not in line or mode[0]=="0" or mode=="clear":
                    continue
                x = 40+6*(line.index("FDR passing")+12)
                if mode != "dark":
                    c.setFillGray(1)
                    c.setFont("ZapfDingbats",10)
                    c.drawString(x-1,699.5-16*i,"n")
                c.setFillGray(0)
                c.setFont("Courier-Bold",10)
                c.drawString(x,700-16*i,"9")
            c.save()
            if mode in ("repaint","dark"):
                data = path.read_bytes()
                for name in ((b"Courier-Bold",) if mode=="dark" else (b"ZapfDingbats",b"Courier-Bold")):
                    data,n = re.subn(rb"(/BaseFont /"+name+rb"\b)",rb"\1 /ToUnicode 900 0 R",data)
                    self.assertEqual(n,1)
                at = data.index(b"1 0 obj")
                path.write_bytes(data[:at]+b"900 0 obj\n<< /Length %d >>\nstream\n"%len(cmap)+cmap+b"\nendstream\nendobj\n"+data[at:])
        for mode in ("clear","0.3","repaint","dark","unmapped","0.56","0.6","0.68","0.75"):
            draw(mode)
            with self.subTest(mode=mode):
                if mode in ("clear","0.3"):
                    nr.report_prose(path,"pdf",expected)
                else:
                    with self.assertRaises(ValueError):
                        nr.report_prose(path,"pdf",expected)

    def test_arithmetic_diagnostics(self):
        for error in (OverflowError,FloatingPointError):
            folder = self.run/error.__name__
            folder.mkdir()
            with self.subTest(error=error), patch.object(stats_diagnostics,"analyze",side_effect=error("bad input")):
                self.assertEqual(stats_diagnostics.main(["integration-audit","--integration-dir",str(folder),
                                                        "--out",str(folder/"diag")]),1)
                self.assertTrue((folder/"SANITY_FAIL.json").exists())
                with self.assertRaisesRegex(ValueError,"historical block"):
                    df.history_check(folder)

    def test_gate(self):
        self.declare()
        self.fit()
        valid = self.proposal.read_text()
        self.proposal.write_text(valid+"\nn=7")
        with contextlib.redirect_stderr(io.StringIO()):
            self.assertEqual(self.gate()["gate_status"], "TIER_A_BLOCK")
        self.proposal.write_text(valid)
        self.assertEqual(self.gate()["gate_status"], "TEST_PASS")
        gate_verify.verify_gate(self.run, "stage2", fixture=True)
        (self.raw/"counts.csv").write_text("replaced")
        with self.assertRaises(ValueError):
            gate_verify.verify_gate(self.run, "stage2", fixture=True)


if __name__ == "__main__":
    unittest.main()
