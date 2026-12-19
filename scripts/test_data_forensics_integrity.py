"""Offline adversarial controls. Every run and review lives in a temporary directory."""
import argparse
import contextlib
import io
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
        self.run = Path(tmp.name).resolve()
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
            vg.write_json(self.out/"analysis_summary.json", {"samples": 6, "donors": donors, "features_tested": 20})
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
        for bad in ("p = 0.4", "log2FC=1.234", "FDR=0.3", "p=3 × 10^-3", "p=NaN"):
            with self.subTest(bad=bad):
                claims.write_text(header+source+bad+"\n")
                self.assertTrue(audit_claims.numeric_errors(self.run))

    def test_late_summary(self):
        self.declare()
        self.fit()
        self.gate()
        text = self.out/"scientific_interpretation.md"
        text.write_text("6 donors. G0 p=0.30. Excluded sample g and donor D6.")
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
        content = path.read_bytes().decode("latin1")
        for token in ("FDR passing 0", "D6", "Modeling attempts 2", "WARN"):
            self.assertIn(token, content)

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
