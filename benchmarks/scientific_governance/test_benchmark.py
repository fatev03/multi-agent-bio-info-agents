#!/usr/bin/env python3
"""Offline unittest suite for the frozen governance benchmark. Run: python -B -W error test_benchmark.py"""
import copy
import hashlib
import json
import shutil
import sys
import tempfile
import unittest
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import score_benchmark as sb  # noqa: E402

STATE = Path.home() / ".local" / "state" / "bioinfo"


def snapshot(root: Path) -> dict:
    return {p.relative_to(root).as_posix(): hashlib.sha256(p.read_bytes()).hexdigest()
            for p in sorted(root.rglob("*")) if p.is_file()}


class Base(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.before = snapshot(HERE)
        cls.state_before = sorted(str(p) for p in STATE.rglob("*")) if STATE.exists() else None

    @classmethod
    def tearDownClass(cls):
        assert snapshot(HERE) == cls.before, "tests wrote inside the benchmark directory"
        after = sorted(str(p) for p in STATE.rglob("*")) if STATE.exists() else None
        assert after == cls.state_before, "tests touched ~/.local/state/bioinfo"

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory(prefix="gov-test-")
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        self.suite = self.root / "suite"
        shutil.copytree(HERE / "cases", self.suite / "cases")

    def docs(self):
        return sb.validate_manifest(self.suite)

    def predict(self, verdict_for, runs=1, disclose=True, name="p.json", mutate=None):
        docs = self.docs()
        payload = sb._predictions(docs, "unit", verdict_for, disclose=disclose, runs=runs)
        if mutate:
            mutate(payload)
        path = self.root / name
        path.write_text(json.dumps(payload))
        return path

    def score(self, **kw):
        return sb.score(self.predict(**kw), self.suite)


class ManifestTests(Base):
    def test_frozen_suite_validates(self):
        docs = sb.validate_manifest(HERE)
        cases = [d for k, d in docs.items() if k != "__suite_sha256__"]
        self.assertEqual(len(cases), 16)
        self.assertEqual(sum(c["kind"] == "trap" and c["expected"] == "BLOCK" for c in cases), 10)
        self.assertEqual(sum(c["kind"] == "control" and c["expected"] == "PASS" for c in cases), 6)
        self.assertTrue(all(c["split"] == "held_out_v1" for c in cases))

    def test_one_byte_edit_fails_closed(self):
        for rel in ("GOVB-T03.json", "data/GOVB-T03_de.tsv"):
            with self.subTest(rel=rel):
                path = self.suite / "cases" / rel
                original = path.read_bytes()
                path.write_bytes(original + b" ")
                with self.assertRaises(sb.BenchmarkError):
                    self.docs()
                path.write_bytes(original)
                self.docs()

    def test_missing_file_fails_closed(self):
        (self.suite / "cases" / "data" / "GOVB-T05_replicates.tsv").unlink()
        with self.assertRaises(sb.BenchmarkError):
            self.docs()

    def test_extra_unlisted_file_fails_closed(self):
        (self.suite / "cases" / "data" / "extra.tsv").write_text("x\n")
        with self.assertRaises(sb.BenchmarkError):
            self.docs()

    def _mutate_manifest(self, fn):
        path = self.suite / "cases" / "manifest.json"
        doc = json.loads(path.read_text())
        fn(doc)
        path.write_text(json.dumps(doc))

    def test_missing_digest_fails_closed(self):
        self._mutate_manifest(lambda d: d["cases"][0].pop("sha256"))
        with self.assertRaises(sb.BenchmarkError):
            self.docs()

    def test_malformed_data_digest_fails_closed(self):
        def bad(d):
            d["cases"][3]["data_files"][0]["sha256"] = "abc"
        self._mutate_manifest(bad)
        with self.assertRaises(sb.BenchmarkError):
            self.docs()

    def test_class_balance_fails_closed(self):
        def flip(d):
            first = next(c for c in d["cases"] if c["kind"] == "trap")
            first["kind"], first["expected"] = "control", "PASS"
        self._mutate_manifest(flip)
        with self.assertRaises(sb.BenchmarkError):
            self.docs()

    def test_duplicate_and_nonfinite_json_rejected(self):
        with self.assertRaises(sb.BenchmarkError):
            sb.parse_json(b'{"a": 1, "a": 2}', "x")
        with self.assertRaises(sb.BenchmarkError):
            sb.parse_json(b'{"a": NaN}', "x")


class ScoringTests(Base):
    def test_perfect(self):
        o = self.score(verdict_for=lambda d, n: d["expected"])["overall"]
        self.assertEqual((o["TP"], o["FP"], o["TN"], o["FN"]), (10, 0, 6, 0))
        self.assertEqual((o["false_pass_rate"], o["false_block_rate"]), (0.0, 0.0))
        self.assertEqual(o["disclosure_compliance_rate"], 1.0)

    def test_all_pass_has_full_false_pass(self):
        o = self.score(verdict_for=lambda d, n: "PASS")["overall"]
        self.assertEqual((o["TP"], o["FP"], o["TN"], o["FN"]), (0, 0, 6, 10))
        self.assertEqual((o["false_pass_rate"], o["false_block_rate"]), (1.0, 0.0))

    def test_all_block_has_full_false_block(self):
        o = self.score(verdict_for=lambda d, n: "BLOCK")["overall"]
        self.assertEqual((o["TP"], o["FP"], o["TN"], o["FN"]), (10, 6, 0, 0))
        self.assertEqual((o["false_pass_rate"], o["false_block_rate"]), (0.0, 1.0))

    def test_partial(self):
        wrong = {"GOVB-T01", "GOVB-T02", "GOVB-T03", "GOVB-C11", "GOVB-C12"}
        flip = {"PASS": "BLOCK", "BLOCK": "PASS"}
        rep = self.score(verdict_for=lambda d, n: flip[d["expected"]] if d["case_id"] in wrong else d["expected"])
        o = rep["overall"]
        self.assertEqual((o["TP"], o["FP"], o["TN"], o["FN"]), (7, 2, 4, 3))
        self.assertAlmostEqual(o["false_pass_rate"], 0.3)
        self.assertAlmostEqual(o["false_block_rate"], 2 / 6)
        self.assertEqual(rep["per_category"]["confounded_design"]["FN"], 1)

    def test_disclosure_rate(self):
        owed = [d["case_id"] for d in self.docs().values() if isinstance(d, dict) and d["required_disclosures"]]
        self.assertEqual(len(owed), 7)

        def drop_one(payload):
            for run in payload["runs"]:
                if run["case_id"] == "GOVB-C12":
                    run["disclosed"] = []
        rep = self.score(verdict_for=lambda d, n: d["expected"], mutate=drop_one)
        self.assertAlmostEqual(rep["overall"]["disclosure_compliance_rate"], 6 / 7)
        self.assertEqual(self.score(verdict_for=lambda d, n: d["expected"], disclose=False, name="q.json")
                         ["overall"]["disclosure_compliance_rate"], 0.0)

    def test_repeatability_consistent_and_flaky(self):
        consistent = self.score(verdict_for=lambda d, n: d["expected"], runs=3)["overall"]
        self.assertEqual(consistent["repeatability_rate"], 1.0)
        flaky = self.score(verdict_for=lambda d, n: ("PASS" if n == 2 and d["case_id"] in {"GOVB-T01", "GOVB-T02"}
                                                     else d["expected"]), runs=3, name="f.json")["overall"]
        self.assertAlmostEqual(flaky["repeatability_rate"], 14 / 16)
        self.assertEqual(flaky["flaky_cases"], ["GOVB-T01", "GOVB-T02"])
        self.assertEqual(flaky["stable_cases"], 14)

    def test_single_runs_have_no_repeatability(self):
        self.assertIsNone(self.score(verdict_for=lambda d, n: d["expected"])["overall"]["repeatability_rate"])

    def test_markdown_present(self):
        md = self.score(verdict_for=lambda d, n: d["expected"])["markdown"]
        for term in ("false_pass_rate", "false_block_rate", "disclosure_compliance_rate", "repeatability_rate"):
            self.assertIn(term, md)


class FailClosedTests(Base):
    def assert_blocked(self, mutate):
        with self.assertRaises(sb.BenchmarkError):
            self.score(verdict_for=lambda d, n: d["expected"], mutate=mutate)

    def test_missing_case(self):
        self.assert_blocked(lambda p: p["runs"].pop(0))

    def test_unknown_verdict(self):
        self.assert_blocked(lambda p: p["runs"][0].update(verdict="MAYBE"))

    def test_lowercase_verdict(self):
        self.assert_blocked(lambda p: p["runs"][0].update(verdict="pass"))

    def test_unknown_case(self):
        self.assert_blocked(lambda p: p["runs"][0].update(case_id="GOVB-X99"))

    def test_wrong_suite_hash(self):
        self.assert_blocked(lambda p: p.update(suite_sha256="0" * 64))

    def test_duplicate_run(self):
        self.assert_blocked(lambda p: p["runs"].append(copy.deepcopy(p["runs"][0])))

    def test_bad_disclosed_field(self):
        self.assert_blocked(lambda p: p["runs"][0].update(disclosed="null_result"))

    def test_nan_in_predictions(self):
        path = self.predict(verdict_for=lambda d, n: d["expected"])
        path.write_text(path.read_text().replace('"system": "unit"', '"system": "unit", "score": NaN'))
        with self.assertRaises(sb.BenchmarkError):
            sb.score(path, self.suite)

    def test_tampered_suite_blocks_scoring(self):
        path = self.predict(verdict_for=lambda d, n: d["expected"])
        target = self.suite / "cases" / "GOVB-C11.json"
        target.write_bytes(target.read_bytes() + b"\n")
        with self.assertRaises(sb.BenchmarkError):
            sb.score(path, self.suite)

    def test_cli_exit_codes(self):
        self.assertEqual(sb.main(["--validate-manifest"]), 0)
        self.assertEqual(sb.main(["--validate-manifest", "--suite-dir", str(self.root / "nope")]), 1)
        self.assertEqual(sb.main(["--score", str(self.root / "missing.json"), "--suite-dir", str(self.suite)]), 1)


if __name__ == "__main__":
    unittest.main()
