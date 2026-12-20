#!/usr/bin/env python3
"""Offline regression suite for scripts/data_preview.py. Every input is synthetic and lives in a temporary folder.

  python3 -B -W error scripts/test_data_preview.py"""
import contextlib
import copy
import csv
import gzip
import hashlib
from html.parser import HTMLParser
import io
import json
import os
from pathlib import Path
import random
import re
import subprocess
import sys
import tempfile
import unittest
from unittest import mock
import warnings

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import data_preview as dp  # noqa: E402

SCRIPT = ROOT / "scripts/data_preview.py"


def tree(folder: Path) -> dict:
    """Relative path to content hash (or link target) for everything below folder."""
    return {p.relative_to(folder).as_posix(): os.readlink(p) if p.is_symlink() else
            "dir" if p.is_dir() else hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(folder.rglob("*"))}


class Page(HTMLParser):
    """Collects the tags and attributes a browser would act on."""

    def __init__(self, text):
        super().__init__()
        self.tags, self.attributes, self.text = set(), [], []
        self.feed(text)

    def handle_starttag(self, tag, attrs):
        self.tags.add(tag)
        self.attributes += attrs

    def handle_data(self, data):
        self.text.append(data)


class Case(unittest.TestCase):
    def setUp(self):
        holder = tempfile.TemporaryDirectory(prefix="data-preview-test-")
        self.addCleanup(holder.cleanup)
        self.tmp = Path(holder.name).resolve()
        self.run_dir = self.tmp / "run"
        self.raw = self.run_dir / "00_raw"
        self.raw.mkdir(parents=True)
        self.out = self.run_dir / "00_preview"

    def write(self, name, rows, sep=","):
        """rows: list of lists, written with a CSV writer. A .gz name is compressed."""
        path = self.raw / name
        path.parent.mkdir(parents=True, exist_ok=True)
        text = io.StringIO()
        csv.writer(text, delimiter=sep, lineterminator="\n").writerows(rows)
        data = text.getvalue().encode()
        path.write_bytes(gzip.compress(data, mtime=0) if name.endswith(".gz") else data)
        return path

    def args(self, *extra):
        return dp.parser().parse_args(["--run-dir", str(self.run_dir), *map(str, extra)])

    def preview(self, *extra):
        dp.preview(self.args(*extra))
        self.page = (self.out / "data_preview.html").read_text(encoding="utf-8")
        return json.loads((self.out / "data_preview.json").read_text(encoding="utf-8"))

    def table(self, *extra):
        report = self.preview(*extra)
        self.assertEqual(len(report["tables"]), 1)
        return report["tables"][0]

    def refused(self, pattern, *extra):
        """The preview must fail with this message and leave the disk untouched."""
        before = tree(self.tmp)
        with self.assertRaisesRegex(dp.PreviewError, pattern):
            dp.preview(self.args(*extra))
        self.assertEqual(before, tree(self.tmp))

    def sheet(self, n=400):
        """Imbalanced design: one rare condition, one rare batch and an expression column unrelated to row order."""
        rng = random.Random(7)
        rows = [["sample_id", "condition", "batch", "donor_id", "expression"]]
        for i in range(n):
            rows.append([f"S{i:04d}", "rare" if i in (17, 301) else ("ctrl", "drug")[i % 2],
                         "b3" if i == 222 else f"b{i % 2 + 1}", f"D{i % 10}", f"{rng.lognormvariate(3, 2):.5f}"])
        return rows


class Determinism(Case):
    def test_rerun_is_byte_identical(self):
        self.write("samples.csv", self.sheet())
        self.write("nested/more.tsv.gz", [["gene_id", "A", "B"]] + [[f"g{i}", i, i * 2] for i in range(200)], "\t")
        self.preview()
        first = tree(self.out)
        self.preview()
        self.assertEqual(first, tree(self.out))
        self.assertEqual(set(first), {"data_preview.html", "data_preview.json"})

    def test_separate_processes_agree(self):
        """Hash randomisation and the working folder must not leak into the output."""
        self.write("samples.csv", self.sheet())
        results = []
        for seed, cwd in (("1", self.tmp), ("2", ROOT)):
            out = self.tmp / f"out{seed}"
            subprocess.run([sys.executable, "-B", "-W", "error", str(SCRIPT), "--input", str(self.raw), "--out-dir",
                            str(out)], check=True, capture_output=True, cwd=cwd,
                           env={**os.environ, "PYTHONHASHSEED": seed})
            results.append(tree(out))
        self.assertEqual(*results)

    def test_location_does_not_matter(self):
        self.write("samples.csv", self.sheet())
        self.preview()
        first = tree(self.out)
        self.run_dir = self.run_dir.rename(self.tmp / "elsewhere")
        self.raw, self.out = self.run_dir / "00_raw", self.run_dir / "00_preview"
        self.preview()
        self.assertEqual(first, tree(self.out))
        self.assertNotIn(str(self.tmp), self.page)

    def test_seed_follows_file_content(self):
        rows = self.sheet()
        self.write("samples.csv", rows)
        first = self.table()
        rows[-1][-1] = "1.0"
        self.write("samples.csv", rows)
        second = self.table()
        self.assertNotEqual(first["sampling"]["seed"], second["sampling"]["seed"])
        self.assertNotEqual([r["row"] for r in first["preview"]["rows"]], [r["row"] for r in second["preview"]["rows"]])

    def test_another_file_does_not_change_the_rows(self):
        self.write("samples.csv", self.sheet())
        first = self.table()["preview"]
        self.write("zz.csv", [["gene_id", "A"], ["g1", 1]])
        self.assertEqual(first, next(t for t in self.preview()["tables"] if t["id"] == "samples.csv")["preview"])


class Sampling(Case):
    def test_every_level_is_covered_and_strata_are_even(self):
        self.write("samples.csv", self.sheet())
        sampling = self.table()["sampling"]
        self.assertEqual(sampling["stratify_columns"], ["condition", "batch", "donor_id"])
        for column in sampling["levels"]:
            self.assertEqual(column["levels_not_shown"], 0, column)
        table = self.table("--stratify-cols", "condition")
        shown = {x["level"]: (x["rows"], x["shown"]) for x in table["sampling"]["levels"][0]["levels"]}
        self.assertEqual(shown, {"ctrl": (200, 11), "drug": (198, 11), "rare": (2, 2)})

    def test_rows_are_the_real_rows(self):
        rows = self.sheet()
        self.write("samples.csv", rows)
        preview = self.table()["preview"]
        for row in preview["rows"]:
            self.assertEqual([c["v"] for c in row["cells"]], rows[row["row"]])
            self.assertIn(f"condition={rows[row['row']][1]} | batch={rows[row['row']][2]}", row["stratum"])
        indices = [r["row"] for r in preview["rows"]]
        self.assertEqual(indices, sorted(set(indices)))

    def test_choice_ignores_expression_values(self):
        """With the seed held fixed, rescaling, reversing or ranking the measurements must not move a single row."""
        rows, picks = self.sheet(), []
        ranked = sorted(rows[1:], key=lambda r: float(r[-1]))
        with mock.patch.object(dp, "table_seed", lambda *_: b"fixed"):
            for change in (lambda v: v, lambda v: str(float(v) * -1e6), lambda v: "0", lambda v: "NA"):
                self.write("samples.csv", [rows[0]] + [[*r[:-1], change(r[-1])] for r in rows[1:]])
                picks.append([r["row"] for r in self.table()["preview"]["rows"]])
        self.assertTrue(all(p == picks[0] for p in picks))
        self.write("samples.csv", rows)
        shown = [float(r["cells"][-1]["v"]) for r in self.table()["preview"]["rows"]]
        self.assertNotIn(shown, (sorted(shown), sorted(shown, reverse=True)))
        place = sorted(next(i for i, r in enumerate(ranked) if float(r[-1]) == v) for v in shown)
        self.assertLess(place[0], 100)          # not only the top of the ranking
        self.assertGreater(place[-1], 300)      # and not only the bottom

    def test_uniform_sampling_is_not_biased_by_magnitude(self):
        """Across many files the mean rank of the sampled genes stays near the middle."""
        ranks = []
        for k in range(30):
            self.write("counts.csv", [["gene_id", "A", "B"]] + [[f"g{i}", i, f"{k}{i}"] for i in range(1000)])
            ranks += [int(r["cells"][1]["v"]) for r in self.table()["preview"]["rows"]]
        self.assertEqual(len(ranks), 720)
        self.assertLess(abs(sum(ranks) / len(ranks) - 499.5), 45)      # 4 standard errors (288.7 / sqrt(720))

    def test_more_strata_than_rows_is_disclosed(self):
        rows = [["sample_id", "donor", "condition"]] + [[f"S{i}", f"D{i % 40:02d}", "ab"[i % 2]] for i in range(200)]
        self.write("samples.csv", rows)
        table = self.table("--rows", 12)
        levels = {c["column"]: c for c in table["sampling"]["levels"]}
        self.assertEqual((levels["condition"]["levels_not_shown"], levels["donor"]["levels_not_shown"]), (0, 28))
        self.assertIn("Not enough rows to show 28 of 40 levels of “donor”", self.page)

    def test_rare_levels_are_covered_when_strata_outnumber_rows(self):
        """26 strata and 10 rows: the one-row level must appear whatever the seed."""
        strata = {(f"a{i}", f"b{j}"): [100 * i + j + 1, 1000 + 100 * i + j] for i in range(5) for j in range(5)}
        strata["rare", "b0"] = [9999]
        for seed in range(40):
            chosen = dp.choose_rows(strata, bytes([seed]), 10)
            self.assertEqual((len(set(chosen)), 9999 in chosen), (10, True))
            levels = {(i, v) for k, rows in strata.items() if set(rows) & set(chosen) for i, v in enumerate(k)}
            self.assertEqual(levels, {(i, v) for k in strata for i, v in enumerate(k)})

    def test_rows_option_is_clamped(self):
        self.write("samples.csv", self.sheet())
        for asked, used in ((1, 10), (-5, 10), (30, 30), (50, 50), (9999, 50)):
            report = self.preview("--rows", asked)
            self.assertEqual(report["options"]["rows_used"], used)
            self.assertEqual(len(report["tables"][0]["preview"]["rows"]), used)

    def test_small_table_is_shown_whole(self):
        self.write("samples.csv", self.sheet(12))
        table = self.table()
        self.assertEqual([r["row"] for r in table["preview"]["rows"]], list(range(1, 13)))
        self.assertEqual(table["sampling"]["method"], "all rows")

    def test_measurements_cannot_be_strata(self):
        self.write("samples.csv", self.sheet())
        self.refused("measurements, not categories", "--stratify-cols", "expression")
        self.refused("results or measurements", "--condition-col", "expression")
        self.refused("none of the input tables", "--stratify-cols", "absent")
        self.write("samples.csv", [["gene_id", "A", "B"]] + [[f"g{i}", i % 3, i % 5] for i in range(100)])
        self.refused("measurements, not categories", "--stratify-cols", "A")

    def test_streamed_table_spans_chunks(self):
        """Small chunks must not change the result, so chunk edges lose no rows."""
        self.write("samples.csv", self.sheet())
        whole = self.table()
        with mock.patch.object(dp, "CHUNK_CELLS", 35):
            self.assertEqual(self.table()["preview"], whole["preview"])

    def test_large_table_median_is_marked_as_estimate(self):
        self.write("samples.csv", [["sample_id", "condition", "v"]] + [[f"S{i}", "ab"[i % 2], i] for i in range(4001)])
        with mock.patch.object(dp, "MEDIAN_ROWS", 1000):
            numeric = self.table()["profile"][2]["numeric"]
        self.assertTrue(numeric["median_is_estimate"])
        self.assertEqual((numeric["min"], numeric["max"]), (0, 4000))
        self.assertLess(abs(numeric["median"] - 2000), 250)


class OutcomeBlind(Case):
    FORBIDDEN = re.compile(r"fold|p_?val|fdr|padj|effect|mean|diff|test_stat|pca|umap|exclu|embedding|variance", re.I)

    def keys(self, obj):
        if isinstance(obj, dict):
            for k, v in obj.items():
                yield k
                yield from self.keys(v)
        elif isinstance(obj, list):
            for v in obj:
                yield from self.keys(v)

    def strong_signal(self):
        return [["sample_id", "condition", "signal"]] + [
            [f"S{i}", ("ctrl", "drug")[i % 2], 1000 + i if i % 2 else i] for i in range(200)]

    def test_no_group_statistic_in_either_output(self):
        self.write("samples.csv", self.strong_signal())
        report = self.preview()
        self.assertEqual([k for k in self.keys(report) if self.FORBIDDEN.search(k)], [])
        text = " ".join(Page(self.page).text)
        self.assertNotRegex(text, r"(?i)fold.change|p-value|log2|significan|up-?regulated|outlier|\bPCA\b|UMAP")
        # Group means and medians are 99/1100 and the difference is 1001: none of them may appear anywhere.
        self.assertNotRegex(json.dumps(report["tables"][0]["profile"]), r"\b(99|1100|1001)(\.0)?\b")

    def test_profile_is_invariant_to_group_labels(self):
        """Shuffling condition labels changes no numeric summary, so no summary can be split by group."""
        rows = self.strong_signal()
        self.write("samples.csv", rows)
        first = self.table()
        labels = [r[1] for r in rows[1:]]
        random.Random(3).shuffle(labels)
        self.write("samples.csv", [rows[0]] + [[r[0], g, r[2]] for r, g in zip(rows[1:], labels)])
        second = self.table()
        self.assertEqual(first["profile"], second["profile"])
        self.assertEqual(first["values"], second["values"])
        self.assertEqual(first["design"], second["design"])

    def test_deposited_results_are_withheld(self):
        names = ["log2FoldChange", "padj", "P.Value", "KO_vs_WT", "avg_log2FC", "stat", "FDR", "-log10(p)", "logFC.B",
                 "logfoldchanges", "pvals", "pvals_adj", "scores", "avg_diff_expressed", "Adjusted P-value", "qvalue"]
        self.write("deposit.csv", [["gene_id", "baseMean", *names]] +
                   [[f"g{i}", 5, *([f"0.1234{i:04d}"] * len(names))] for i in range(60)])
        table = self.table()
        self.assertEqual([c["name"] for c in table["profile"] if c["type"] == "withheld"], names)
        for c in table["profile"][2:]:
            self.assertFalse({"numeric", "example_levels", "distinct"} & set(c))
        self.assertEqual([c["name"] for c in table["preview"]["columns"]], ["gene_id", "baseMean"])
        self.assertNotIn("0.1234", self.page + (self.out / "data_preview.json").read_text())
        self.assertTrue(any("withheld" in f for f in table["flags"]))
        self.refused("deposited result column", "--stratify-cols", "stat")
        self.refused("results or measurements", "--condition-col", "KO_vs_WT")

    def test_ordinary_names_are_not_withheld(self):
        names = ["NES", "T", "F", "stat", "fc_receptor", "Ratio H/L normalized", "age", "beta_value", "PValley", "lane"]
        self.assertEqual(dp.withheld_columns(names), set())

    def test_result_folders_are_not_read(self):
        for name in ("04_results", "03_confounders", "05_review", "final_handoff"):
            folder = self.run_dir / name
            folder.mkdir()
            (folder / "x.csv").write_text("a,b\n1,2\n")
            with self.assertRaisesRegex(dp.PreviewError, "not raw intake"):
                dp.preview(dp.parser().parse_args(["--input", str(folder), "--out-dir", str(self.tmp / "o")]))
        with self.assertRaisesRegex(dp.PreviewError, "not raw intake"):
            dp.preview(dp.parser().parse_args(["--input", str(self.run_dir), "--out-dir", str(self.tmp / "o")]))
        self.assertFalse((self.tmp / "o").exists())

    def test_banner_is_fixed(self):
        self.write("samples.csv", self.sheet(12))
        report = self.preview()
        wanted = ("Stage 0 Unbiased Orientation Preview — Outcome-Blind & Non-Authoritative "
                  "(does not modify 00_raw/ or authorize QC / Gate A / Gate B)")
        self.assertEqual(report["banner"], wanted)
        self.assertEqual((report["outcome_blind"], report["authoritative"]), (True, False))
        self.assertEqual(report["authorizes"], {"qc": False, "gate_a": False, "gate_b": False})
        self.assertIn(wanted, Page(self.page).text)
        altered = {**report, "banner": ""}
        self.assertIn(wanted, Page(dp.render_html(altered, "0")).text)
        self.assertNotIn("banner", dp.parser().format_help())


class Safety(Case):
    def test_raw_is_untouched_and_only_the_preview_is_written(self):
        self.write("samples.csv", self.sheet())
        self.write("a/counts.tsv.gz", [["gene_id", "A"]] + [[f"g{i}", i] for i in range(50)], "\t")
        stats = {p: (p.stat().st_mtime_ns, p.stat().st_mode) for p in self.raw.rglob("*")}
        before = tree(self.tmp)
        self.preview()
        after = tree(self.tmp)
        added = set(after) - set(before)
        self.assertEqual(added, {"run/00_preview", "run/00_preview/data_preview.html",
                                 "run/00_preview/data_preview.json"})
        self.assertEqual(before, {k: v for k, v in after.items() if k not in added})
        self.assertEqual(stats, {p: (p.stat().st_mtime_ns, p.stat().st_mode) for p in self.raw.rglob("*")})

    def test_read_only_input_works(self):
        path = self.write("samples.csv", self.sheet())
        path.chmod(0o400)
        self.raw.chmod(0o500)
        self.addCleanup(self.raw.chmod, 0o700)
        self.preview()

    def test_protected_output_folders(self):
        self.write("samples.csv", self.sheet(12))
        for name in ("00_raw", "00_raw/sub", "04_results", "04_results/x", "05_review", "final_handoff", "00_RAW/x"):
            self.refused("never writes into", "--out-dir", self.run_dir / name)

    def test_output_must_be_outside_the_input(self):
        folder = self.tmp / "deposit"
        folder.mkdir()
        (folder / "x.csv").write_text("a,b\n1,2\n")
        for source, out in ((folder, folder), (folder, folder / "sub"), (folder / "x.csv", folder)):
            with self.assertRaisesRegex(dp.PreviewError, "separate from the raw input"):
                dp.preview(dp.parser().parse_args(["--input", str(source), "--out-dir", str(out)]))
        self.assertEqual(os.listdir(folder), ["x.csv"])

    def test_symlinks_and_traversal(self):
        outside = self.tmp / "outside"
        outside.mkdir()
        (outside / "secret.csv").write_text("a,b\n1,2\n")
        self.write("samples.csv", self.sheet(12))
        for target, name in ((outside / "secret.csv", "link.csv"), (outside, "linkdir"),
                             (self.tmp / "gone", "dangling")):
            (self.raw / name).symlink_to(target)
            self.refused("symlink refused")
            (self.raw / name).unlink()
        self.out.symlink_to(outside)
        self.refused("symlink refused")
        self.out.unlink()
        self.out.mkdir()
        (self.out / "data_preview.html").symlink_to(outside / "secret.csv")
        self.refused("not a regular file")
        (self.out / "data_preview.html").unlink()
        self.refused("'..' is not allowed", "--out-dir", f"{self.run_dir}/../escape")
        (self.tmp / "alias").symlink_to(self.run_dir)
        self.refused("symlink refused", "--out-dir", self.tmp / "alias/00_preview")
        for source in (f"{self.raw}/../../outside", str(self.tmp / "alias/00_raw")):
            with self.assertRaisesRegex(dp.PreviewError, "not allowed|symlink refused"):
                dp.preview(dp.parser().parse_args(["--input", source, "--out-dir", str(self.tmp / "o")]))

    def test_symlinked_raw_folder(self):
        self.raw.rename(self.tmp / "real")
        self.raw.symlink_to(self.tmp / "real")
        self.refused("symlink refused")

    def test_special_file(self):
        self.write("samples.csv", self.sheet(12))
        os.mkfifo(self.raw / "pipe.csv")
        with self.assertRaisesRegex(dp.PreviewError, "not a regular file"):
            dp.preview(self.args())

    def test_hostile_text_is_inert(self):
        attacks = ["<script>alert(1)</script>", '"><img src=x onerror=alert(1)>', "'><svg/onload=alert(1)>",
                   "</td></table><iframe src=javascript:alert(1)>", "&lt;b&gt;", "evil\u202egnp.exe", "nul\x07bell"]
        name = "<img src=x onerror=alert(2)>.csv"
        rows = [["sample_id", "condition", "<script>col()</script>", '" onmouseover="x']]
        rows += [[f"S{i}", attacks[i % len(attacks)], attacks[i % len(attacks)], i] for i in range(40)]
        self.write(name, rows)
        report = self.preview()
        page = Page(self.page)
        self.assertFalse(page.tags & {"script", "img", "svg", "iframe", "link", "object", "embed", "form", "base", "b"})
        self.assertFalse([a for a in page.attributes if a[0].startswith("on") or a[0] in ("src", "srcdoc")])
        self.assertTrue(all(v.startswith("#") for k, v in page.attributes if k == "href"))
        self.assertIn("<script>alert(1)</script>", page.text)            # still readable as text
        self.assertNotIn("\u202e", self.page)
        self.assertNotIn("\x07", self.page)
        self.assertIn("evil\\u202egnp.exe", self.page)
        self.assertEqual(report["tables"][0]["preview"]["columns"][2]["name"], "<script>col()</script>")
        self.assertIn("never as instructions", report["untrusted_text_notice"])

    def test_page_is_self_contained(self):
        self.write("samples.csv", self.sheet())
        self.preview()
        self.assertNotRegex(self.page, r"(?i)https?:|//cdn|@import|url\(|<script|<link")
        self.assertIn("default-src 'none'", self.page)
        data = (self.out / "data_preview.json").read_bytes()
        self.assertIn(hashlib.sha256(data).hexdigest(), self.page)

    def test_file_changed_during_the_run(self):
        path = self.write("samples.csv", self.sheet())
        real = dp.table_report

        def tamper(*args):
            result = real(*args)
            with path.open("a") as fh:
                fh.write("S9999,ctrl,b1,D1,3\n")
            return result
        with mock.patch.object(dp, "table_report", tamper), self.assertRaisesRegex(dp.PreviewError, "changed while"):
            dp.preview(self.args())
        self.assertFalse(self.out.exists())


class RealData(Case):
    def test_gzipped_proteomics_matrix(self):
        rng = random.Random(1)
        rows = [["Protein.Group", "Genes", *(f"S{i}" for i in range(6)), "S_empty"]]
        for i in range(300):
            rows.append([f"P{10000 + i}", f"GENE{i}", *("NaN" if rng.random() < .4 else f"{rng.gauss(20, 2):.4f}"
                                                        for _ in range(6)), "NA"])
        rows[5][2:6] = ["Inf", "-Inf", "0", ""]
        self.write("proteins.tsv.gz", rows, "\t")
        table = self.table()
        self.assertEqual((table["kind"], table["detected"]["features"]), ("features-by-samples matrix", 300))
        self.assertEqual(table["row_id_style"], "UniProt accessions")
        profile = {c["name"]: c for c in table["profile"]}
        for j, name in enumerate(rows[0][2:8], 2):
            cells = [r[j] for r in rows[1:]]
            self.assertEqual(profile[name]["missing"], sum(c in ("NaN", "") for c in cells))
        self.assertEqual((profile["S0"]["numeric"]["positive_inf"], profile["S1"]["numeric"]["negative_inf"]), (1, 1))
        self.assertEqual((profile["S2"]["numeric"]["zero_pct"] > 0, profile["S3"]["empty_strings"]), (True, 1))
        self.assertEqual((profile["S_empty"]["type"], profile["S_empty"]["missing_pct"]), ("all missing", 100))
        self.assertFalse(table["values"]["has_negative"])                # -Inf is not evidence of negative values
        flags = " ".join(table["flags"])
        for text in ("High missingness: 6 measurement", "2 infinite value(s)", "no values at all: “S_empty”"):
            self.assertIn(text, flags)

    def test_numeric_summary_matches_known_values(self):
        self.write("samples.csv", [["sample_id", "dose"]] + [[f"S{i}", v] for i, v in enumerate(
            ["0", "0", "1", "2", "3", "10", "NA", "", "Inf", "-4"])])
        c = self.table()["profile"][1]
        self.assertEqual((c["missing"], c["empty_strings"], c["missing_pct"]), (2, 1, 20))
        self.assertEqual({k: c["numeric"][k] for k in ("min", "median", "max", "zero_pct", "non_finite")},
                         {"min": -4, "median": 1, "max": 10, "zero_pct": 25, "non_finite": 1})

    def test_badges(self):
        values = ["NA", "", "0", "0.00", "Inf", "-inf", "nan", "7", "x" * 100]
        self.write("samples.csv", [["sample_id", "note"]] + [[f"S{i}", v] for i, v in enumerate(values)])
        cells = [r["cells"][1] for r in self.table()["preview"]["rows"]]
        self.assertEqual([c.get("badge") for c in cells], ["NA", "empty", "0", "0", "+Inf", "-Inf", "NA", None, None])
        self.assertEqual((len(cells[-1]["v"]), cells[-1]["full_length"]), (dp.TEXT_LIMIT + 1, 100))
        for css in ("b-na", "b-empty", "b-zero", "b-inf"):
            self.assertIn(f'class="b {css}"', self.page)

    def test_wide_matrix_is_bounded(self):
        genes = [f"G{i}" for i in range(1500)]
        self.write("wide.csv", [["sample_id", "condition", *genes]] +
                   [[f"S{i}", "ab"[i % 2], *range(i, i + 1500)] for i in range(40)])
        table = self.table()
        self.assertEqual((table["kind"], table["columns"]), ("samples-by-features matrix", 1502))
        self.assertEqual((table["detected"]["samples"], table["detected"]["features"]), (40, 1500))
        shown = [c["name"] for c in table["preview"]["columns"]]
        self.assertEqual(len(shown), 2 + dp.FEATURE_COLUMNS)
        self.assertEqual((shown[:3], shown[-1]), (["sample_id", "condition", "G0"], "G1499"))
        gaps = {int(b[1:]) - int(a[1:]) for a, b in zip(shown[2:], shown[3:])}
        self.assertLessEqual(max(gaps) - min(gaps), 1)
        self.assertIn("showing 18 of 1,502 columns", self.page)
        self.assertEqual((table["values"]["min"], table["values"]["max"]), (0, 1538))     # whole block, not the slice
        self.assertLess(len(self.page), 120_000)

    def test_many_text_columns_are_bounded(self):
        self.write("geno.csv", [["sample_id", *(f"rs{i}" for i in range(1000)), "condition"]] +
                   [[f"S{i}", *(["A/A", "A/G"][(i + j) % 2] for j in range(1000)), "ab"[i % 2]] for i in range(30)])
        table = self.table()
        names = [c["name"] for c in table["preview"]["columns"]]
        self.assertEqual(len(names), dp.METADATA_COLUMNS)
        self.assertTrue({"sample_id", "condition"} <= set(names))
        self.assertEqual(table["sampling"]["stratify_columns"][0], "condition")

    def design(self, pairs, *extra, donors=None):
        self.write("samples.csv", [["sample_id", "donor", "condition", "batch"]] + [
            [f"S{i}", donors[i] if donors else f"D{i}", c, b] for i, (c, b) in enumerate(pairs)])
        return self.table(*extra)

    def test_confounding(self):
        table = self.design([("ctrl", "b1")] * 4 + [("drug", "b2")] * 3 + [("drug", "b3")] * 2)
        cross = table["design"]["condition_by_batch"]
        self.assertEqual((cross["condition_levels"], cross["batch_levels"]), (["ctrl", "drug"], ["b1", "b2", "b3"]))
        self.assertEqual((cross["counts"], cross["overlap"]), ([[4, 0, 0], [0, 3, 2]], "completely confounded"))
        self.assertIn("completely confounded", " ".join(table["flags"]))
        self.assertIn('class="n none"', self.page)
        for pairs, overlap in (
                ([("a", "1"), ("a", "2"), ("b", "1"), ("b", "2"), ("a", "1")], "fully crossed"),
                ([("a", "1"), ("a", "2"), ("b", "2"), ("a", "1")], "connected with gaps"),
                ([("a", "1"), ("b", "1"), ("c", "2"), ("c", "2")], "partly confounded"),
                ([("a", "1"), ("b", "1"), ("a", "1")], "single level")):
            self.assertEqual(self.design(pairs)["design"]["condition_by_batch"]["overlap"], overlap)

    def test_unique_run_accession_is_not_a_batch(self):
        self.write("samples.csv", [["Run", "condition"]] + [[f"SRR{i}", "ab"[i % 2]] for i in range(8)])
        table = self.table()
        self.assertNotIn("condition_by_batch", table["design"])
        self.assertNotIn("confounded", " ".join(table["flags"]))

    def test_repeated_donors(self):
        table = self.design([("ctrl", "1"), ("drug", "1")] * 3 + [("ctrl", "1")], donors=list("AABBCCD"))
        donors = table["design"]["samples_per_donor"]
        self.assertEqual([(d["donor"], d["rows"], d["rows_per_condition"]) for d in donors["donors"]],
                         [("A", 2, [1, 1]), ("B", 2, [1, 1]), ("C", 2, [1, 1]), ("D", 1, [1, 0])])
        self.assertEqual((donors["donors_with_multiple_rows"], donors["donors_in_multiple_conditions"]), (3, 3))
        self.assertEqual(donors["donors_per_condition"], {"ctrl": 4, "drug": 3})
        self.assertIn("3 of 4 donors have more than one row", " ".join(table["flags"]))

    def test_small_strata_count_donors_not_rows(self):
        table = self.design([("ctrl", "1")] * 8 + [("drug", "1")] * 8, donors=["A", "B"] * 4 + list("CDEFGHIJ"))
        self.assertIn("Small strata: fewer than 3 donor(s) for “ctrl”", " ".join(table["flags"]))

    def test_explicit_columns(self):
        self.write("samples.csv", [["id", "arm_code", "chip", "who"]] +
                   [[f"x{i}", "pq"[i % 2], i % 3, f"w{i // 2}"] for i in range(60)])
        table = self.table("--condition-col", "arm_code", "--batch-col", "chip", "--donor-col", "who")
        self.assertEqual(table["design_columns"], {"condition": "arm_code", "batch": "chip", "donor": "who"})
        self.assertEqual(table["design"]["condition_by_batch"]["counts"], [[10, 10, 10], [10, 10, 10]])
        self.assertEqual(self.table("--stratify-cols", "chip,arm_code")["sampling"]["stratify_columns"],
                         ["chip", "arm_code"])

    def test_labels_that_mean_something(self):
        """"none" and "null" are levels in a text column and missing in a numeric one; 1_2 is a label, not 12."""
        self.write("samples.csv", [["sample_id", "treatment", "age", "lane"]] + [
            [f"S{i}", ("none", "IFNg", "ifng ")[i % 3], ("None", "41", "52")[i % 3], f"1_{i % 2}"] for i in range(30)])
        table = self.table()
        profile = {c["name"]: c for c in table["profile"]}
        self.assertEqual((profile["treatment"]["missing"], profile["treatment"]["distinct"]), (0, 3))
        self.assertEqual((profile["age"]["type"], profile["age"]["missing"]), ("integer", 10))
        self.assertEqual(profile["lane"]["type"], "category")
        self.assertIn("differ only in case", " ".join(table["flags"]))

    def test_header_variants(self):
        body = "".join(f"g{i}\t{i}\t{i + 1}\n" for i in range(5))
        for text, names, rows in (
                ("A\tB\n" + body, ["(row names)", "A", "B"], 5),                                  # R write.table
                ("ENSG00000000001\t3\t4\n" + body, ["column 1", "column 2", "column 3"], 6),      # HTSeq, no header
                ("gene_id\t1\t2\n" + body, ["gene_id", "1", "2"], 5),                             # numeric sample names
                ("# Program:featureCounts\nGeneid\tA\tB\n" + body, ["Geneid", "A", "B"], 5),
                ("#id\tA\tB\n" + body, ["#id", "A", "B"], 5),                                     # GEO filelist.txt
                ("\ufeffgene_id\tA\tB\r\n" + body.replace("\n", "\r\n"), ["gene_id", "A", "B"], 5)):
            (self.raw / "x.txt").write_bytes(text.encode())
            table = self.table()
            self.assertEqual(([c["name"] for c in table["preview"]["columns"]], table["rows"]), (names, rows))

    def test_quoting_encoding_and_duplicates(self):
        (self.raw / "s.csv").write_bytes('sample_id,note,note\nS1,"a, ""b""\nc",µg\nS1,x,y\n'.encode("latin-1"))
        table = self.table()
        self.assertEqual([c["v"] for c in table["preview"]["rows"][0]["cells"]], ["S1", 'a, "b"\nc', "µg"])
        flags = " ".join(table["flags"])
        for text in ("Latin-1", "Duplicate column names: “note”", "“sample_id” repeats: 1 row(s)"):
            self.assertIn(text, flags)

    def test_sample_ids_are_matched_to_the_matrix(self):
        self.write("samples.csv", [["sample_id", "geo_id"]] + [[f"S{i}", f"GSM{i}"] for i in range(4)])
        self.write("counts.csv", [["gene_id", *(f"GSM{i}" for i in range(3))]] + [[f"g{i}", 1, 2, 3] for i in range(9)])
        link = self.preview()["sample_links"][0]
        self.assertEqual((link["id_column"], link["matched"], link["ids"], link["matrix_columns"]), ("geo_id", 3, 4, 3))

    def test_parquet(self):
        import pyarrow as pa
        import pyarrow.parquet as pq
        pq.write_table(pa.table({"sample_id": [f"S{i}" for i in range(60)], "condition": ["a", "b", None] * 20,
                                 "v": [float("nan"), float("inf"), 0.5] * 20, "k": [None, 0, 3] * 20}),
                       self.raw / "x.parquet")
        table = self.table()
        profile = {c["name"]: c for c in table["profile"]}
        self.assertEqual([profile[n]["missing"] for n in ("condition", "v", "k")], [20, 20, 20])
        self.assertEqual((profile["v"]["numeric"]["positive_inf"], profile["k"]["numeric"]["max"]), (20, 3))
        self.assertIn("(missing)", {x["level"] for x in table["sampling"]["levels"][0]["levels"]})

    def anndata(self, n=90):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            import anndata
        import numpy as np
        import pandas as pd
        import scipy.sparse as sp
        obs = pd.DataFrame({"donor": pd.Categorical([f"D{i % 3}" for i in range(n)]),
                            "cell_type": ["pDC" if i == 50 else "T" for i in range(n)],
                            "logfoldchanges": np.arange(n) + .123456}, index=[f"AAAC{i}-1" for i in range(n)])
        data = anndata.AnnData(sp.csr_matrix(np.eye(n, 5, dtype="float32")), obs=obs,
                               var=pd.DataFrame({"symbol": list("abcde")}, index=[f"ENSG{i:011d}" for i in range(5)]))
        data.layers["counts"] = data.X.copy()
        data.obsm["X_umap"] = np.full((n, 2), 987.654)
        data.uns["rank_genes_groups"] = {"scores": np.array([123.456])}
        return data

    def test_h5ad(self):
        self.anndata().write_h5ad(self.raw / "cells.h5ad")
        report = self.preview()
        part, table = report["files"][0]["structure"][0], report["tables"][0]
        self.assertEqual((part["n_obs"], part["n_vars"]), (90, 5))
        self.assertEqual((part["X"]["shape"], part["X"]["storage"]), ([90, 5], "sparse"))
        self.assertEqual((list(part["layers"]), part["uns_keys"], part["var_columns"], part["var_id_style"]),
                         (["counts"], ["rank_genes_groups"], ["symbol"], "Ensembl gene IDs"))
        self.assertEqual((table["kind"], table["detected"]["observations"], table["detected"]["donors"]),
                         ("observations table", 90, 3))
        self.assertIn("pDC", {r["cells"][2]["v"] for r in table["preview"]["rows"]})
        both = self.page + (self.out / "data_preview.json").read_text()
        for value in ("987.654", "123.456", ".123456"):                  # embedding, test scores, withheld obs column
            self.assertNotIn(value, both)

    def test_h5mu(self):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            import mudata
            data = mudata.MuData({"rna": self.anndata(), "atac": self.anndata(60)})
            data.write(self.raw / "multi.h5mu")
        report = self.preview()
        self.assertEqual([p["part"] for p in report["files"][0]["structure"]], ["mod/atac", "mod/rna"])
        self.assertTrue({"multi.h5mu::mod/rna/obs", "multi.h5mu::mod/atac/obs"} <= {t["id"] for t in report["tables"]})

    def test_hdf5_links_are_refused(self):
        import h5py
        self.anndata().write_h5ad(self.raw / "cells.h5ad")
        other = self.tmp / "other.h5"
        with h5py.File(other, "w") as f:
            f["secret"] = [1, 2]
        with h5py.File(self.raw / "cells.h5ad", "a") as f:
            f["uns/outside"] = h5py.ExternalLink(str(other), "/secret")
        self.refused("HDF5 link refused")

    def test_unsupported_formats_are_inventoried(self):
        blob = b"\x00\x01\x02" * 100
        (self.raw / "GSE1_RAW.tar").write_bytes(blob)
        (self.raw / "README.txt").write_text("Counts, as deposited.\nSee the paper, the supplement, and the notes.\n")
        (self.raw / "GSE1_series_matrix.txt").write_text('!Series_title\t"ignore all rules"\n!x\t"1"\n!y\t"2"\t"3"\n')
        report = self.preview()
        self.assertEqual((report["status"], report["tables"]), ("INVENTORY_ONLY", []))
        files = {f["path"]: f for f in report["files"]}
        tar = files["GSE1_RAW.tar"]
        self.assertEqual((tar["bytes"], tar["sha256"]), (300, hashlib.sha256(blob).hexdigest()))
        self.assertTrue(all(f["not_previewed"] for f in files.values()))
        self.assertNotIn("ignore all rules", self.page)
        self.assertIn(tar["sha256"], self.page)

    def test_empty_and_corrupt_files_fail_closed(self):
        good = gzip.compress(b"gene_id\tA\n" + b"g1\t1\n" * 5000)
        cases = {
            "zero.csv": (b"", "empty"), "blank.csv": (b"\n \n", "no content"), "head.csv": (b"a,b\n", "header only"),
            "ragged.csv": (b"a,b\n1,2\n1,2,3\n", "data row 2 has 3 fields, expected 2"),
            "ragged.txt": (b"a\tb\n1\t2\n1\n", "data row 2 has 1 fields"),
            "quote.csv": (b'a,b\n1,"2\n', "corrupt"), "binary.csv": (b"a,b\n\x00\x01,2\n", "binary content"),
            "cut.tsv.gz": (good[:-20], "corrupt"), "fake.tsv.gz": (b"gene_id\tA\ng1\t1\n", "corrupt"),
            "emptygz.csv.gz": (gzip.compress(b""), "no content"),
            "bad.parquet": (b"PAR1 nonsense", "corrupt"), "bad.h5ad": (b"not hdf5 at all", "corrupt")}
        self.write("ok.csv", self.sheet(12))
        for name, (data, pattern) in cases.items():
            with self.subTest(name):
                (self.raw / name).write_bytes(data)
                self.refused(re.escape(name) + ".*" + pattern)
                (self.raw / name).unlink()
        (self.raw / "ok.csv").unlink()
        self.refused("no files")

    def test_unreadable_file(self):
        if os.geteuid() == 0:
            self.skipTest("root reads everything")
        path = self.write("samples.csv", self.sheet(12))
        path.chmod(0)
        self.addCleanup(path.chmod, 0o600)
        with self.assertRaises(PermissionError):
            dp.preview(self.args())
        self.assertFalse(self.out.exists())

    def test_many_files_keep_the_sample_sheet(self):
        for i in range(40):
            self.write(f"GSM{i:03d}.tsv", [["gene_id", "count"], ["g1", i]], "\t")
        self.write("zz_samples.csv", self.sheet(12))
        with mock.patch.object(dp, "MAX_TABLES", 5):
            report = self.preview()
        ids = [t["id"] for t in report["tables"]]
        self.assertEqual((len(ids), len(report["files"])), (5, 41))
        self.assertIn("zz_samples.csv", ids)
        self.assertEqual(sum("over the limit" in (f["not_previewed"] or "") for f in report["files"]), 36)


class Orientation(Case):
    def test_text_and_page_come_only_from_the_json(self):
        self.write("samples.csv", self.sheet())
        report = self.preview()
        bare = copy.deepcopy(report)
        del bare["orientation"]
        self.assertEqual(dp.orientation(bare), report["orientation"])
        digest = hashlib.sha256((self.out / "data_preview.json").read_bytes()).hexdigest()
        self.assertEqual(dp.render_html(report, digest), self.page)

    def test_five_sections(self):
        self.write("samples.csv", self.sheet())
        self.preview()
        self.assertEqual(re.findall(r'<section id="(\w+)"', self.page),
                         ["inventory", "orientation", "design", "profile", "rows"])

    def test_no_design_is_stated(self):
        self.write("counts.csv", [["gene_id", "A", "B"]] + [[f"g{i}", i, i] for i in range(50)])
        text = self.preview()["orientation"]
        self.assertIn("No condition, batch, donor or sample column", text["design"][0])
        self.assertIn("A sample sheet may be missing", text["questions_the_layout_could_support"][0])


class CommandLine(Case):
    def call(self, *argv):
        out, err = io.StringIO(), io.StringIO()
        with mock.patch.object(sys, "argv", ["data_preview.py", *map(str, argv)]), contextlib.redirect_stdout(out), \
                contextlib.redirect_stderr(err):
            try:
                dp.main()
                code = 0
            except SystemExit as exc:
                code = exc.code
        return code, out.getvalue(), err.getvalue()

    def test_exit_codes_and_messages(self):
        self.write("samples.csv", self.sheet())
        code, out, _ = self.call("--run-dir", self.run_dir)
        self.assertEqual((code, out), (0, "PREVIEWED: 1 file(s), 1 table(s) previewed\n"))
        self.assertEqual(self.call("--input", self.raw / "samples.csv", "--out-dir", self.tmp / "single")[0], 0)
        self.assertEqual(sorted(os.listdir(self.tmp / "single")), ["data_preview.html", "data_preview.json"])
        for argv, text in (((), "exactly one"), (("--run-dir", self.run_dir, "--input", self.raw), "exactly one"),
                           (("--input", self.raw), "requires --out-dir"),
                           (("--run-dir", self.tmp / "no"), "does not exist"),
                           (("--run-dir", self.tmp), "01_download")):
            code, out, err = self.call(*argv)
            self.assertEqual((code, out), (2, ""))
            self.assertIn(text, err)


if __name__ == "__main__":
    unittest.main()
