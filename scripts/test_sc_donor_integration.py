#!/usr/bin/env python3
"""Sprint 2B regression: CITE-seq RNA and ADT donor views matched to bulk proteomics.

The fixture (studies/integration/synthetic.py) takes eight donors, two cell types and one isotype control through the
real run_sc.py phases, mock Gate A and fixture handoff. One cell type gives three views from two parent runs.

  Exports, RequiredNegatives, FurtherNegatives
                       no R needed, as in CI: a Python stand-in replaces model.R, every other step is the production code.
  EndToEnd             model.R, MultiAssayExperiment, MOFA2 (B1) and mixOmics (B2); skipped when R lacks them.

Negatives come in two layers. A file changed after Gate A is stopped by the evidence hashes. The same change with every
hash refreshed and a new mock Gate A must still be stopped by the donor-view resolver. Both stop before any model input
exists. Run one class or test by name to split the suite, for example EndToEnd.test_b1."""
import contextlib
from copy import deepcopy
import hashlib
import io
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
from types import SimpleNamespace
import unittest

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT/"studies/integration"), str(ROOT/"scripts")]
from synthetic import CITE_DONORS, CITE_TYPES, H, O, V, cite_parent, decision, manifest, matched_manifest, mock, \
    parent, read, save
import run_integration as runner
import run_sc
from test_numeric_support import freeze_numeric, rebind_model
import stats_diagnostics as stats
import validate_integration as vi

KIND = CITE_TYPES[1]
VIEWS = "04_results/integration_views"
TMP = tempfile.TemporaryDirectory(prefix="donor-views-")
BUILT = {}


def setUpModule():
    from test_anchors import isolated_anchors
    unittest.enterModuleContext(isolated_anchors())


def tearDownModule():
    TMP.cleanup()


def build(name, **kwargs):
    """Fixture parents are built once per process and never edited; tests that mutate work on a copy."""
    if name not in BUILT:
        root = Path(TMP.name)/name
        root.mkdir()
        with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
            run, parents = cite_parent(root, **kwargs)
            bulk = parent(root, "Protein", CITE_DONORS, 40, 5, shuffle=True)
        BUILT[name] = run, parents, bulk
    return BUILT[name]


def pick(parents, kind=KIND):
    return [p for p in parents if read(Path(p["run_dir"])/p["donor_view"]["path"])["cell_type"] == kind]


def relative(entry):
    """The same parent, spelled as a path relative to the project root."""
    return dict(entry, run_dir=os.path.relpath(Path(entry["run_dir"]).resolve(), ROOT.resolve()))


def engines():
    return all(vi.engine_version(p) for p in ("MOFA2", "mixOmics", "MultiAssayExperiment", "edgeR", "Seurat"))


class Case(unittest.TestCase):
    def setUp(self):
        self.dir = Path(tempfile.mkdtemp(dir=TMP.name))

    def phase(self, name, run, doc=None, fixture=True):
        path = self.dir/"manifest.json"
        if doc is not None:
            save(path, doc)
        with contextlib.redirect_stdout(io.StringIO()):
            runner.phase(SimpleNamespace(command=name, run_dir=run, fixture=fixture, manifest=path))

    def integration(self, doc):
        run = Path(tempfile.mkdtemp(dir=self.dir))
        (run/O).mkdir()
        save(run/vi.MANIFEST_REL, doc)
        return run

    def validate(self, doc, fixture=True):
        return vi.validate(self.integration(doc), ROOT, fixture)

    def audit(self, run, *args, fixture=True):
        """Standalone stats_diagnostics.py: (exit code, finding details)."""
        out = Path(tempfile.mkdtemp(dir=self.dir))/"audit"
        with contextlib.redirect_stdout(io.StringIO()):
            code = stats.main(["integration-audit", *map(str, args or ("--integration-dir", run)), "--out", str(out),
                               *(["--fixture"] if fixture and not args else [])])
        return code, " ".join(f["detail"] for f in read(out/"report.json")["findings"])

    def blocked_everywhere(self, doc, pattern, fixture=True):
        """The validator, the statistical audit and the runner, including the runner's own loader."""
        report = self.validate(doc, fixture)
        self.assertEqual(report["status"], "BLOCK")
        self.assertRegex("; ".join(report["errors"]), pattern)
        code, detail = self.audit(self.integration(doc), fixture=fixture)
        self.assertEqual(code, 1)
        self.assertRegex(detail, pattern)
        with self.assertRaisesRegex(ValueError, pattern):
            runner.diagnostic_views(doc, fixture)
        self.blocks(doc, pattern, fixture)

    def blocks(self, doc, pattern, fixture=True):
        """The runner stops in prepare: no reviewed plan, no model input and no fit can exist."""
        run = self.dir/f"blocked{len(list(self.dir.iterdir()))}"
        with self.assertRaisesRegex(ValueError, pattern):
            self.phase("prepare", run, doc, fixture)
        self.assertFalse((run/H/"model_inputs").exists() or (run/H/runner.LOCK).exists() or (run/H/runner.AUDIT).exists())


class Exports(Case):
    def setUp(self):
        super().setUp()
        self.run_dir, self.parents, self.bulk = build("base")
        self.views = pick(self.parents)

    def descriptors(self):
        return [read(self.run_dir/p["donor_view"]["path"]) for p in self.views]

    def test_handoff(self):
        index = read(self.run_dir/"final_handoff/HANDOFF.json")
        self.assertEqual((index["schema_version"], index["status"], index["release_status"]),
                         ("1.1", "FIXTURE_ONLY", "BLOCKED_PENDING_VISUAL_REVIEW"))
        self.assertNotIn("integration_parent", index)
        self.assertEqual(index["canonical_matrix"]["unit_level"], "cell")
        self.assertEqual(index["canonical_matrix"]["path"], "02_qc_and_prep/filtered.h5mu")
        self.assertEqual(len(self.parents), 4)                       # 2 assays x 2 cell types
        self.assertEqual({p["donor_view"]["assay"] for p in self.views}, {"rna", "adt"})
        for p in self.parents:
            for rel in (p["primary_table"], p["donor_view"]["path"]):
                self.assertEqual((self.run_dir/"final_handoff"/rel).read_bytes(), (self.run_dir/rel).read_bytes())

    def test_values_and_axes(self):
        """Recompute both matrices with pandas from the cell-level container, not from the exporter's inputs."""
        rna, prot = run_sc.read_pair(self.run_dir/"02_qc_and_prep/filtered.h5mu")
        cells = rna.obs.cell_type == KIND
        donor = rna.obs.donor[cells]
        counts = rna.to_df()[cells.to_numpy()].groupby(donor.to_numpy()).sum().T
        a, b = self.descriptors()
        rna_view, adt_view = (a, b) if a["assay"] == "rna" else (b, a)
        x = pd.read_csv(self.run_dir/rna_view["matrix"]["path"], dtype={"feature_id": str}).set_index("feature_id")
        self.assertEqual(list(x), CITE_DONORS)
        counts = counts.loc[counts.sum(axis=1) > 0]
        np.testing.assert_allclose(x, np.log2(1+1e6*counts/counts.sum()), rtol=1e-10)
        z = pd.read_csv(self.run_dir/O/"adt_normalized.csv", index_col="cell_id").loc[rna.obs_names[cells]]
        y = pd.read_csv(self.run_dir/adt_view["matrix"]["path"], index_col="feature_id")
        np.testing.assert_allclose(y, z.groupby(donor.to_numpy()).mean().T, rtol=1e-10)
        self.assertEqual(list(y), CITE_DONORS)
        ledger = pd.read_csv(self.run_dir/rna_view["metadata"]["path"], dtype=str)
        self.assertEqual(list(ledger), ["sample_id", "donor", "condition", "cell_type", "n_cells"])
        self.assertTrue((ledger.sample_id == ledger.donor).all() and list(ledger.donor) == CITE_DONORS)
        self.assertEqual(ledger.n_cells.astype(int).tolist(), donor.value_counts()[CITE_DONORS].tolist())

    def test_descriptors(self):
        a, b = self.descriptors()
        self.assertEqual(a["membership_sha256"], b["membership_sha256"])
        self.assertEqual(a["donor_axis_sha256"], b["donor_axis_sha256"])
        self.assertEqual(a["donor_axis_sha256"], vi.canonical_json_sha256(CITE_DONORS))
        self.assertNotEqual(a["matrix"]["path"], b["matrix"]["path"])
        by = {d["assay"]: d for d in (a, b)}
        self.assertEqual((by["rna"]["aggregation"], by["rna"]["scale"], by["rna"]["excluded_controls"]),
                         ("sum", "log2_1p_cpm", []))
        self.assertEqual((by["adt"]["aggregation"], by["adt"]["scale"], by["adt"]["excluded_controls"]),
                         ("mean", "clr", ["IgG1"]))
        registry = read(self.run_dir/vi.REGISTRY_REL)
        self.assertEqual(registry["unit_level"], "cell")
        self.assertFalse([m for m in registry["matrices"] if "integration_views" in m["path"]])
        self.assertEqual(sorted(p.name for p in (self.run_dir/VIEWS).iterdir()), ["pb_000", "pb_001"])
        reviewed = {i["path"] for i in read(self.run_dir/V/"evidence_manifest_stage2_r1.json")["files"]}
        files = {"run/"+p.relative_to(self.run_dir).as_posix() for p in (self.run_dir/VIEWS).rglob("*") if p.is_file()}
        self.assertEqual(len(files), 10)
        self.assertLessEqual(files, reviewed)

    def test_no_isotype_control(self):
        tables = [self.run_dir/O/"adt_normalized.csv", *(self.run_dir/VIEWS).rglob("*.csv")]
        self.assertEqual(len(tables), 7)
        self.assertFalse([p for p in tables if "IgG1" in p.read_text()])

    def test_repeated_export_is_identical(self):
        run = self.dir/"copy"
        shutil.copytree(self.run_dir, run, ignore=shutil.ignore_patterns("final_handoff", "05_review"))
        before = {p.relative_to(run): p.read_bytes() for p in (run/VIEWS).rglob("*") if p.is_file()}
        shutil.rmtree(run/VIEWS)
        rna, _ = run_sc.read_pair(run/"02_qc_and_prep/filtered.h5mu")
        cfg = read(run/vi.CONFIG_REL)
        groups, _ = run_sc.pseudobulk(rna, cfg, run/O)
        canonical = next(m for m in read(run/vi.REGISTRY_REL)["matrices"] if m["canonical"])
        run_sc.export_views(run, cfg, groups, rna.obs, canonical)
        self.assertEqual(before, {p.relative_to(run): p.read_bytes() for p in (run/VIEWS).rglob("*") if p.is_file()})

    def test_axis_hash_inputs(self):
        self.assertEqual(vi.canonical_json_sha256(["é", "1"]), hashlib.sha256('["é","1"]'.encode()).hexdigest())
        for bad in (["a", "a"], ["a", ""], [" a"], ["a\n"], ["NA"], [1], []):
            with self.assertRaises(ValueError):
                vi.axis_sha256(bad, "donor IDs")
        rows = [("2", "T", "b"), ("1", "T", "a")]
        self.assertEqual(vi.membership_sha256(rows), vi.canonical_json_sha256([["1", "T", "a"], ["2", "T", "b"]]))
        with self.assertRaises(ValueError):
            vi.membership_sha256([("1", "T", "a"), ("2", "T", "a")])
        with self.assertRaises(ValueError):
            vi.canonical_json_sha256([float("nan")])

    def load_matched(self, doc, shared, components):
        """Validator, statistical audit and model-input loading, without an R engine."""
        report = self.validate(doc)
        self.assertEqual(report["status"], "PASS", report["errors"])
        self.assertEqual(len(report["upstream"]), 3)
        run = self.integration(doc)
        with contextlib.redirect_stdout(io.StringIO()):
            self.assertEqual(stats.main(["integration-audit", "--integration-dir", str(run), "--fixture", "--out",
                                         str(run/"diag")]), 0)
        audit = read(run/"diag/report.json")
        self.assertEqual((audit["matched_donors"], audit["wnn"]), (shared, {}))
        self.assertTrue((self.run_dir/O/"wnn_weights.csv").is_file())       # present in the parent, never attached
        views, weights = runner.diagnostic_views(doc, True)
        self.assertEqual(weights, {})
        self.assertEqual([v.name for v in views], [e["assay_id"] for e in doc["upstream_runs"]])
        self.assertTrue(all(v.cells is None and v.depth is None for v in views))
        inputs = run/"inputs"
        inputs.mkdir()
        counts, common = runner.matched_inputs(doc, dict(decision(doc["regime"]), components=components),
                                               dict(audit, fixture=True), inputs)
        self.assertEqual(common, len(shared))
        self.assertEqual(len(counts), 3)
        for name in counts:
            with (inputs/f"{name}.matrix.csv").open() as fh:
                self.assertEqual(fh.readline().strip().split(","), ["feature_id", *shared])
        self.assertEqual(pd.read_csv(inputs/"donors.csv", dtype=str).donor.tolist(), shared)
        return counts

    def test_matched_b1_and_b2(self):
        self.assertNotEqual(list(pd.read_csv(Path(self.bulk["run_dir"])/"02_qc_and_prep/view.csv", nrows=0))[1:],
                            [f"Protein_{i}" for i in range(8)])
        for regime, components in (("B1", 2), ("B2", 1)):
            counts = self.load_matched(matched_manifest(regime, self.views, self.bulk), CITE_DONORS, components)
            self.assertEqual({c["unmatched"] for c in counts.values()}, {0})

    def test_partial_overlap(self):
        run, parents, bulk = build("partial", missing=[(CITE_DONORS[-1], KIND)])
        self.run_dir, views, seven = run, pick(parents), CITE_DONORS[:-1]
        for p in views:
            d = read(run/p["donor_view"]["path"])
            self.assertEqual((d["donor_ids"], d["n_donors"]), (seven, 7))
            self.assertNotIn(CITE_DONORS[-1], (run/d["matrix"]["path"]).read_text().split("\n")[0].split(","))
        self.assertIn(CITE_DONORS[-1], (run/"01_download/samples.csv").read_text())   # the study has eight donors
        counts = self.load_matched(matched_manifest("B2", views, bulk, shared=7), seven, 1)
        self.assertEqual(counts["Protein"]["unmatched"], 1)
        self.blocks(matched_manifest("B2", views, bulk, shared=8), "unit sets differ")

    def test_study_count(self):
        from integration_report import parent_label, parent_unit_sets
        runs = matched_manifest("B1", self.views, self.bulk)["upstream_runs"]
        self.assertEqual(parent_label(runs), "3 views from 2 parent studies")
        self.assertEqual(parent_label([runs[0], runs[2]]), "2 parent studies")
        sets = parent_unit_sets(runs, runner.parent)
        self.assertTrue(all(ids == set(CITE_DONORS) for ids, _ in sets.values()))
        self.assertIn("integration_views/pb_001/donors.csv", sets[runs[0]["assay_id"]][1])


    def test_reports_count_one_study_per_resolved_path(self):
        """A relative and an absolute path to one CITE-seq run are one study in every report output."""
        import integration_report as report
        doc = matched_manifest("B2", [self.views[0], relative(self.views[1])], self.bulk)
        self.assertNotEqual(doc["upstream_runs"][0]["run_dir"], doc["upstream_runs"][1]["run_dir"])
        self.assertEqual(self.validate(doc)["status"], "PASS")
        run = self.integration(doc)
        out, dest = run/O, self.dir/"report"
        dest.mkdir()
        self.audit(run)
        audit = read(next(self.dir.glob("*/audit/report.json")))
        names = [e["assay_id"] for e in doc["upstream_runs"]]
        counts = {n: dict(input=9, retained=8, unmatched=0) for n in names}
        metrics = dict(max_batch_R2=None)
        lock = dict(manifest=doc, fixture=True, counts=counts, common=8, decision=decision("B2"))
        save(out/"integration_audit.json", audit)
        save(out/"model_attrition.json", dict(regime="B2", views=counts, common=8, common_unit="donors"))
        save(out/"analysis_summary.json", metrics)
        pd.DataFrame([dict(view=n, factor=f, R2=.4) for n in names for f in ("F1", "joint")]).to_csv(
            out/"variance_explained.csv", index=False)
        report.plot_audit(audit, out)
        report.model_plot(out, run, "B2")
        import data_forensics as df
        df.receipt(run,[],attempts=1,features_tested=None,passing=None)
        report.report(run, dest, lock, dict(round=1, gate_status="TEST_PASS"))
        pdf = subprocess.run(["pdftotext", dest/"Integration_Report.pdf", "-"], capture_output=True, text=True, check=True)
        for text in (pdf.stdout, (dest/"integration_schematic.html").read_text(),
                     report.proposal(lock, dict(audit, caveats=[]), metrics)):
            text = " ".join(text.split())
            self.assertIn("3 views from 2 parent studies", text)
            self.assertNotIn("3 parent", text)


class Mutations(Case):
    def setUp(self):
        super().setUp()
        source, _, self.bulk = build("base")
        self.run_dir = self.dir/"CITESEQ"
        shutil.copytree(source, self.run_dir, ignore=shutil.ignore_patterns("final_handoff"))
        import data_forensics as df
        shutil.copytree(df.anchor(source),df.anchor(self.run_dir),dirs_exist_ok=True)
        self.views = pick(deepcopy(BUILT["base"][1]))
        for v in self.views:
            v["run_dir"] = str(self.run_dir)
        self.folder = self.run_dir/VIEWS/"pb_001"
        self.rna = next(v for v in self.views if v["donor_view"]["assay"] == "rna")
        self.adt = next(v for v in self.views if v["donor_view"]["assay"] == "adt")

    def doc(self, views=None, regime="B2"):
        return matched_manifest(regime, views or self.views, self.bulk)

    def edit(self, name, change):
        path = self.folder/name
        text = path.read_text()
        new = change(text)
        self.assertNotEqual(text, new)
        path.write_text(new)

    def descriptor(self, assay, **fields):
        path = self.folder/f"{assay}.view.json"
        save(path, {**read(path), **fields})

    def review_again(self):
        """Refresh every recorded hash and repeat the mock Gate A, as if the change had been reviewed and missed."""
        for assay in ("rna", "adt"):
            d = read(self.folder/f"{assay}.view.json")
            self.descriptor(assay, **{k: {"path": d[k]["path"], "sha256": vi.sha256(self.run_dir/d[k]["path"])}
                                      for k in ("matrix", "metadata", "source", "observations", "canonical")})
        rebind_model(self.run_dir)
        for path in (self.run_dir/V).iterdir():
            if path.name != "stage2_proposal.md":
                shutil.rmtree(path) if path.is_dir() else path.unlink()
        bundle = mock(self.run_dir, "stage2")["bundle_sha256"]
        for v in self.views:
            v["stage2_bundle_sha256"] = bundle
            v["primary_table_sha256"] = vi.sha256(self.run_dir/v["primary_table"])
            v["donor_view"]["sha256"] = vi.sha256(self.run_dir/v["donor_view"]["path"])

    def both_layers(self, pattern):
        self.blocks(self.doc(), "Reviewed evidence changed")
        self.review_again()
        self.blocks(self.doc(), pattern)

    def validated_errors(self):
        return str(self.validate(self.doc())["errors"])


class RequiredNegatives(Mutations):
    """The eight mutations of the Sprint 2B specification."""
    def test_control_passes_after_review_again(self):
        self.review_again()
        report = self.validate(self.doc())
        self.assertEqual(report["status"], "PASS", report["errors"])

    def test_1_condition(self):
        self.edit("donors.csv", lambda s: s.replace("001,001,control", "001,001,treated"))
        self.both_layers("condition or batch for donor 001 differs")

    def test_2_matrix_byte(self):
        def flip(s):
            i = s.index("\n") + s[s.index("\n"):].index(".") + 1
            return s[:i] + str((int(s[i])+1) % 10) + s[i+1:]
        self.edit("rna.csv", flip)
        self.both_layers("values differ from their reviewed source")

    def test_2_matrix_byte_adt(self):
        self.edit("adt.csv", lambda s: s[:-2] + str((int(s[-2])+1) % 10) + "\n")
        # The last printed digit is below the numeric tolerance, so only the hash layer can see it.
        self.blocks(self.doc(), "Reviewed evidence changed")

    def test_3_donor_order(self):
        self.edit("rna.csv", lambda s: s.replace("001,002", "002,001", 1))
        self.both_layers("donor order differs")

    def test_4_membership(self):
        for assay in ("rna", "adt"):
            self.descriptor(assay, membership_sha256="0"*64)
        self.both_layers("cell membership differs")

    def test_5_cell_type(self):
        other = CITE_TYPES[0]
        obs = pd.read_csv(self.run_dir/vi.OBSERVATIONS_REL, dtype=str)
        obs = obs[obs.cell_type == other]
        sizes = obs.groupby("donor").size()
        ledger = pd.read_csv(self.folder/"donors.csv", dtype=str).assign(cell_type=other)
        ledger["n_cells"] = sizes[ledger.donor].to_numpy()
        ledger.to_csv(self.folder/"donors.csv", index=False)
        for assay in ("rna", "adt"):       # a fully consistent relabel: only the fitted group can contradict it
            self.descriptor(assay, cell_type=other,
                            membership_sha256=vi.membership_sha256(zip(obs.donor, obs.cell_type, obs.cell_id)))
        self.both_layers("not the pseudobulk group fitted for cell type")

    def test_6_stale_round(self):
        review = self.run_dir/V
        first = read(review/"critic_gate_stage2_r1.json")
        save(review/"critic_gate_stage2_r1.json", dict(first, gate_status="REVISE"))
        (review/"stage2_rebuttal_r1.md").write_text("Clarified the donor model.\n")
        mock(self.run_dir, "stage2", 2)
        self.blocks(self.doc(), "must be the latest round")

    def test_7_duplicate_rna(self):
        twin = dict(deepcopy(self.rna), assay_id="second.rna")
        self.blocks(self.doc([self.rna, twin]), "Duplicate parent CITESEQ")

    def test_8_canonical_container(self):
        rel = "02_qc_and_prep/filtered.h5mu"
        swap = dict(primary_table=rel, primary_table_sha256=vi.sha256(self.run_dir/rel))
        self.blocks(self.doc([dict(self.rna, **swap), self.adt]), "primary_table is not the reviewed donor view matrix")
        self.blocks(self.doc([dict(self.rna, primary_table_format="h5mu", **swap), self.adt]), "'csv' was expected")
        bare = {k: v for k, v in self.rna.items() if k != "donor_view"}
        self.blocks(self.doc([dict(bare, primary_table_format="h5mu", **swap), self.adt]), "'donor_view' is a required")


class FurtherNegatives(Mutations):
    def test_live_mode_rejects_fixture_parent(self):
        self.blocks(self.doc(), "live PASS required", fixture=False)
        with self.assertRaises(ValueError):
            vi.resolve_donor_view(self.rna, ROOT)
        run = self.integration(self.doc())
        with contextlib.redirect_stdout(io.StringIO()):
            self.assertEqual(stats.main(["integration-audit", "--integration-dir", str(run), "--out", str(run/"d")]), 1)

    def test_other_tables(self):
        for rel in ("04_results/differential_expression.csv", "02_qc_and_prep/obs.csv", "04_results/adt_normalized.csv",
                    "04_results/pb_001/counts.csv"):
            swap = dict(self.rna, primary_table=rel, primary_table_sha256=vi.sha256(self.run_dir/rel))
            report = self.validate(self.doc([swap, self.adt]))
            self.assertIn("primary_table is not the reviewed donor view matrix", str(report["errors"]))
        # Schema 1.0 and a relabeled modality do not bypass the view.
        bare = {k: v for k, v in self.rna.items() if k != "donor_view"}
        doc = dict(self.doc([bare]), schema_version="1.0")
        self.assertIn("'1.1' was expected", str(self.validate(doc)["errors"]))
        doc["upstream_runs"][0]["modality"] = "bulk_rnaseq"
        self.assertIn("differs from the parent's recorded 'citeseq'", str(self.validate(doc)["errors"]))

    def test_unsafe_paths(self):
        good = self.rna["donor_view"]
        for path in (str(self.run_dir/good["path"]), "../CITESEQ/"+good["path"], "04_results/../"+good["path"]):
            entry = dict(self.rna, donor_view=dict(good, path=path))
            self.assertEqual(self.validate(self.doc([entry, self.adt]))["status"], "BLOCK")
            with self.assertRaisesRegex(ValueError, "unsafe path"):
                vi.resolve_donor_view(entry, ROOT, True)
        outside = self.dir/"outside.csv"
        shutil.move(self.folder/"rna.csv", outside)
        (self.folder/"rna.csv").symlink_to(outside)
        with self.assertRaisesRegex(ValueError, "symlink"):
            vi.check_donor_view(self.run_dir, good["path"])
        self.assertEqual(self.validate(self.doc())["status"], "BLOCK")

    def test_isotype_leak(self):
        for path in (self.run_dir/O/"adt_normalized.csv", self.folder/"adt.csv"):
            path.write_text(path.read_text().replace("CD11", "IgG1"))
        d = read(self.folder/"adt.view.json")
        names = pd.read_csv(self.folder/"adt.csv").feature_id.tolist()
        self.descriptor("adt", feature_axis_sha256=vi.axis_sha256(names, "feature IDs"))
        self.assertEqual(len(names), d["n_features"])
        self.review_again()
        self.blocks(self.doc(), "isotype controls in the normalized ADT table")

    def test_registry_relabel(self):
        path = self.run_dir/vi.REGISTRY_REL
        save(path, dict(read(path), unit_level="donor"))
        self.review_again()
        self.assertIn("contradictory parent identity", self.validated_errors())

    def test_n_cells_and_nonfinite(self):
        original = (self.folder/"donors.csv").read_text()
        self.edit("donors.csv", lambda s: s.rstrip("\n")[:-1] + "0\n" if s.rstrip("\n")[-1] != "0" else s[:-2]+"1\n")
        self.review_again()
        self.assertIn("n_cells for donor", self.validated_errors())
        (self.folder/"donors.csv").write_text(original)
        rows = (self.folder/"rna.csv").read_text().split("\n")
        rows[1] = rows[1].rsplit(",", 1)[0] + ",inf"
        (self.folder/"rna.csv").write_text("\n".join(rows))
        self.review_again()
        self.assertIn("Nonfinite", self.validated_errors())

    def test_mixed_cell_types(self):
        other = next(v for v in pick(deepcopy(BUILT["base"][1]), CITE_TYPES[0]) if v["donor_view"]["assay"] == "adt")
        other["run_dir"] = str(self.run_dir)
        errors = str(self.validate(self.doc([self.rna, other]))["errors"])
        self.assertIn("Duplicate parent", errors)
        self.assertIn("uses one cell type", errors)

    def test_pair_exception_is_narrow(self):
        twin = dict(deepcopy(self.rna), assay_id="third.rna")
        self.assertIn("Duplicate parent", str(self.validate(self.doc([self.rna, self.adt, twin]))["errors"]))
        for regime in ("A", "C", "B3"):
            doc = dict(self.doc(), regime=regime)
            self.assertIn("is not one of ['B1', 'B2']", str(vi.schema_errors(doc)))
        # Called directly, the rule holds without the schema.
        doc = self.doc()
        records = vi.verify_upstream(doc, ROOT, True)[1]
        self.assertEqual(vi.duplicate_parent_errors(doc, ROOT, records), [])
        self.assertTrue(vi.duplicate_parent_errors(dict(doc, regime="C"), ROOT, records))
        for key in ("group_id", "cell_type", "donor_axis_sha256", "membership_sha256"):
            changed = deepcopy(records)
            changed[1]["donor_view"][key] = "other"
            self.assertTrue(vi.duplicate_parent_errors(doc, ROOT, changed), key)
        same = deepcopy(doc)
        same["upstream_runs"][1]["assay_id"] = same["upstream_runs"][0]["assay_id"]
        self.assertTrue(vi.duplicate_parent_errors(same, ROOT, records))

    # Codex review of Commit 1. Each attack refreshes every hash and repeats Gate A.
    def raw_counts_entry(self):
        rel = "04_results/pb_000/counts.csv"
        entry = {k: v for k, v in self.rna.items() if k not in ("donor_view", "primary_table_format")}
        return dict(entry, modality="bulk_rnaseq", primary_table=rel, primary_table_sha256=vi.sha256(self.run_dir/rel))

    def test_registry_relabeled_as_bulk(self):
        path = self.run_dir/vi.REGISTRY_REL
        save(path, dict(read(path), modality="bulk_rnaseq", unit_level="donor"))
        self.review_again()
        doc = dict(self.doc([self.raw_counts_entry()]), schema_version="1.0")
        self.blocked_everywhere(doc, "contradictory parent identity")

    def test_every_identity_record_counts(self):
        """With registry, design and plan all relabeled, the single-cell configuration alone still contradicts them."""
        design, plan = self.run_dir/"01_download/design_gate.json", self.run_dir/"execution_plan.json"
        path = self.run_dir/vi.REGISTRY_REL
        save(path, dict(read(path), modality="bulk_rnaseq", unit_level="donor"))
        save(design, {k: v for k, v in dict(read(design), modality="bulk_rnaseq", unit_level="donor").items()
                      if k != "cell_count"})
        save(plan, dict(read(plan), modality="bulk_rnaseq", runner="scripts/run_geo.py"))
        with self.assertRaisesRegex(ValueError, "sc_config.json.* establish a single-cell run"):
            runner.diagnostic_views(dict(self.doc([self.raw_counts_entry()]), schema_version="1.0"), True)

    def promote(self, run, entries):
        """A live PASS record over the same evidence, as if live reviewers had approved it."""
        path = run/V/"critic_gate_stage2_r1.json"
        gate = read(path)
        for reviewer in gate["reviewers"].values():
            reviewer["adapter"] = "live"
        manifest = run/V/"evidence_manifest_stage2_r1.json"
        if not vi.fixture_errors(run, False):
            from run_critic import build_frozen_bundle
            if run == self.run_dir:
                rebind_model(run)
            gate["numeric_integrity"] = freeze_numeric(run, [], False)
            with tempfile.TemporaryDirectory() as tmp:
                bundle = build_frozen_bundle(ROOT, run.resolve(), "stage2", 1, Path(tmp))
            save(manifest, bundle)
            gate["bundle_sha256"] = bundle["bundle_sha256"]
            for entry in entries:
                entry["stage2_bundle_sha256"] = gate["bundle_sha256"]
        save(path, dict(gate, gate_status="PASS", fixture=False))
        self.assertTrue(all(e["stage2_bundle_sha256"] == gate["bundle_sha256"] for e in entries))

    def live_parents(self, config, plan):
        for rel, flag in ((vi.CONFIG_REL, config), ("execution_plan.json", plan)):
            save(self.run_dir/rel, dict(read(self.run_dir/rel), fixture=flag))
        self.promote(self.run_dir, self.views)
        source = Path(self.bulk["run_dir"])
        run = Path(tempfile.mkdtemp(dir=self.dir))/"Protein"
        shutil.copytree(source, run)
        if (source/"numeric_plan_lock.json").exists():
            import data_forensics as df
            shutil.copytree(df.anchor(source),df.anchor(run),dirs_exist_ok=True)
        self.bulk = dict(self.bulk, run_dir=str(run))
        self.promote(run, [self.bulk])

    def test_live_parents_pass(self):
        """Control: with both flags false and live PASS records the same study is accepted."""
        self.live_parents(False, False)
        report = self.validate(self.doc(), fixture=False)
        self.assertEqual(report["status"], "PASS", report["errors"])

    def test_live_pass_of_a_fixture_run(self):
        self.live_parents(True, True)
        self.blocked_everywhere(self.doc(), "mark this parent as a fixture", fixture=False)

    def test_contradictory_fixture_flags(self):
        for config, plan in ((True, False), (False, True)):
            with self.subTest(config=config, plan=plan):
                self.live_parents(config, plan)
                self.blocked_everywhere(self.doc(), "contradictory fixture flags", fixture=False)
                self.blocked_everywhere(self.doc(), "contradictory fixture flags", fixture=True)

    def test_live_pass_of_a_bulk_fixture_run(self):
        self.live_parents(False, False)
        save(Path(self.bulk["run_dir"])/"execution_plan.json", {"fixture": True})
        self.blocked_everywhere(self.doc(), "marks this run as a fixture", fixture=False)

    def test_emptied_isotype_configuration(self):
        for path in (self.run_dir/O/"adt_normalized.csv", self.folder/"adt.csv"):
            path.write_text(path.read_text().replace("CD11", "IgG1"))
        config = self.run_dir/vi.CONFIG_REL
        save(config, dict(read(config), isotypes=[]))
        names = pd.read_csv(self.folder/"adt.csv").feature_id.tolist()
        self.assertIn("IgG1", names)
        self.descriptor("adt", feature_axis_sha256=vi.axis_sha256(names, "feature IDs"), excluded_controls=[])
        self.review_again()
        self.assertEqual(read(self.run_dir/"02_qc_and_prep/qc_empirical.json")["isotypes"], ["IgG1"])
        self.blocked_everywhere(self.doc(), "empirical QC .*IgG1.* differ from the configuration")

    def test_audit_never_reads_cells_as_a_table(self):
        counts = self.raw_counts_entry()
        rel = "02_qc_and_prep/filtered.h5mu"
        container = {k: v for k, v in self.rna.items() if k not in ("donor_view", "primary_table_format")}
        container.update(primary_table=rel, primary_table_sha256=vi.sha256(self.run_dir/rel))
        for entry in (counts, dict(counts, modality="citeseq"), container):
            for version in ("1.0", "1.1"):
                with self.subTest(modality=entry["modality"], table=entry["primary_table"], version=version):
                    code, detail = self.audit(self.integration(dict(self.doc([entry]), schema_version=version)))
                    self.assertEqual(code, 1)
                    self.assertRegex(detail, "donor_view|'1.1' was expected|recorded 'citeseq'")

    def test_cell_weights_never_join_donor_views(self):
        weights, run = self.run_dir/O/"wnn_weights.csv", self.integration(self.doc())
        self.assertEqual(self.audit(run)[0], 0)
        explicit = self.audit(None, "--integration-dir", run, "--fixture", "--wnn-weights", weights)
        paths = self.audit(None, "--view", f"rna={self.folder/'rna.csv'}", "--view", f"adt={self.folder/'adt.csv'}",
                           "--metadata", self.folder/"donors.csv", "--wnn-weights", weights)
        shutil.copyfile(weights, run/O/"wnn_weights.csv")
        for code, detail in (explicit, paths, self.audit(run)):
            self.assertEqual(code, 1)
            self.assertIn("Cell-level WNN weights", detail)
        other = Path(tempfile.mkdtemp(dir=self.dir))/"Protein"
        shutil.copytree(self.bulk["run_dir"], other)
        shutil.copyfile(weights, other/O/"wnn_weights.csv")
        self.bulk = dict(self.bulk, run_dir=str(other))
        with self.assertRaisesRegex(ValueError, "Cell-level WNN weights"):
            runner.diagnostic_views(self.doc(), True)

    def test_duplicate_bulk_parent(self):
        twin = dict(relative(self.bulk), assay_id="Twin")
        for other in (twin, dict(self.bulk, assay_id="Twin")):
            doc = manifest("B2", [self.bulk, other])
            doc["donor_overlap_audit"].update(pairing="matched", n_shared_units=8)
            self.assertIn("Duplicate parent Protein", str(self.validate(doc)["errors"]))

    def test_wrong_shared_units(self):
        doc = self.doc()
        doc["donor_overlap_audit"]["shared_units"] = CITE_DONORS[::-1]
        self.assertEqual(self.validate(doc)["status"], "PASS")
        doc["donor_overlap_audit"]["shared_units"] = [*CITE_DONORS[:-1], "009"]
        self.assertIn("shared_units", str(self.validate(doc)["errors"]))

    def bulk_with(self, change):
        """A bulk parent whose donor table differs, approved by its own mock Gate A."""
        root = self.dir/"bulk"
        root.mkdir()
        self.bulk = parent(root, "Protein", change, 40, 5, shuffle=True)

    def test_conflicting_condition_and_repeated_units(self):
        self.bulk_with([CITE_DONORS[i] for i in (1, 0, 3, 2, 5, 4, 7, 6)])     # every donor changes arm
        self.assertIn("conflicting conditions", self.validated_errors())

    def test_repeated_units(self):
        self.bulk_with([*CITE_DONORS, CITE_DONORS[0], CITE_DONORS[1]])
        self.assertIn("repeated biological units", self.validated_errors())

    def test_declared_overlap(self):
        doc = self.doc()
        doc["donor_overlap_audit"]["n_shared_units"] = 7
        self.assertEqual(self.validate(doc)["status"], "BLOCK")


@unittest.skipUnless(engines(), "R engines are not installed")
class EndToEnd(Case):
    """Real model.R exports and real fits. The planted signal is recovered from three views of two studies."""
    def fit(self, regime, components):
        source, parents, bulk = build("real", real_r=True)
        views = pick(parents)
        views[1] = relative(views[1])
        self.assertNotIn("IgG1", (source/O/"adt_normalized.csv").read_text())
        run = self.dir/regime
        doc = matched_manifest(regime, views, bulk)
        self.phase("prepare", run, doc)
        audit = read(run/H/runner.AUDIT)
        self.assertEqual((audit["matched_donors"], audit["wnn"]), (CITE_DONORS, {}))
        save(run/H/runner.DECISION, dict(decision(regime, audit["caveats"]), components=components))
        self.phase("approve-plan", run)
        self.phase("model", run)
        scores = pd.read_csv(run/O/"factor_scores.csv", dtype={"donor": str})
        truth = pd.Series(np.arange(8) % 2 + np.sin(np.arange(8)*.37), index=CITE_DONORS)
        self.assertEqual(scores.view.nunique(), 3)
        for view, part in scores.groupby("view"):
            wide = part.pivot(index="donor", columns="factor", values="score").loc[CITE_DONORS]
            self.assertEqual(wide.shape, (8, components))
            self.assertGreater(max(abs(np.corrcoef(truth, wide[k])[0, 1]) for k in wide), .8, view)
        mock(run, "stage3")
        frozen = {f["path"]: f["sha256"] for f in read(run/V/"evidence_manifest_stage3_r1.json")["files"]}
        for e in doc["upstream_runs"][:2]:
            for rel in (e["primary_table"], e["donor_view"]["path"], str(Path(e["donor_view"]["path"]).parent/"donors.csv")):
                self.assertEqual(frozen[f"upstream/{e['assay_id']}/{rel}"], vi.sha256(source/rel))
        self.phase("handoff", run)
        self.assertIn("3 views from 2 parent studies", (run/V/"integration_schematic.html").read_text())
        index = read(run/"final_handoff/HANDOFF.json")
        self.assertEqual((index["status"], index["gate_b"]), ("FIXTURE_ONLY", "TEST_PASS"))
        figures = read(run/"final_handoff/figures/figure_manifest.json")
        self.assertEqual({f["n_independent_donors"] for f in figures["figures"]}, {8})

    def test_b1(self):
        self.fit("B1", 2)

    def test_b2(self):
        self.fit("B2", 1)


if __name__ == "__main__":
    unittest.main()
