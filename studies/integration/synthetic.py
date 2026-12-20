"""Offline, disposable Stage 3 fixtures. Mock approvals never authorize live science."""
from copy import deepcopy
from datetime import datetime, timezone
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))
import validate_integration as vi
from validate_design import validate

# Declared when R is absent, so manifests stay valid for the Python-only checks. Live runs compare the real version.
CHECKED_ENGINES = {"metafor": "4.8.0", "MOFA2": "1.12.1", "mixOmics": "6.26.0"}
H, O, V = "02_harmonization", "04_results", "05_review"
EST = dict(target_population="synthetic adult donors", numerator_population="treated simulated samples",
           denominator_population="control simulated samples", feature_id_type="simulation ID",
           effect_scale="log2 fold change")


def save(path, obj):
    path.write_text(json.dumps(obj, indent=2, allow_nan=False)+"\n")


def read(path):
    return json.loads(path.read_text())


def mock(run, stage, number=1):
    proc = subprocess.run([sys.executable, "-B", "scripts/run_critic.py", "--stage", stage, "--run-dir", run,
                           "--round", str(number), "--fixture", "--gemini-adapter", "mock", "--codex-adapter", "mock"],
                          cwd=ROOT, capture_output=True, text=True)
    if proc.returncode:
        raise AssertionError(proc.stderr or proc.stdout)
    record = read(run/V/f"critic_gate_{stage}_r{number}.json")
    assert record["gate_status"] == "TEST_PASS"
    return record


def parent(root, name, donors, n_features, seed, *, approved=True, shuffle=False):
    run = root/name
    d, q, out, rev = [run/k for k in ("01_download", "02_qc_and_prep", O, V)]
    for p in (d, q, out, rev):
        p.mkdir(parents=True)
    n = len(donors)
    group = np.arange(n) % 2
    ids = [f"{name}_{i}" for i in range(n)]
    pd.DataFrame(dict(sample_id=ids, donor=donors, condition=np.where(group, "treated", "control"),
                      batch=np.where((np.arange(n)//2)%2, "X", "Y"))).to_csv(d/"samples.csv", index=False)
    rng = np.random.default_rng(seed)
    x = rng.normal(size=(n_features, n))
    x[:n_features//2] += 2.5 * np.outer((-1.)**np.arange(n_features//2), group + np.sin(np.arange(n)*.37))
    x *= (4 if name == "RNA" else 1)
    if name == "CITE":
        x[:,0] += 100
        (out/"wnn_weights.csv").write_text("cell_id,RNA.weight,ADT.weight\nc1,0.99,0.01\nc2,0.98,0.02\n")
    matrix = q/"view.csv"
    table = pd.DataFrame(x, columns=ids, index=[f"{name}_f{i}" for i in range(n_features)])
    if shuffle:                               # matrix column order unrelated to the donor order of samples.csv
        table = table.iloc[:, rng.permutation(n)]
        assert list(table) != ids
    table.to_csv(matrix, index_label="feature_id")
    thresholds = q/"qc_thresholds.json"
    save(thresholds, {"min_count": 1})
    code, design = validate(matrix, d/"samples.csv", "sample_id", "condition", "batch",
                            numerator="treated", denominator="control", unit_col="donor",
                            modality="proteomics" if name == "Protein" else "bulk_rnaseq")
    assert not code, design
    design["inputs"] = {"metadata": {"path": "samples.csv", "sha256": vi.sha256(d/"samples.csv")},
                        "counts": {"path": "../02_qc_and_prep/view.csv", "sha256": vi.sha256(matrix)}}
    save(d/"design_gate.json", design)
    code, thresh = validate(None, None, "sample_id", "condition", None, thresholds)
    assert not code
    thresh["inputs"] = {"thresholds": {"path": thresholds.name, "sha256": vi.sha256(thresholds)}}
    save(q/"threshold_gate.json", thresh)
    features = ["cook", "withheld", "bad_se"] + [f"G{i:02}" for i in range(25)]
    p = np.linspace(.1,.3,len(features))
    if name == "A1":
        p[1] = np.nan
    se = rng.uniform(.12, .28, len(p))
    se[2] = 0
    pd.DataFrame(dict(feature_id=features, log2FoldChange=np.linspace(-1,1,len(p))+rng.normal(0,.15,len(p)),
                      lfcSE=se, pvalue=p, padj=np.where(np.isnan(p),np.nan,1.))).to_csv(out/"differential_expression.csv", index=False)
    pd.DataFrame(dict(feature_id=features, eligibility_reason=["cooks_outlier" if name=="A1" else "eligible"]
                      + ["eligible"]*(len(p)-1))).to_csv(out/"fdr_audit.csv", index=False)
    (rev/"stage2_proposal.md").write_text("# Synthetic donor effects\n")
    addendum = run/vi.ADDENDUM_REL
    addendum.parent.mkdir(parents=True, exist_ok=True)
    save(addendum, {"addendum_version": 2, "bindings": [
        {"contrast": "treated_vs_control", "numerator": "treated", "denominator": "control", "role": "primary",
         "table": "04_results/differential_expression.csv", "sha256": vi.sha256(out/"differential_expression.csv")}]})
    bundle = mock(run, "stage2")["bundle_sha256"] if approved else "0"*64
    return dict(run_dir=str(run), modality="proteomics" if name=="Protein" else "bulk_rnaseq", assay_id=name,
                stage2_gate_file="05_review/critic_gate_stage2_r1.json", stage2_bundle_sha256=bundle,
                contrast_numerator="treated", contrast_denominator="control", unit_column="donor")


def manifest(regime, parents):
    paired = regime in ("B1","B2")
    engine = {"A":"metafor", "B1":"MOFA2", "B2":"mixOmics", "C":"none"}[regime]
    entries = deepcopy(parents)
    for entry in entries:
        entry["primary_table"] = "02_qc_and_prep/view.csv" if paired else "04_results/differential_expression.csv"
        entry["primary_table_sha256"] = vi.sha256(Path(entry["run_dir"])/entry["primary_table"])
        if regime == "A":
            entry["estimand"] = dict(EST)
            entry["contrast_binding"] = {"path": vi.ADDENDUM_REL,
                                         "sha256": vi.sha256(Path(entry["run_dir"])/vi.ADDENDUM_REL)}
            if entry["assay_id"] == "A1":
                entry["row_eligibility"] = {"exclude_influence_flagged": True}
    doc = dict(schema_version="1.0", regime=regime, integration_id="synthetic_"+regime, engine=engine,
               engine_version=vi.engine_version(engine) or CHECKED_ENGINES[engine], question="Do the synthetic views agree across cohorts?",
               ncbi_taxon_id=9606, container="MultiAssayExperiment" if paired else "none", upstream_runs=entries,
               donor_overlap_audit=dict(pairing="partial" if paired else "independent" if regime=="A" else "unpaired",
                                        n_shared_units=24 if paired else 0, cross_layer_donor_correlation=False))
    if regime=="A":
        doc["estimand"] = dict(EST)
    return doc


def decision(regime, codes=()):
    paired = regime in ("B1","B2")
    return dict(regime=regime, timestamp_utc=datetime.now(timezone.utc).isoformat(),
                reason="Synthetic audit reviewed. Restrict inference to eligible rows or matched donors and balance variance.",
                view_scaling="equal_variance" if paired else "none",
                feature_selection="all_variable" if paired else "eligible_intersection",
                acknowledged_caveats=sorted(set(codes)))


CITE_DONORS = [f"{i:03d}" for i in range(1, 9)]        # leading zeros must survive every step
CITE_TYPES = ("B cell", "CD4+ T / memory")             # labels that could never be used as a path


def r_stand_in(run, cfg, groups, rna, prot):
    """Outputs of model.R without R: CLR ADT (controls dropped), WNN weights and a t-test in place of edgeR."""
    from scipy.stats import false_discovery_control, ttest_ind
    out = run/O
    for tag, _, counts, meta, df in groups:
        y = np.log2(1 + 1e6 * counts.div(counts.sum(axis=1), axis=0))
        hit = (meta.condition == cfg["contrast"]["numerator"]).to_numpy()
        p = np.nan_to_num(ttest_ind(y[hit], y[~hit]).pvalue, nan=1.)
        pd.DataFrame(dict(feature_id=y.columns, log2FoldChange=(y[hit].mean()-y[~hit].mean()).to_numpy(), pvalue=p,
                          padj=false_discovery_control(p), residual_df=df)).to_csv(out/tag/"edgeR.csv", index=False)
    z = np.log1p(prot.to_df())
    z = z.sub(z.mean(axis=1), axis=0).drop(columns=cfg["isotypes"])
    z.to_csv(out/"adt_normalized.csv", index_label="cell_id")
    pd.DataFrame({"cell_id": rna.obs_names, "RNA.weight": .99, "ADT.weight": .01}).to_csv(out/"wnn_weights.csv", index=False)
    for name in ("R_log.txt", "R_session.txt"):
        (out/name).write_text("Python stand-in for model.R. Fixture only.\n")
    return []


def cite_parent(root, name="CITESEQ", missing=(), real_r=False):
    """A matched CITE-seq study taken through the real run_sc.py phases to a mock Gate A and a fixture handoff.

    Eight donors, four per condition, two cell types and one isotype control, with a donor signal shared by RNA, ADT
    and the bulk parent(). missing lists (donor, cell type) pairs without any cells. Returns the run and its
    HANDOFF integration_parents."""
    from types import SimpleNamespace
    from unittest import mock as patching
    import anndata as ad
    import mudata as md
    import run_sc
    n, per = len(CITE_DONORS), 16
    cells = pd.DataFrame([(d, k) for d in range(n) for k in range(2) for _ in range(per)
                          if (CITE_DONORS[d], CITE_TYPES[k]) not in missing], columns=["d", "k"])
    signal = np.arange(n) % 2 + np.sin(np.arange(n)*.37)
    rng = np.random.default_rng(81)
    obs = pd.DataFrame({"donor": [CITE_DONORS[d] for d in cells.d], "cell_type": [CITE_TYPES[k] for k in cells.k],
                        "condition": np.where(cells.d % 2, "treated", "control")},
                       index=[f"cell{i:04d}" for i in range(len(cells))])
    sign = np.where(np.arange(120) < 40, (-1.)**np.arange(120), 0)
    rna = ad.AnnData(rng.poisson(6*np.exp(.8*np.outer(signal[cells.d], sign))).astype(np.int64), obs=obs,
                     var=pd.DataFrame(index=[f"G{i:03d}" for i in range(119)]+["MT-X"]))
    sign = np.where(np.arange(13) < 8, (-1.)**np.arange(13), 0)
    prot = ad.AnnData(rng.poisson(30*np.exp(.5*np.outer(signal[cells.d], sign))).astype(np.int64),
                      obs=pd.DataFrame(index=obs.index),
                      var=pd.DataFrame(index=[f"CD{i}" for i in range(12)]+["IgG1"]))
    source, config, run = root/f"{name}.h5mu", root/f"{name}.config.json", root/name
    md.MuData({"rna": rna, "ADT": prot}).write_h5mu(source)
    save(config, dict(accession=name, modality="citeseq", ncbi_taxon_id=9606, fixture=True, isotypes=["IgG1"],
                      filter=dict(min_counts=10,min_genes=5,max_pct_mt=50,max_doublet_score=1,
                                  min_cells_per_gene=1,min_cells_per_donor=5,min_adt_counts=1),
                      question="Do the simulated RNA, surface protein and bulk protein views share a donor signal?",
                      contrast={"numerator": "treated", "denominator": "control"}))
    run.mkdir()
    run_sc.prepare(run, SimpleNamespace(source=source, config=config, background=None))
    empirical = run/"02_qc_and_prep/qc_empirical.json"
    save(run/"02_qc_and_prep/qc_decision.json", dict(
        timestamp_utc=datetime.now(timezone.utc).isoformat(), empirical_sha256=vi.sha256(empirical),
        reason="Simulated cells have no planted quality defects, so every scored cell is retained.",
        filter=dict(min_counts=10, min_genes=5, max_pct_mt=50, max_doublet_score=1, min_cells_per_gene=1,
                    min_cells_per_donor=5, min_adt_counts=1)))
    run_sc.approve(run)
    with patching.patch.object(run_sc, "run_r", run_sc.run_r if real_r else r_stand_in):
        run_sc.model(run)
    mock(run, "stage2")
    run_sc.handoff(run, fixture=True)
    return run, read(run/"final_handoff/HANDOFF.json")["integration_parents"]


def matched_manifest(regime, views, bulk, shared=8):
    """Schema 1.1: donor views of one CITE-seq run plus one bulk parent."""
    doc = manifest(regime, [bulk])
    doc.update(schema_version="1.1", upstream_runs=deepcopy(views)+doc["upstream_runs"],
               question="Do the simulated RNA, surface protein and bulk protein views share a donor signal?",
               donor_overlap_audit=dict(pairing="matched" if shared == 8 else "partial", n_shared_units=shared,
                                        cross_layer_donor_correlation=False))
    return doc


class Guardrails(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        cls.root = Path(cls.tmp.name)
        cls.parents = [parent(cls.root, f"A{i}", [f"{i}d{j}" for j in range(12)], 20, i) for i in (1,2)]
        cls.bad = parent(cls.root, "no_gate", [f"nd{j}" for j in range(12)], 20, 3, approved=False)

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def reject(self, doc, pattern):
        import run_integration as runner
        run = self.root/self._testMethodName
        (run/O).mkdir(parents=True)
        save(run/vi.MANIFEST_REL, doc)
        with self.assertRaisesRegex(ValueError, pattern):
            runner.validate_manifest(run, True)

    def test_unapproved_parent(self):
        self.reject(manifest("A", [self.parents[0],self.bad]), "approval does not verify")

    def test_estimand(self):
        doc = manifest("A", self.parents)
        doc["upstream_runs"][0]["estimand"]["target_population"] = "different population"
        self.reject(doc, "estimand differs")

    def test_missing_eligibility(self):
        doc = manifest("A", self.parents)
        del doc["upstream_runs"][0]["row_eligibility"]
        self.reject(doc, "exclude_influence_flagged")

    def test_false_donor_map(self):
        doc = manifest("A", self.parents)
        doc["upstream_runs"][0]["unit_column"] = "condition"
        self.reject(doc, "biological unit")

    def test_late_wnn_evidence(self):
        doc = manifest("A", self.parents)
        base = self.root/"A2"
        path = base/O/"wnn_weights.csv"
        path.write_text("cell_id,RNA_weight,ADT_weight\nc1,0.999,0.001\n")
        try:
            self.reject(doc, "outside Gate A")
        finally:
            path.unlink()

    def test_cooks_and_withheld(self):
        import run_integration as runner
        tab, _ = runner.effects(manifest("A",self.parents)["upstream_runs"][0])
        self.assertNotIn("cook", tab.index)
        self.assertNotIn("withheld", tab.index)
        self.assertNotIn("bad_se", tab.index)

    def test_leverage_and_collapse(self):
        import run_integration as runner
        entry = parent(self.root,"CITE",[f"cd{j}" for j in range(12)],20,9)
        result = runner.diagnostics(manifest("C",[self.parents[1],entry]))
        self.assertTrue({"DONOR_LEVERAGE","WNN_COLLAPSE"} <= {x["code"] for x in result["findings"]})

    def test_unsafe_scaling(self):
        import run_integration as runner
        plan = decision("B2", ["VARIANCE_DOMINANCE"])
        plan["view_scaling"] = "none"
        with self.assertRaisesRegex(ValueError, "equal_variance"):
            runner.check_plan(plan, "B2", ["VARIANCE_DOMINANCE"])

    def test_unacknowledged_dominance(self):
        import run_integration as runner
        with self.assertRaisesRegex(ValueError, "VARIANCE_DOMINANCE"):
            runner.check_plan(decision("B2"), "B2", ["VARIANCE_DOMINANCE"])


    def test_scout_rejects_overlap(self):
        import run_integration as runner
        target = dict(accession="source", species="mouse", tissue="blood", sort_gate="CD4", assay="RNA",
                      donors=["D1","D2"])
        clean = dict(target, accession="new", donors=["D3","D4"], sample_size=40, batch_aliased=False)
        cases = [dict(clean, accession="alias", batch_aliased=True), dict(clean, accession="repeat", donors=["D1"]),
                 dict(clean, accession="source"), clean]
        ranked = runner.scout(target, cases)
        self.assertEqual(ranked[0]["accession"], "new")
        self.assertEqual(ranked[0]["status"], "CANDIDATE")
        self.assertTrue(all(r["status"]=="EXCLUDE" for r in ranked[1:]))


def exercise(root):
    import run_integration as runner
    from types import SimpleNamespace
    suite = unittest.defaultTestLoader.loadTestsFromTestCase(Guardrails)
    if not unittest.TextTestRunner(verbosity=2).run(suite).wasSuccessful():
        raise AssertionError("Guardrail regression")
    env = runner.capabilities()
    print(json.dumps(env),flush=True)
    independent = [parent(root, f"A{i}", [f"{i}d{j}" for j in range(12)], 20, i) for i in (1,2)]
    donors = [f"D{i:02}" for i in range(24)]
    paired = [parent(root,"RNA", donors+["X","Y"], 600, 4),parent(root,"Protein", donors, 40, 5)]
    for regime in ("A","C","B2","B1"):
        if regime=="B1" and not env["backend"]["ready"]:
            print("B1 backend unavailable",env["backend"])
            continue
        run = root/regime
        match = regime in ("B1","B2")
        doc = manifest(regime, paired if match else independent)
        manifest_path = root/f"{regime}.json"
        save(manifest_path,doc)

        def invoke(name):
            runner.phase(SimpleNamespace(command=name, run_dir=run, fixture=True, manifest=manifest_path))

        def reject(name, reason):
            try:
                invoke(name)
            except ValueError as exc:
                if reason not in str(exc):
                    raise
            else:
                raise AssertionError(f"Expected {reason}")

        invoke("prepare")
        audit = read(run/H/runner.AUDIT)
        plan = decision(regime, audit["caveats"])
        save(run/H/runner.DECISION, dict(plan, timestamp_utc="2000-01-01T00:00:00Z"))
        reject("approve-plan","predates audit")
        if match:
            assert {"VARIANCE_DOMINANCE","FEATURE_DOMINANCE"} <= set(audit["caveats"])
            save(run/H/runner.DECISION, dict(plan,view_scaling="none"))
            reject("approve-plan","equal_variance")
        save(run/H/runner.DECISION,plan)
        invoke("approve-plan")
        lock = read(run/H/runner.LOCK)
        if match:
            assert all(abs(v["scaled_variance"]-1)<1e-8 for v in lock["counts"].values())
            assert lock["common"]==24 and lock["counts"]["RNA"]["unmatched"]==2
        # A failed attempt blocks its run for good, so tamper with a separate approved run.
        clean, run = run, root/f"{regime}-tampered"
        invoke("prepare")
        save(run/H/runner.DECISION,decision(regime, audit["caveats"]))
        invoke("approve-plan")
        item = run/H/"model_inputs"/("matched.rds" if match else "effects.csv")
        original = item.read_bytes()
        item.write_bytes(original+b"\n")
        reject("model","Changed evidence" if match else "locked input changed")
        item.write_bytes(original)
        reject("model","SANITY_FAIL")
        run = clean
        invoke("model")
        metrics = read(run/O/"analysis_summary.json")
        if regime=="A":
            from scipy.stats import t
            df = pd.read_csv(run/O/"meta_results.csv")
            assert set(df.feature_id)=={f"G{i:02}" for i in range(25)} and (df.n_studies==2).all()
            np.testing.assert_allclose(df.pvalue, 2*t.sf(abs(df.log2FoldChange/df.lfcSE),1), rtol=1e-10)
            assert "1 df" in (run/V/"gate_b_proposal.md").read_text()
            assert len(pd.read_csv(run/O/"leave_one_out.csv")) == 50
        elif regime=="C":
            assert metrics["scope"]=="NO_STATISTICAL_POOLING" and not (run/O/"meta_results.csv").exists()
            assert metrics["pairs"][0]["spearman_r"]>.8
        else:
            scores = pd.read_csv(run/O/"factor_scores.csv")
            truth = np.arange(24)%2 + np.sin(np.arange(24)*.37)
            for view in ("RNA","Protein"):
                wide = scores.loc[scores.view == view].pivot(index="donor",columns="factor",values="score")
                assert max(abs(np.corrcoef(truth,wide[k])[0,1]) for k in wide)>.8
                assert .15 < metrics["joint_R2"][view] <= 1
        reject("handoff","No gate record")
        assert not (run/"final_handoff").exists()
        mock(run,"stage3")
        path = run/O/"model_attrition.json"
        original = path.read_bytes()
        path.write_bytes(original+b" ")
        reject("handoff","Reviewed evidence changed")
        path.write_bytes(original)
        stray = run/O/"unreviewed.csv"
        stray.write_text("outside Gate B\n")
        reject("handoff","Reviewed evidence changed")
        assert not (run/"final_handoff").exists()
        stray.unlink()
        invoke("handoff")
        dest = run/"final_handoff"
        assert not (dest/"unreviewed.csv").exists()
        text = subprocess.check_output(["pdftotext",dest/"Integration_Report.pdf","-"],text=True)
        pages = text.strip().split("\f")
        assert "TEST_PASS" in text and len(pages) == 3
        assert "Cohort and assay review" in pages[0] and "Review record" in pages[1]
        assert "Null, Excluded & Discordant" in pages[2]
        assert "<svg" in (run/V/"integration_schematic.html").read_text()
        index = read(dest/"HANDOFF.json")
        assert index["status"] == "FIXTURE_ONLY" and index["gate_b"] == "TEST_PASS" and not (dest/"review.json").exists()
        package = index["package"]
        declared = {r["report_id"] for r in package["reports"]} | {r["report_id"] for r in package["unrendered_reports"]}
        assert declared == {"integration_report", "integration_schematic"}, declared
        assert read(run/".preflight/gate_b.json")["status"]=="PASS"
        print(regime,"PASS",metrics,flush=True)


if __name__ == "__main__":
    unittest.main()
