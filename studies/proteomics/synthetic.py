"""Deterministic local fixture generator and integration tests. No network or live review."""
from datetime import datetime, timezone
import subprocess
import sys

import numpy as np
import pandas as pd
from jsonschema import validate as validate_schema

from run_proteomics import (D, Q, OUT, REV, DE, MODEL, ROOT, critic, digest, event,
                            ingest, load, read_de, require, samples, save, select_claims)
from validate_integration import verify_upstream


def generate(folder, fmt, peptides, *, dropout=True):
    folder.mkdir()
    cfg = {"accession": "synthetic-" + fmt, "format": fmt, "fixture": True, "ncbi_taxon_id": 9606,
           "question": "Can the pipeline recover simulated protein abundance shifts?",
           "contrast": {"numerator": "treated", "denominator": "control"}}
    cfg["filter"] = {"min_completeness":.66,"min_per_group":2}
    save(folder / "config.json", cfg)
    runs = [f"S{i}" for i in range(1, 7)]
    paired = fmt == "diann-report"
    meta = pd.DataFrame({"sample_id": runs, "condition": ["control"]*3 + ["treated"]*3,
                         "donor_id": list("ABCABC" if paired else "ABCDEF")})
    meta.to_csv(folder / "samples.csv", index=False)
    rng = np.random.default_rng(20261212)
    rows, wide = [], []
    for i in range(144):
        group = f"P{i:05}"
        if i in (140, 141):
            group = ("REV__" if i == 140 else "CON__") + group
        x = rng.uniform(14, 23) if i >= 16 else 21
        effect = 2 if i < 8 else -2 if i < 16 else 0
        abund = x + rng.normal(0, .22, 6) + np.array([0]*3 + [effect]*3)
        intensity = np.exp2(abund)
        # Always draw the same noise for the matched, uncensored counterfactual.
        mask = abund + rng.normal(0, 1, 6) < 15.5
        if dropout:
            intensity[mask] = 0
            if i == 17:
                intensity[0] = 0
        for j, run in enumerate(runs):
            for k, share in enumerate((.25, .35, .4)):
                row = {"Run": run, "Protein.Group": group, "Precursor.Id": f"pep_{i}_{k}_2",
                       "Q.Value": .012 if i == 142 else .01, "PG.Q.Value": .02 if i == 143 else .005,
                       "PG.MaxLFQ": intensity[j] or "", "Decoy": int(i == 140)}
                if peptides:
                    # Vary individual responses so median-log and total-intensity fits differ.
                    noise = np.random.default_rng(9000 + i*30 + j*3 + k).lognormal(0, .13)
                    row["Precursor.Quantity"] = intensity[j] * share * noise or ""
                rows.append(row)
        wide.append({"Protein IDs": group, "Reverse": "+" if i == 140 else "",
                     "Potential contaminant": "+" if i == 141 else "", "Q-value": .02 if i == 143 else .002,
                     "Precursor Q-value": .05 if i == 142 else .004,
                     **{"Intensity " + name: v for name, v in zip(runs, intensity)}})
    if paired:
        source = folder / "report.tsv"
        pd.DataFrame(rows).to_csv(source, sep="\t", index=False)
    else:
        source = folder / "proteinGroups.txt"
        pd.DataFrame(wide).to_csv(source, sep="\t", index=False)
    truth = pd.DataFrame({"feature_id": [f"P{i:05}" for i in range(140)],
                          "true_log2_shift": [2]*8 + [-2]*8 + [0]*124})
    truth.to_csv(folder / "truth.csv", index=False)
    return cfg, source


def reject(fn, reason):
    try:
        fn()
    except ValueError as exc:
        require(reason in str(exc), f"Unexpected rejection: {exc}")
        return
    raise AssertionError("Expected rejection: " + reason)


def wide_checks(folder, source, cfg):
    meta = samples(folder / "samples.csv", cfg)
    df = pd.read_csv(source, sep="\t").drop(columns=["Precursor Q-value"])
    dest = folder / "source.tsv"
    df.to_csv(dest, sep="\t", index=False)
    reject(lambda: ingest(folder, meta, cfg), "Missing precursor")
    receipt = {"source_sha256": digest(dest), "precursor_fdr": .02, "protein_group_fdr": .01,
               "filtered_before_aggregation": True, "provenance": "synthetic export"}
    save(folder / "prefilter.json", receipt)
    reject(lambda: ingest(folder, meta, cfg), "cutoffs")
    receipt["precursor_fdr"] = .01
    save(folder / "prefilter.json", receipt)
    require(len(ingest(folder, meta, cfg)[0]) == 141, "MaxQuant upstream cutoff replay failed")
    pg = df.iloc[:140].rename(columns=lambda c: c.removeprefix("Intensity ")).rename(
        columns={"Protein IDs": "Protein.Group"}).drop(columns=["Q-value", "Potential contaminant", "Reverse"])
    pg.to_csv(dest, sep="\t", index=False)
    cfg = dict(cfg, format="diann-matrix")
    reject(lambda: ingest(folder, meta, cfg), "exact export")
    save(folder / "prefilter.json", dict(receipt, source_sha256=digest(dest)))
    require(ingest(folder, meta, cfg)[0].shape == (140, 6), "DIA-NN pg_matrix replay failed")


def parquet_case(folder, cfg, source):
    """Interleaved pairs with a fixed injection sequence and one extra failed sample."""
    data = pd.read_csv(source, sep="\t")
    extra = data.loc[data.Run == "S1"].copy()
    extra["Run"] = "S7"
    # Simulate a distinct failed injection. All precursors of a protein share
    # its measured abundance. Drop whole groups, not one redundant copy each.
    group = pd.factorize(extra["Protein.Group"])[0]
    response = np.random.default_rng(20261213).lognormal(0, .3, group.max()+1)[group]
    for col in ("PG.MaxLFQ", "Precursor.Quantity"):
        if col in extra:
            extra[col] *= response
            extra.loc[group % 3 == 0, col] = np.nan
    data = pd.concat([data, extra], ignore_index=True)
    data["Decoy"] = data.Decoy.astype(bool)
    source = folder / "report.parquet"
    data.to_parquet(source, engine="pyarrow", index=False)
    meta = pd.read_csv(folder / "samples.csv")
    meta.loc[len(meta)] = ["S7", "control", "D"]
    meta["acquisition_order"] = [1, 3, 5, 2, 4, 6, 7]
    meta.to_csv(folder / "samples.csv", index=False)
    cfg["exclude_samples"] = {"S7": "Failed injection with incomplete signal in the synthetic QC audit."}
    cfg.pop("question")
    cfg.update(study_question="What differences were observed under the fixed injection sequence?",
               estimand_scope="descriptive_fixed_order", sha256=digest(source))
    save(folder / "config.json", cfg)
    return source


def verify_sensitivity(run, dec, de):
    method = "left_censored" if dec["imputation"] == "none" else "no_imputation"
    alt = read_de(run / OUT / f"{method}.csv").set_index("feature_id")
    check = load(run / OUT / "sensitivity_summary.json")[method]
    require(alt.index.equals(de.index), "MNAR feature sets differ")
    concordance = (np.sign(alt.log2FoldChange) == np.sign(de.log2FoldChange)).mean()
    hit, other = de.padj < .05, alt.padj < .05
    require(check["direction_concordance"] == concordance and check["gained"] == (~hit & other).sum()
            and check["lost"] == (hit & ~other).sum() and check["shared_bh_lt_005"] == (hit & other).sum(),
            "Incorrect MNAR sensitivity summary")
    require(not np.allclose(alt.log2FoldChange, de.log2FoldChange), "MNAR fit did not change missing intensities")


def exercise(base, peptides=False):
    cases = [("maxquant", False), ("diann-report", False), ("parquet", False)]
    if peptides:
        # Keep the original normalization stress cases separate from the calibrated runs.
        cases.extend([("maxquant", True), ("diann-report", True)])
    for kind, stress in cases:
        tag = kind + ("-stress" if stress else "")
        parquet = kind == "parquet"
        fmt = "diann-report" if parquet else kind
        folder, run = base / (tag + "-input"), base / tag
        cfg, source = generate(folder, fmt, peptides)
        if parquet:
            source = parquet_case(folder, cfg, source)
        if fmt == "maxquant":
            wide_checks(folder, source, cfg)

        def invoke(phase, *args, error=None):
            p = subprocess.run([sys.executable, "-B", ROOT / "scripts/run_proteomics.py", phase,
                                "--run-dir", run, *args], cwd=ROOT, text=True, capture_output=True)
            if error:
                require(p.returncode and error in p.stderr, f"Expected {error}: {p.stdout} {p.stderr}")
            else:
                require(p.returncode == 0, f"{phase} failed: {p.stdout} {p.stderr}")
                require("Warning:" not in p.stderr, f"Unexpected {phase} warning: {p.stderr}")

        invoke("prepare", "--config", folder / "config.json", "--source", source,
               "--samples", folder / "samples.csv")
        q = run / Q
        empirical = q / "qc_empirical.json"
        emp = load(empirical)
        require(emp["source_feature_count"] == 140 and emp["intensity_missingness_spearman"] < 0,
                "ID confidence or dropout audit failed")
        legacy_norm = "median" if fmt == "diann-report" else "quantile"
        dec = {"filter": {"min_completeness": .66, "min_per_group": 2},
               "normalization": legacy_norm if stress else "median_ratio",
               "imputation": "left_censored" if stress and fmt == "maxquant" else "none",
               "trend": False,  # Simulated log noise is independent of intensity in this fixture.
               "reason": f"Observed {emp['missing_entries']} missing values. Require two real measurements "
                         "per group to preserve replication while retaining partially detected proteins.",
               "empirical_sha256": digest(empirical), "timestamp_utc": "2000-01-01T00:00:00Z"}
        save(q / "qc_decision.json", dec)
        invoke("approve-qc", error="dated after")
        require(not (q / "qc_thresholds.json").exists(), "Premature thresholds")
        dec["timestamp_utc"] = datetime.now(timezone.utc).isoformat()
        if parquet:
            require(emp["acquisition_order"]["aliased"] and emp["sample_count"] == 7, "Missed intake order")
            for bad, reason in [({"S7": " "}, "written reason"), ({"ghost": "failed QC"}, "Unknown sample"),
                                ({"S1": "QC", "S2": "QC", "S7": "QC"}, "two biological units")]:
                save(q / "qc_decision.json", dict(dec, exclude_samples=bad))
                invoke("approve-qc", error=reason)
            dec["exclude_samples"] = {"S7": "Failed injection with incomplete signal in the synthetic QC audit."}
        save(q / "qc_decision.json", dec)
        invoke("approve-qc")
        design = load(run / D / "design_gate.json")
        require(design["inputs"]["counts"]["sha256"] == digest(q / MODEL), "Design was not rebound")
        registry = load(q / "matrix_registry.json")
        if parquet:
            require(registry["matrices"][0]["format"] == "parquet"
                    and digest(run / D / "source.parquet") == digest(source), "Lost Parquet source")
            require(digest(run / D / "raw_intensities.csv") != digest(q / MODEL)
                    and len(load(run / D / "intake_manifest.json")["included"]) == 7
                    and len(load(run / D / "manifest.json")["included"]) == 6
                    and design["n_samples_meta"] == 6 and design["biological_units"] == 3,
                    "Cohort or design was not rebound")
            require("S7" not in pd.read_csv(q / MODEL).columns, "Excluded sample leaked into fit")
            pd.testing.assert_frame_equal(pd.read_csv(q / MODEL), pd.read_csv(base / "diann-report" / Q / MODEL))
        validate_schema(registry, load(ROOT / "schemas/matrix_registry.schema.json"))
        for record in (registry, design):
            require((record["modality"], record["unit_level"], record["unit_col"]) ==
                    ("proteomics", "donor", "unit"), "Wrong Wave 0 modality or units")
        require([m["path"] for m in registry["matrices"] if m.get("canonical")] == [f"{Q}/{MODEL}"],
                "Expected one canonical intensity matrix")
        invoke("model")
        for stage in ("stage1", "stage2", "gate_a"):
            report = load(run / ".preflight" / f"{stage}.json")
            require(report["status"] == "PASS" and not report["fixture"] and not report["warnings"],
                    f"Native {stage} failed")
        require(not list(run.rglob("counts_qced.csv")), "Unexpected RNA compatibility file")
        de = read_de(run / OUT / DE).set_index("feature_id")
        verify_sensitivity(run, dec, de)
        proposal = run / REV / "stage2_proposal.md"
        if parquet:
            audit = load(run / OUT / "model_attrition.json")["primary"]
            require(audit["passed_completeness"] == 111 and audit["modeled"] == 107
                    and audit["reason_counts"] == {"min_completeness": 24, "min_per_group": 5,
                                                   "rank_deficient": 1, "no_residual_df": 3},
                    f"Unexpected attrition {audit}")
            require(all(s in proposal.read_text() for s in (cfg["study_question"], cfg["estimand_scope"],
                    "Fixed paired order", "no imputation", "1 had a rank-deficient", "3 had no residual",
                    "Left-censored MNAR")), "Missing scope, alias, sensitivity or attrition")
            review_hash = digest(proposal)
        require((de.iloc[:8].log2FoldChange > 1).all() and (de.iloc[8:16].log2FoldChange < -1).all(),
                "Wrong contrast or unexpected effect direction")
        require(len(de) < 140 and set(de.index) <= {f"P{i:05}" for i in range(140)}, "Bad retention")
        if fmt == "diann-report":
            require(design["donor_col"] == "unit" and design["residual_df"] == 2 and
                    "Small-sample caveat" in (run / REV / "stage2_proposal.md").read_text(), "Missing paired caveat")
            if peptides:
                alt = read_de(run / OUT / "qfeatures_limma.csv").set_index("feature_id")
                require(not np.allclose(alt.log2FoldChange, de.loc[alt.index].log2FoldChange),
                        "QFeatures fit simply reproduced the primary fit")
        elif stress:
            require(len(read_de(run / OUT / "no_imputation.csv")) == len(de), "Sensitivity missing")
        require(bool(load(run / OUT / "analysis_summary.json")["normalization_warning"]) == stress,
                "Unexpected normalization warning")
        tied = de.reset_index().head(2).assign(padj=.1, log2FoldChange=[1., -2.])
        require(select_claims(tied).iloc[0].log2FoldChange == -2, "Tie-break failed")
        invoke("handoff", "--fixture", error="No gate record")
        event(run, "critic-gate-a", "start", "Mock Gate A")
        critic(run, "--fixture", "--gemini-adapter", "mock", "--codex-adapter", "mock")
        event(run, "critic-gate-a", "gate", "Mock Gate A", status="TEST_PASS")
        invoke("handoff", error="Fixture and production modes differ")
        path = run / OUT / "claims_table.csv"
        original = path.read_bytes()
        path.write_bytes(original + b"\n")
        invoke("handoff", "--fixture", error="Reviewed evidence changed")
        require(not (run / "final_handoff").exists(), "Unapproved handoff escaped")
        path.write_bytes(original)
        invoke("handoff", "--fixture")
        output = run / "final_handoff"
        if parquet:
            require(digest(proposal) == review_hash, "Review scope changed after model")
            text = subprocess.check_output(["pdftotext", output / "QC_Report.pdf", "-"], text=True)
            require(all(s in " ".join(text.split()) for s in ("Acquisition-order aliasing", "Fixed paired order",
                    "no imputation", "Left-censored MNAR", "1 had a rank-deficient", "3 had no residual")),
                    "Missing scope, order or sensitivity in PDF")
        h = load(output / "HANDOFF.json")
        require(h["status"] == "FIXTURE_ONLY" and h["gate_a"] == "TEST_PASS" and not h["live_review_performed"]
                and h["release_status"] == "BLOCKED_PENDING_VISUAL_REVIEW", "Fixture promoted to live")
        require(all(digest(output / name) == sha for name, sha in h["package"]["artifact_sha256"].items()),
                "Handoff mismatch")
        parent = h["integration_parent"]
        validate_schema(parent, load(ROOT / "schemas/harmonization_manifest.schema.json")["properties"]["upstream_runs"]["items"])
        require(not verify_upstream({"upstream_runs": [parent]}, ROOT, True)[0], "Fixture parent rejected")
        require(verify_upstream({"upstream_runs": [parent]}, ROOT, False)[0], "Mock parent accepted as live")
        # Open truth only after the handoff. Never select thresholds or models by these numbers.
        truth = pd.read_csv(folder / "truth.csv").set_index("feature_id")
        scores = {}
        for file in (DE, "no_imputation.csv", "left_censored.csv", "qfeatures_limma.csv"):
            if not (run / OUT / file).exists():
                continue
            observed = read_de(run / OUT / file).set_index("feature_id")
            hit = observed.loc[observed.padj < .05]
            planted = truth.loc[hit.index, "true_log2_shift"]
            recovered = int((np.sign(planted) == np.sign(hit.log2FoldChange)).loc[planted != 0].sum())
            extra = int((planted == 0).sum())
            scores[file] = {"tested": len(observed), "bh_lt_005": len(hit), "unchanged_hits": extra,
                            "planted_shifts": int(truth.true_log2_shift.ne(0).sum()),
                            "recovered_with_correct_sign": recovered}
            print(f"{tag} {file} at BH < 0.05: {recovered}/16 true shifts, {extra} unchanged hits")
        save(base / f"{tag}-recovery.json", scores)
        print(f"{tag}: {len(de)} proteins, {len(h['package']['artifact_sha256'])} artifacts, TEST_PASS only", flush=True)
    print("Bulk proteomics offline tests passed. No live review or scientific release.")
