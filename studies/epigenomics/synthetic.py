"""Offline count, QC, gate and handoff regression fixtures."""
from datetime import datetime, timezone
import subprocess
from types import SimpleNamespace

import numpy as np
import pandas as pd

from run_epigenomics import (D, Q, OUT, DE, MODEL, critic, digest, load, phase, require, save, table)


def generate(folder, assay, extension):
    folder.mkdir()
    rng = np.random.default_rng(59)
    paired = assay == "bulk_atac"
    n = 9 if paired else 10
    ids = [f"S{i+1}" for i in range(n)]
    donors = [f"D{i//2 if paired else i}" for i in range(n)]
    group = np.arange(n) % 2
    meta = pd.DataFrame({"sample_id": ids, "donor": donors, "condition": np.where(group, "treated", "control"),
                         "acquisition_order": np.arange(n) if paired else rng.permutation(n)})
    if paired:
        meta["description"] = "External reference pooled from 3 donors"
    if not paired:
        meta["batch"] = np.arange(n) // 6
    meta.to_csv(folder / "samples.csv", index=False)
    save(folder / "config.json", {"accession": f"synthetic-{assay}", "assay": assay, "fixture": True,
         "filter": {"min_count":10,"min_samples":3},
         "exclude_samples": {"S9":"FRiP 0.06 and TSS enrichment 2 indicate poor signal."} if assay=="bulk_atac" else {},
         "ncbi_taxon_id": 9606, "study_question": "Which consensus regions differ across the two observed groups?",
         "estimand_scope": "descriptive_fixed_order" if paired else "associational",
         "contrast": {"numerator": "treated", "denominator": "control"}})
    count = 500
    fc = np.zeros(count)
    fc[10:30] = 2.
    fc[30:50] = -2.
    mu = rng.uniform(45, 300, (count, 1)) * 2**np.outer(fc, group)
    if paired:
        mu *= np.exp(rng.normal(0, .35, (count, 5)))[:, np.arange(n)//2]
    x = rng.negative_binomial(30, 30/(30+mu))
    x[2:6] = 0
    start = np.arange(count)*500
    regions = pd.DataFrame({"chr": "chr1", "start": start, "end": start+200,
                            "peak_id": [f"P{i:04}" for i in range(count)]})
    peaks = pd.concat([regions, pd.DataFrame(x, columns=ids)], axis=1)
    if not paired:
        peaks["blacklist"] = start < 1000
    source = folder / ("peaks." + extension)
    if extension == "parquet":
        peaks.to_parquet(source, index=False)
    else:
        peaks.to_csv(source, index=False, sep="\t" if extension == "tsv" else ",")
    # Two overlaps, a nested interval and boundary contact with P0002.
    bed = folder / "mask.bed"
    bed.write_text("chr1\t150\t1000\nchr1\t165\t190\n")
    qc = pd.DataFrame({"sample_id": ids, "FRiP": rng.uniform(.26, .48, n),
                       "tss_enrichment": rng.uniform(8, 14, n), "NSC": 1.2, "RSC": .98,
                       "mt_fraction": .09, "blacklist_fraction": .01})
    path = folder / "fragments.csv"
    if paired:
        qc.loc[n-1, ["tss_enrichment", "FRiP", "NSC", "RSC"]] = [2, .06, 1., .4]
        length = np.arange(10, 501, 5)
        rows = []
        for i, sid in enumerate(ids):
            curve = np.exp(-length/60) + .4*np.exp(-((length-197)/29)**2) + .15*np.exp(-((length-395)/34)**2)
            if i == n-1:
                curve = np.exp(-length/280)
            rows.extend(zip([sid]*len(length), length, rng.poisson(curve*1000)))
        pd.DataFrame(rows, columns=["sample_id", "length_bp", "count"]).to_csv(path, index=False)
    else:
        qc["nfr_fraction"] = rng.uniform(.18, .35, n)
        qc["mono_fraction"] = rng.uniform(.3, .5, n)
    qc.to_csv(folder / "metrics.csv", index=False)
    bins = pd.DataFrame(rng.poisson(rng.uniform(30, 350, (300, 1)), (300, n)), columns=ids)
    bins.index.name = "bin_id"
    bins.to_csv(folder / "background.csv")
    return dict(config=folder / "config.json", source=source, samples=folder / "samples.csv",
                metrics=folder / "metrics.csv", blacklist=bed if paired else None,
                fragments=path if paired else None, background=folder / "background.csv" if paired else None)


def exercise(root):
    for assay, ext, norm in [("bulk_atac", "parquet", "background_loess"), ("chipseq", "tsv", "TMM"),
                             ("cutandrun", "csv", "cyclic_loess"), ("cutandtag", "parquet", "TMM")]:
        inputs = generate(root / (assay + "-input"), assay, ext)
        run = root / assay
        q, out = run / Q, run / OUT

        def invoke(name, error=None):
            try:
                phase(SimpleNamespace(command=name, run_dir=run, fixture=True, **inputs))
            except ValueError as exc:
                if not error or error not in str(exc):
                    raise
            else:
                require(error is None, f"Expected rejection {error}")

        invoke("prepare")
        emp = load(q / "qc_empirical.json")
        require(emp["blacklist_overlap"] == 2, "BED boundary or supplied blacklist mismatch")
        dec = {"timestamp_utc": datetime.now(timezone.utc).isoformat(),
               "reason": "Two regions overlap the blacklist and four have no signal. Require ten fragments in three samples.",
               "filter": {"min_count": 10, "min_samples": 3}, "normalization": norm}
        if assay == "bulk_atac":
            require(150 < emp["samples"][0]["mono_di_mode_spacing_bp"] < 250, "Fragment spacing mismatch")
            save(q / "qc_decision.json", {**dec, "timestamp_utc": "2000-01-01T00:00:00Z"})
            invoke("approve-qc", "current timestamp")
            require(set(emp["samples"][-1]["flags"]) == {"low_TSS", "low_FRiP", "low_NSC", "low_RSC"}
                    and emp["acquisition_order"]["aliased"], "Missed QC flags")
            for removed, error in [({"S9": ""}, "written reason"), ({"Z": "failed"}, "Unknown excluded"),
                                   ({s: "failed" for s in ("S2","S4","S6")}, "two donors"),
                                   ({s: "failed" for s in ("S2","S3","S5")}, "residual degrees")]:
                save(q / "qc_decision.json", {**dec, "exclude_samples": removed})
                invoke("approve-qc", error)
            require(len(table(run / D / "samples.csv")) == 9, "Failed decision mutated intake")
            dec["exclude_samples"] = {"S9": "FRiP 0.06 and TSS enrichment 2 indicate poor signal."}
        save(q / "qc_decision.json", dec)
        invoke("approve-qc")
        gate = load(run / D / "design_gate.json")
        require(gate["residual_df"] == (3 if assay == "bulk_atac" else 7)
                and gate["inputs"]["counts"]["sha256"] == digest(q / MODEL), "Design mismatch")
        if assay == "bulk_atac":
            require(gate["biological_units"] == 4 and "S9" not in table(q / MODEL), "Excluded donor retained")
            # A failed attempt blocks its run for good, so tamper with a separate approved run.
            clean, run = run, root / (assay + "-tampered")
            invoke("prepare")
            save(run / Q / "qc_decision.json", {**dec, "timestamp_utc": datetime.now(timezone.utc).isoformat()})
            invoke("approve-qc")
            saved = (run / Q / MODEL).read_bytes()
            (run / Q / MODEL).write_bytes(saved + b"\n")
            invoke("model", "locked input changed")
            (run / Q / MODEL).write_bytes(saved)
            invoke("model", "SANITY_FAIL")
            run = clean
        invoke("model")
        require(not load(out / "runtime.json")["model_warnings"], "Unexpected R warnings")
        if assay == "bulk_atac":
            proposal = (run / "05_review/stage2_proposal.md").read_text()
            require(all(text in proposal for text in ("descriptive_fixed_order", "Fixed paired order",
                    "Small-sample caveat", "3 residual degrees", "Excluded sample S9")), "Lost design caveat")
        for stage in ("stage1", "stage2", "gate_a"):
            report = load(run / ".preflight" / (stage + ".json"))
            require(report["status"] == "PASS" and not report["warnings"] and not report["fixture"], str(report))
        require(load(out / "model_attrition.json") == {"input": 500, "blacklist": 2, "low_count": 4,
                "modeled": 494, "post_filter_exclusions": 0}, "Incorrect peak attrition")
        if assay in ("bulk_atac", "chipseq"):
            if assay == "bulk_atac":
                invoke("handoff", "No gate record")
                require(not (run / "final_handoff").exists(), "Unauthorized handoff")
            critic(run, "--fixture", "--gemini-adapter", "mock", "--codex-adapter", "mock")
            claims = out / "claims_table.csv"
            original = claims.read_bytes()
            claims.write_bytes(original + b"\n")
            invoke("handoff", "Reviewed evidence changed")
            require(not (run / "final_handoff").exists(), "Published stale results")
            claims.write_bytes(original)
            invoke("handoff")
            pdf = run / "final_handoff/QC_Report.pdf"
            text = subprocess.check_output(["pdftotext", str(pdf), "-"], text=True)
            require("TEST_PASS" in text and "Sensitivity" in text, "Missing PDF content")
            handoff_index = load(run / "final_handoff/HANDOFF.json")
            require(handoff_index["status"] == "FIXTURE_ONLY" and handoff_index["gate_a"] == "TEST_PASS"
                    and handoff_index["release_status"] == "BLOCKED_PENDING_VISUAL_REVIEW"
                    and not (run / "final_handoff/review.json").exists(), "Fixture handoff contract")
            # Paired donors count once: intake QC figures use distinct intake donors, modeled figures the filtered
            # design gate (5 and 4 here, never the per-condition sum of 8).
            figs = {f["figure_id"]: f["n_independent_donors"]
                    for f in load(run / "final_handoff/figures/figure_manifest.json")["figures"]}
            intake_donors = table(run / D / "intake_samples.csv").donor.nunique()
            modeled = load(run / D / "design_gate.json")["biological_units"]
            per_condition = sum(load(run / OUT / "analysis_summary.json")["biological_units_per_condition"].values())
            require(all(figs[k] == intake_donors for k in ("tss_enrichment", "frip", "fragments", "pca"))
                    and figs["effect_sizes"] == modeled and modeled < per_condition, f"Donor counts {figs}")
        for name in (DE, "limma_voom.csv"):
            de = pd.read_csv(out / name).set_index("feature_id")
            require(list(de.columns) == ["chr", "start", "end", "log2FoldChange", "lfcSE", "pvalue", "padj", "baseMean"]
                    and de.loc["P0010", "start"] == 5000 and de.loc["P0010", "end"] == 5200,
                    "Lost peak coordinates or harmonized columns")
            hit = de.loc[[f"P{i:04}" for i in range(10,50)]]
            require(((hit.padj < .05) & (np.sign(hit.log2FoldChange) == np.repeat([1,-1],20))).sum() >= 35,
                    "Missed planted shifts")
        print(f"{assay} PASS, stage1/stage2/gate_a zero warnings, {norm}, df={gate['residual_df']}", flush=True)
