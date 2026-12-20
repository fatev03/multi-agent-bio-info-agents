"""Reproducible, offline Wave 3A fixtures. Never create a live review."""
from datetime import datetime, timezone
import json
import subprocess
import sys
import unittest

import anndata as ad
import mudata as md
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.io import mmread

from run_multiome import (D, Q, OUT, REV, ROOT, FORMATS, approve, critic, handoff, load, model, prepare,
                          read_pair, require, save, sha256)


def generate(root):
    rng = np.random.default_rng(9987)
    n, size, p = 12, 48, 240
    d = np.repeat(np.arange(n), size)
    stim = d % 2 == 1
    second = np.arange(len(d)) % 2 == 1
    depth = rng.choice([.35, 1., 2.], len(d))
    obs = pd.DataFrame({"donor": [f"D{i:02}" for i in d], "condition": np.where(stim, "T", "C"),
                        "batch": np.where(d < 6, "X", "Y"), "cell_type": np.where(second, "B", "A"),
                        "tss_enrichment": rng.uniform(5, 10, len(d)),
                        "nucleosome_signal": rng.uniform(.5, 1.4, len(d))},
                       index=[f"cell{i}" for i in range(len(d))])
    pos = np.arange(p)*300000 + 500
    var = pd.DataFrame({"chr": "chr1", "start": pos, "end": pos+200, "blacklist": np.arange(p) >= p-3},
                       index=[f"P{i}" for i in range(p)])
    genes = pd.DataFrame({"chr": "chr1", "tss": pos+50}, index=[f"G{i}" for i in range(p)])
    effects = np.exp(np.linspace(-1.5, 1.5, n)[rng.permutation(n)])[d]
    matrices = []
    for scale in (.16, 1.2):
        mu = rng.uniform(.5, 1.5, p) * rng.lognormal(0, .22, (n, p))[d] * scale
        mu[stim, 1:9] *= 5
        mu[second, 10:50] *= 3
        mu[~second, 50:90] *= 3
        mu[:, 0] = 4 * scale * effects
        mu[stim & (d < 6), 9] = 0
        mu[stim, 90] = 0
        mu[:, 91] = 0
        matrices.append(rng.poisson(mu * depth[:, None]))
    x, y = matrices
    obs["total_fragments"] = x.sum(axis=1)*2
    obs.loc["cell0", "tss_enrichment"] = 1.
    obs.loc["cell1", "total_fragments"] *= 10
    obs.loc["cell2", "nucleosome_signal"] = 5.
    a = ad.AnnData(sparse.csr_matrix(x), obs=obs, var=var)
    # Exercise a literal peak-by-cell deposit, plus native cell-by-peak MuData.
    a.T.copy().write_h5ad(root / "source.h5ad")
    a[:2*size].copy().write_h5ad(root / "two.h5ad")
    a.layers["background_bins"] = sparse.csr_matrix(rng.poisson(depth[:, None], (len(d), p)))
    rna = ad.AnnData(sparse.csr_matrix(y), obs=pd.DataFrame(index=obs.index), var=genes)
    md.MuData({"atac": a, "rna": rna[::-1].copy()}).write_h5mu(root / "source.h5mu")
    md.MuData({"atac": a, "rna": rna[1:].copy()}).write_h5mu(root / "bad.h5mu")
    return a, rna


def blocked(action, reason):
    try:
        action()
    except ValueError as exc:
        require(reason in str(exc), f"Unexpected failure {exc}")
        return
    raise AssertionError(f"Expected block {reason}")


def case(root, mod, tag, source=None, tamper=False):
    run = root / tag
    run.mkdir()
    cfg = {"accession": mod, "modality": mod, "fixture": True, "ncbi_taxon_id": 9606,
           "question": "Can donor pseudobulk recover the simulated treatment shifts?",
           "contrast": {"numerator": "T", "denominator": "C"}}
    f = dict(min_fragments_in_peaks=3, min_frip=.25, min_tss_enrichment=3,
             max_nucleosome_signal=2, max_blacklist_fraction=.5,
             min_cells_per_peak=2, min_cells_per_donor=10)
    if mod == "multiome":
        f.update(min_cells_per_gene=2, min_rna_counts=5)
    cfg["filter"] = f
    save(root / "config.json", cfg)
    prepare(run, source or root / ("source" + FORMATS[mod]), root / "config.json")
    q = run / Q
    dec = {"filter": f, "empirical_sha256": sha256(q / "qc_empirical.json"),
           "reason": "Exclude isolated low TSS, low FRiP and high nucleosome outliers in this synthetic cohort."}
    save(q / "qc_decision.json", dict(dec, timestamp_utc="2000-01-01T00:00:00Z"))
    blocked(lambda: approve(run), "Decision must follow")
    save(q / "qc_decision.json", dict(dec, timestamp_utc=datetime.now(timezone.utc).isoformat()))
    approve(run)
    if tamper:  # a failed attempt blocks its run for good, so this run stops here
        gate = run / D / "design_gate.json"
        design = load(gate)
        save(gate, dict(design, residual_df=570))
        blocked(lambda: model(run), "donor residual_df")
        save(gate, design)
        blocked(lambda: model(run), "fresh output directory")
        return run
    model(run)
    return run


def checks(run, mod, raw):
    q, out = run / Q, run / OUT
    for stage in ("stage1", "stage2", "gate_a"):
        subprocess.run([sys.executable, "-W", "error", ROOT / "scripts/stage_preflight.py", "--stage", stage,
                        "--run-dir", run], check=True, stdout=subprocess.DEVNULL)
        result = load(run / ".preflight" / f"{stage}.json")
        require(result["status"] == "PASS" and not result["warnings"], result)
    canon = q / ("filtered" + FORMATS[mod])
    gate = load(run / D / "design_gate.json")
    require(gate["inputs"]["counts"]["sha256"] == sha256(canon) and gate["biological_units"] == 12
            and gate["cell_count"] == 573 and gate["residual_df"] == 9, "Donor gate mismatch")
    a, rna = read_pair(canon)
    require(a.obs_names.equals(raw.obs_names[3:]) and a.n_vars == 236 and not a.var.blacklist.any()
            and {"P9", "P90"} <= set(a.var_names) and "P91" not in a.var_names, "QC or label leak")
    mask = (a.obs.donor == "D00") & (a.obs.cell_type == "A")
    pb = pd.read_csv(out / "pb_000/atac.csv", index_col=0)
    np.testing.assert_array_equal(pb.D00, np.asarray(a[mask, pb.index].X.sum(axis=0)).ravel())
    depth = pd.read_csv(out / "lsi_depth.csv")
    require(abs(depth.depth_r.iloc[0]) > .7 and not depth.retained.iloc[0]
            and depth.depth_r[depth.retained].abs().max() <= .7, "Depth alias entered LSI")
    info = load(out / "model_attrition.json")
    require(info["lsi_excluded"] == [1], "Unexpected LSI exclusions")
    for key, prefix, name, alt in [("atac", "P", "accessibility", "voom"), ("rna", "G", "expression", "edgeR")]:
        if key == "rna" and rna is None:
            continue
        tab = pd.read_csv(out / f"differential_{name}.csv")
        require((tab.n_donors == 12).all() and (tab.residual_df == 9).all() and
                not set(tab.feature_id) & {prefix+"9", prefix+"90"}, "Separation or cell-level inference")
        for kind in ("A", "B"):
            require(info["fits"][kind][key]["withheld_empty_stratum"] >= 2, "Missing separation audit")
            hits = tab[tab.cell_type == kind].set_index("feature_id").loc[[prefix+str(i) for i in range(1, 9)]]
            require((hits.log2FoldChange > 0).all() and (hits[alt+"_log2FoldChange"] > 0).all()
                    and (hits.padj < .05).sum() >= 6, "Planted donor effects missed")
    if mod == "multiome":
        require(rna.obs_names.equals(a.obs_names) and rna.n_vars == 239 and "G90" in rna.var_names
                and a.obsm["background_bins"].shape == (573, 240), "Pairing or gene filter error")
        w = pd.read_csv(out / "wnn_weights.csv")
        require(.25 < w["RNA.weight"].mean() < .75 and not w.collapse.any()
                and mmread(out / "wnn_graph.mtx").shape == (573, 573), "Unbalanced WNN")
        links = pd.read_csv(out / "cis_peak_gene_links.csv")
        cis = links[(links.peak_id == "P0") & (links.gene_id == "G0")]
        require(len(cis) == 2 and (cis.spearman_rho > .9).all() and (cis.n_donors == 12).all(),
                "Planted cis association missed")
    else:
        require("Peak-only TMM" in info["normalization"], "Missing peak-only caveat")
    files = [canon, *q.glob("*.csv"), *q.glob("*.png"), *out.rglob("*.csv"), *out.glob("*.json"),
             *out.glob("*.mtx"), run / REV / "stage2_proposal.md"]
    return {str(p.relative_to(run)): stable(p) for p in files}


def stable(path):
    """Hash an artifact. Numeric receipts drop only the hashes of the dated plan, which differ in every run."""
    if path.name not in ("data_forensics.json", "conservation_ledger.json"):
        return sha256(path)
    doc = load(path)
    for key in ("plan_sha256", "sha256"):
        doc.pop(key, None)
    for key in ("execution_plan.json", "04_results/conservation_ledger.json"):
        doc.get("artifacts", {}).pop(key, None)
    return json.dumps(doc, sort_keys=True)


def review(run):
    blocked(lambda: handoff(run, True), "No gate record")
    critic(run, "--fixture", "--gemini-adapter", "mock", "--codex-adapter", "mock")
    blocked(lambda: handoff(run), "Fixture and production")
    path = run / OUT / "model_attrition.json"
    original = path.read_bytes()
    path.write_bytes(original + b"\n")
    blocked(lambda: handoff(run, True), "Reviewed evidence changed")
    package = run / "final_handoff"
    require(not package.exists(), "Unapproved handoff")
    path.write_bytes(original)
    handoff(run, True)
    manifest = load(package / "HANDOFF.json")
    require(manifest["status"] == "FIXTURE_ONLY" and manifest["gate_a"] == "TEST_PASS"
            and all(sha256(package / p) == s for p, s in manifest["package"]["artifact_sha256"].items())
            and (package / "Multiome_Report.pdf").read_bytes().startswith(b"%PDF-")
            and "<svg" in (run / REV / "multiome_schematic.html").read_text(), "Invalid package")
    # Scientific approval never implies visual release: the mock reviewers are text-only and cannot inspect pages.
    import visual_gate
    figures = load(package / "figures/figure_manifest.json")["figures"]
    require(manifest["release_status"] == visual_gate.BLOCKED and manifest["visual_inspection"] == "PENDING"
            and manifest["render_status"] == "COMPLETE" and manifest["scientific_gate"] == "TEST_PASS"
            and visual_gate.evaluate(run)["release_status"] == visual_gate.BLOCKED
            and figures and all(f["synthetic"] is True and f["export_dpi"] == 300 and f["width_in"] <= 7.2
                                and f["n_independent_donors"] <= f["n_independent_donors_cohort"] for f in figures)
            and "chromatin_qc" in {f["figure_id"] for f in figures}
            and {r["report_id"] for r in manifest["package"]["reports"] + manifest["package"]["unrendered_reports"]}
            == {"multiome_report", "multiome_schematic"},
            "Visual release gate")


def exercise(root):
    import test_guards
    suite = unittest.defaultTestLoader.loadTestsFromModule(test_guards)
    require(unittest.TextTestRunner(verbosity=2).run(suite).wasSuccessful(), "Guardrail failure")
    raw, _ = generate(root)
    from chromatin import filter_pair
    a, rna = read_pair(root / "source.h5mu")
    f = dict(min_fragments_in_peaks=3, min_frip=.25, min_tss_enrichment=3,
             max_nucleosome_signal=2, max_blacklist_fraction=.5,
             min_cells_per_peak=2, min_cells_per_donor=10, min_cells_per_gene=2, min_rna_counts=5)
    before = filter_pair(root, a, rna, f)
    a.obs["condition"] = "masked"
    after = filter_pair(root, a, rna, f)
    for left, right in zip(before, after):
        require(left.obs_names.equals(right.obs_names) and left.var_names.equals(right.var_names)
                and (left.X != right.X).nnz == 0, "Filtering changed with labels")
    blocked(lambda: read_pair(root / "bad.h5mu"), "Unpaired cell barcodes")
    blocked(lambda: case(root, "scatac", "two", root / "two.h5ad"), "no residual degrees of freedom")
    require(load(root / "two" / D / "design_gate.json")["residual_df"] == 0, "Cells inflated donor df")
    for mod in FORMATS:
        case(root, mod, mod + "-tampered", tamper=True)
        first = case(root, mod, mod)
        hashes = checks(first, mod, raw)
        repeat = checks(case(root, mod, mod + "-repeat"), mod, raw)
        require(hashes == repeat, f"Non-reproducible {mod} {[p for p in hashes if hashes[p] != repeat.get(p)]}")
        print(f"{mod} byte-identical across {len(hashes)} analytical artifacts")
        review(first)
    print("PASS Wave 3A donor fits, paired WNN, cis recovery, zero-warning preflights and fixture-only handoffs.")
