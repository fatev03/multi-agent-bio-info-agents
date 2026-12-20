"""Offline regression and effect-direction checks for both single-cell modalities."""
from datetime import datetime, timezone
import subprocess
import sys

import anndata as ad
import mudata as md
import numpy as np
import pandas as pd
from scipy import sparse


def generate(root):
    rng = np.random.default_rng(20261212)
    donors, size, features = 4, 80, 160
    d = np.repeat(np.arange(donors), size)
    stim = d % 2 == 1
    second = np.arange(len(d)) % 2 == 1
    obs = pd.DataFrame({"donor": [f"D{i}" for i in d], "condition": np.where(stim, "stim", "ctrl"),
                        "cell_type": np.where(second, "B", "A")}, index=[f"c{i}" for i in range(len(d))])
    means = rng.gamma(2, .5, features) * rng.lognormal(0, .22, (donors, features))[d]
    means[stim & ~second, :8] *= 5
    means[~stim & second, 8:16] *= 5
    means[second, 16:40] *= 4
    x = rng.poisson(means)
    x[:, -1] = 0
    x[0] = 0
    genes = [f"G{i}" for i in range(features)]
    genes[-2] = "MT-X"
    rna = ad.AnnData(sparse.csr_matrix(x), obs=obs, var=pd.DataFrame(index=genes))
    rna.write_h5ad(root / "source.h5ad")
    panel = pd.DataFrame(index=[f"CD{i}" for i in range(20)] + ["IgG1", "IgG2"])
    y = rng.poisson(3, (len(obs), len(panel)))
    y[second, :6] += rng.poisson(20, (second.sum(), 6))
    y[~second, 6:12] += rng.poisson(20, ((~second).sum(), 6))
    prot = ad.AnnData(y, obs=pd.DataFrame(index=obs.index), var=panel)
    mu = md.MuData({"rna": rna, "ADT": prot})
    mu.write_h5mu(root / "source.h5mu")
    bg = ad.AnnData(rng.poisson(2, (120, len(panel))), var=panel)
    bg.obs_names = [f"empty{i}" for i in range(len(bg))]
    bg.write_h5ad(root / "empty.h5ad")
    return rna


def exercise(root):
    from argparse import Namespace
    from scipy.io import mmread
    from run_sc import (D, Q, OUT, REV, DE, FORMATS, ROOT, approve, critic, handoff, load, model, prepare,
                        pseudobulk, read_pair, require, save, sha256)

    from audit_claims import numeric_errors
    from validate_integration import verify_upstream

    def blocked(action, reason):
        try:
            action()
        except ValueError as error:
            require(reason in str(error), f"Unexpected failure {error}")
            return
        raise AssertionError(f"Expected block {reason}")

    def case(name, modality, background=None, source=None):
        run = root / name
        run.mkdir()
        config = root / (name + ".json")
        cfg = {"accession": name, "modality": modality, "ncbi_taxon_id": 9606, "fixture": True,
               "question": "Can the donor models recover opposite shifts in two simulated cell types?",
               "contrast": {"numerator": "stim", "denominator": "ctrl"}}
        if modality == "citeseq":
            cfg["isotypes"] = ["IgG1", "IgG2"]
        cfg["filter"] = dict(min_counts=10,min_genes=5,max_pct_mt=25,max_doublet_score=1,
                             min_cells_per_gene=2,min_cells_per_donor=80)
        if modality == "citeseq":
            cfg["filter"]["min_adt_counts"] = 1
        save(config, cfg)
        prepare(run, Namespace(source=source or root / ("source" + FORMATS[modality]),
                               config=config, background=background))
        return run

    rna = generate(root)
    tiny = rna[:160].copy()
    tiny.write_h5ad(root / "two.h5ad")
    blocked(lambda: case("two", "scrna", source=root / "two.h5ad"), "no residual degrees of freedom")
    require(load(root / "two" / D / "design_gate.json")["residual_df"] == 0, "Cells inflated donor df")
    # Full cohort passes, but one type occurs in only two donors.
    sparse_type = rna[1:].copy()
    sparse_type.obs.loc[sparse_type.obs.donor.isin(["D2", "D3"]), "cell_type"] = "B"
    groups, skipped = pseudobulk(sparse_type, load(root / "two" / D / "sc_config.json"), root)
    require(len(groups) == 1 and skipped["A"]["donors"] == 2, "Unreplicated type entered DE")
    seen = {}
    for mod, tag, bg in [("scrna", "scrna", None), ("citeseq", "citeseq", root / "empty.h5ad"),
                         ("citeseq", "clr", None)]:
        for i in ("tampered", *range(1 if tag == "clr" else 2)):
            run = case(f"{tag}-{i}", mod, bg)
            q, out = run / Q, run / OUT
            emp = q / "qc_empirical.json"
            f = dict(min_counts=10, min_genes=5, max_pct_mt=25, max_doublet_score=1,
                     min_cells_per_gene=2, min_cells_per_donor=80)
            if mod == "citeseq":
                f["min_adt_counts"] = 1
            dec = {"timestamp_utc": datetime.now(timezone.utc).isoformat(), "empirical_sha256": sha256(emp),
                   "reason": "One zero-depth cell and one silent gene were observed. Retain the scored cells for calibration.",
                   "filter": f}
            path = q / "qc_decision.json"
            save(path, {**dec, "timestamp_utc": "2000-01-01T00:00:00Z"})
            blocked(lambda: approve(run), "Decision must follow")
            save(path, dec)
            blocked(lambda: approve(run), "donor_justifications")
            dec["donor_justifications"] = {"D0": "Retain the 79 scored cells after removing one zero-depth cell."}
            if tag == "scrna" and i == 0:
                from unittest.mock import patch
                import data_forensics as df
                legacy = case("wrong-donor", mod)
                wrong = {"D0": "Retain the 319 scored cells after removing one zero-depth cell."}
                save(path, {**dec, "donor_justifications": wrong})
                blocked(lambda: approve(run), "donor_justifications")
                # Simulate a previously accepted decision in a separate run. Both
                # downstream checks must independently reject its locked contents.
                save(legacy / Q / "qc_decision.json", {**dec, "donor_justifications": wrong,
                     "timestamp_utc": datetime.now(timezone.utc).isoformat(),
                     "empirical_sha256": sha256(legacy / Q / "qc_empirical.json")})
                with patch("run_sc.check_donor_counts"):
                    approve(legacy)
                model(legacy)
                blocked(lambda: df.check(legacy, fixture=True), "donor_justifications D0")
                blocked(lambda: critic(legacy, "--fixture", "--gemini-adapter", "mock",
                                       "--codex-adapter", "mock"), "donor_justifications D0")
            # Neither a missing justification nor a threshold outside the policy may lock the rule registry.
            save(path, {**dec, "filter": {**f, "min_genes": 4}})
            blocked(lambda: approve(run), "thresholds differ from pre-QC registration")
            save(path, dec)
            approve(run)
            gate = run / D / "design_gate.json"
            design = load(gate)
            filtered = q / ("filtered" + FORMATS[mod])
            require(design["residual_df"] == 2 and design["biological_units"] == 4 and design["cell_count"] == 319
                    and design["inputs"]["counts"]["sha256"] == sha256(filtered), "Filtered design mismatch")
            require(read_pair(filtered)[0].shape == (319, 159), "Filter did not remove zero gene and cell")
            if i == "tampered":  # a failed attempt blocks its run for good, so this run stops here
                save(gate, {**design, "residual_df": 317})
                blocked(lambda: model(run), "donor residual_df")
                save(gate, design)
                blocked(lambda: model(run), "SANITY_FAIL")
                continue
            model(run)
            for stage in ("stage1", "stage2", "gate_a"):
                subprocess.run([sys.executable, "-B", ROOT / "scripts/stage_preflight.py", "--stage", stage,
                                "--run-dir", run], check=True, stdout=subprocess.DEVNULL)
                result = load(run / ".preflight" / f"{stage}.json")
                require(result["status"] == "PASS" and not result["warnings"], result)
            require("Small-sample caveat" in (run / REV / "stage2_proposal.md").read_text(), "Missing caveat")
            frame = pd.read_csv(out / DE).set_index(["cell_type", "feature_id"])
            require(frame.index.is_unique and (frame.n_donors == 4).all() and (frame.residual_df == 2).all(),
                    "Invalid fit units")
            for kind, start, sign in [("A", 0, 1), ("B", 8, -1)]:
                subset = frame.loc[[(kind, f"G{g}") for g in range(start, start+8)]]
                require((subset[["log2FoldChange", "edgeR_log2FoldChange"]] * sign > 0).all().all(),
                        "Effect direction mismatch")
            a = pd.read_csv(out / "pb_000/counts.csv", index_col=0)
            np.testing.assert_array_equal(a.D0, rna.X[2:80:2,:-1].sum(axis=0).A1)
            artifacts = [filtered, q / "cell_qc.csv", q / "zero_audit.csv", out / DE, out / "claims_table.csv",
                         out / "pb_000/counts.csv", out / "pb_001/counts.csv"]
            if mod == "citeseq":
                summary = load(out / "analysis_summary.json")
                require(("dsb" if bg else "CLR fallback") in summary["adt"], "Wrong ADT strategy")
                require(mmread(out / "wnn_graph.mtx").shape == (319, 319), "Invalid WNN")
                artifacts.extend(out / name for name in ("adt_normalized.csv", "wnn_weights.csv", "wnn_graph.mtx"))
                header = (out / "adt_normalized.csv").read_text().split("\n", 1)[0]
                require("CD0" in header and "IgG" not in header, "Isotype control in the normalized ADT output")
            views = sorted((out / "integration_views").rglob("*.*"))
            names = [*(["adt.csv", "adt.view.json"] if mod == "citeseq" else []), "donors.csv", "rna.csv", "rna.view.json"]
            require([p.name for p in views] == names*2, "Unexpected donor views")
            registry = load(q / "matrix_registry.json")
            require(registry["unit_level"] == "cell" and registry["matrices"][-1]["path"].endswith(FORMATS[mod]),
                    "Cell-level registry changed")
            for p in views:
                require("IgG" not in p.read_text() or p.name == "adt.view.json", "Isotype control in a donor view")
            artifacts.extend(p for p in views if p.suffix == ".csv")
            hashes = [sha256(p) for p in artifacts]
            if i:
                require(seen[tag] == hashes, f"Non-reproducible {tag} outputs")
            seen[tag] = hashes
            if not i and tag != "clr":
                note = "Donor exceptions {'%s': 'Retain the %d scored cells after removing one zero-depth cell.'}"
                for text, valid in [("One zero-depth cell and one silent gene were observed.", True), (note % ("D0", 79), True),
                                    ("Two zero-depth cells were observed.", False), ("Three silent genes were observed.", False),
                                    ("One zero-depth cell was retained.", False), (note % ("D0", 78), False),
                                    (note % ("D1", 79), False)]:
                    require(bool(numeric_errors(run, [("text", text)])) != valid, f"Wrong verdict for {text}")
                blocked(lambda: handoff(run, True), "No gate record")
                critic(run, "--fixture", "--gemini-adapter", "mock", "--codex-adapter", "mock")
                blocked(lambda: handoff(run), "Fixture and production")
                original = (out / "claims_table.csv").read_bytes()
                (out / "claims_table.csv").write_bytes(original + b"\n")
                blocked(lambda: handoff(run, True), "Reviewed evidence changed")
                require(not (run / "final_handoff").exists(), "Unauthorized package")
                (out / "claims_table.csv").write_bytes(original)
                handoff(run, True)
                package = run / "final_handoff"
                index = load(package / "HANDOFF.json")
                require(index["status"] == "FIXTURE_ONLY" and index["gate_a"] == "TEST_PASS"
                        and index["release_status"] == "BLOCKED_PENDING_VISUAL_REVIEW"
                        and all(sha256(package / p) == s for p, s in index["package"]["artifact_sha256"].items())
                        and (package / "QC_Report.pdf").read_bytes().startswith(b"%PDF-"), "Bad fixture handoff")
                parents = index["integration_parents"]
                require(index["schema_version"] == "1.1" and "integration_parent" not in index
                        and index["canonical_matrix"]["unit_level"] == "cell"
                        and index["canonical_matrix"]["sha256"] == sha256(filtered)
                        and len(parents) == (4 if mod == "citeseq" else 2), "Bad SC integration handoff")
                require(not verify_upstream({"upstream_runs": parents}, ROOT, True)[0], "Fixture parent rejected")
                require(verify_upstream({"upstream_runs": parents}, ROOT, False)[0], "Mock parent accepted as live")
    print("PASS: scrna + citeseq, dsb and CLR, replicated donor effects, reproducible QC, DE and WNN. "
          "Stage1, stage2 and gate_a passed without warnings. Fixture handoffs only.")
