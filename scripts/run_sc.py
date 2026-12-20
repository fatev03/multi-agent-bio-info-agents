#!/usr/bin/env python3
"""Wave 2A single-cell workflow. See .claude/agents/sc-analyst.md for the input contract."""
import argparse
from datetime import datetime, timezone
from importlib.metadata import version
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
import warnings

import numpy as np
import pandas as pd
from scipy.io import mmwrite
from scipy.stats import false_discovery_control

from agent_events import append as event
from run_critic import load_tier_a_blockers, verify_gate
from stage_preflight import mtime, run_preflight, small_sample_reasons
from validate_design import check_thresholds, fit_design, sha256
from validate_integration import (NORMALIZATION, VIEW_ROOT, axis_sha256, check_donor_view, check_ids,
                                  membership_sha256)

import data_forensics as integrity

ROOT = Path(__file__).resolve().parents[1]
STUDY = ROOT / "studies/single_cell"
sys.path.insert(0, str(STUDY))
from sc_qc import SEED, background, empirical, filter_pair, read_pair, require, write_pair

D, Q, OUT, REV = "01_download", "02_qc_and_prep", "04_results", "05_review"
DE = "differential_expression.csv"
FORMATS = {"scrna": ".h5ad", "citeseq": ".h5mu"}


def save(path, data):
    path.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")


def load(path):
    return json.loads(path.read_text())


def preflight(run, stage, fixture=False):
    report = run_preflight(run, stage, fixture)
    (run / ".preflight").mkdir(exist_ok=True)
    save(run / ".preflight" / f"{stage}.json", report)
    require(report["status"] == "PASS", f"{stage} blocked {report['errors']}")
    print(f"{stage} PASS ({len(report['warnings'])} warnings)", *report["warnings"])


def bind(gate, paths):
    report = load(gate)
    for name, path in paths.items():
        report["inputs"][name] = {"path": os.path.relpath(path, gate.parent), "sha256": sha256(path)}
    save(gate, report)
    return report


def validate(gate, *args):
    p = subprocess.run([sys.executable, "-B", ROOT / "scripts/validate_design.py", *args, "--out", gate],
                       text=True, capture_output=True)
    if p.returncode:
        detail = load(gate)["errors"] if gate.is_file() else p.stderr
        raise ValueError(f"{gate.name} blocked {detail}")
    return load(gate)


def design_gate(path, cfg, counts, metadata):
    args = ["--modality", cfg["modality"], "--unit-col", "donor", "--cell-col", "cell_id",
            "--meta", metadata, "--numerator", cfg["contrast"]["numerator"],
            "--denominator", cfg["contrast"]["denominator"]]
    if not cfg["batch"]:
        args.append("--no-batch")
    # Standard deposited MuData files have a 512-byte user block. They have
    # already been parsed and joined. Use Wave 0's obs-only mode at intake.
    with counts.open("rb") as stream:
        userblock = counts.suffix == ".h5mu" and stream.read(6) == b"MuData"
    if userblock:
        validate(path, *args)
        return bind(path, {"counts": counts})
    return validate(path, *args, "--counts", counts)


def prepare(run, args):
    cfg = load(args.config)
    mod = cfg["modality"]
    require(mod in FORMATS and args.source.suffix == FORMATS[mod], "Source and modality differ")
    require(re.fullmatch(r"[A-Za-z0-9._-]+", cfg["accession"]) and cfg["question"].strip()
            and type(cfg["ncbi_taxon_id"]) is int and cfg["ncbi_taxon_id"] > 0
            and type(cfg.get("fixture", False)) is bool, "Invalid study identity")
    require(not args.background or (mod == "citeseq" and args.background.suffix in (".h5ad", ".csv")),
            "Only CITE-seq accepts a background .h5ad or .csv")
    d, q = run / D, run / Q
    for folder in (d, q, run / OUT, run / REV):
        folder.mkdir()
    raw = d / ("source" + FORMATS[mod])
    shutil.copyfile(args.source, raw)
    if "sha256" in cfg:
        require(cfg["sha256"] == sha256(raw), "Source hash mismatch")
    integrity.preregister(run, "cell", cfg.get("filter"), cfg.get("exclude_samples"))
    rna, prot = read_pair(raw)
    cfg["isotypes"] = cfg.get("isotypes", [])
    iso = cfg["isotypes"]
    require(isinstance(iso, list) and len(iso) == len(set(iso))
            and (not iso or (prot is not None and set(iso) <= set(prot.var_names))), "Invalid isotypes")
    cfg["background"] = "background" + args.background.suffix if args.background else None
    bg = None
    if args.background:
        shutil.copyfile(args.background, d / cfg["background"])
        bg = background(d / cfg["background"], prot)
    obs = rna.obs
    require(set(cfg["contrast"]) == {"numerator", "denominator"}
            and set(cfg["contrast"].values()) == set(obs.condition), "Require exactly two contrast groups")
    cfg["batch"] = "batch" in obs
    save(d / "sc_config.json", cfg)
    obs.to_csv(d / "obs.csv", index=False)
    design = design_gate(d / "design_gate.json", cfg, raw, d / "obs.csv")
    samples = obs[["donor", "condition"] + (["batch"] if cfg["batch"] else [])].drop_duplicates()
    samples = samples.assign(sample_id=samples.donor)
    samples.to_csv(d / "samples.csv", index=False)
    save(d / "manifest.json", {"source_filename": args.source.name, "included": samples.to_dict("records"),
         "files": {p.name: sha256(p) for p in sorted(d.iterdir()) if p.name != "design_gate.json"}})
    save(d / "feasibility_report.json", {"verdict": "GO_WITH_CAVEATS", "question": cfg["question"],
         "biological_units_per_condition": design["biological_units_per_condition"]})
    save(run / "execution_plan.json", {"assay_id": cfg["accession"], "ncbi_taxon_id": cfg["ncbi_taxon_id"],
         "modality": mod, "runner": "scripts/run_sc.py", "fixture": cfg.get("fixture", False),
         "contrast": [design["numerator"], design["denominator"]]})
    preflight(run, "stage1")
    cells, info = empirical(q, rna, prot, bg, iso)
    from sc_report import plots
    plots(q, cells)
    info["evidence_sha256"] = {p.name: sha256(p) for p in sorted(q.iterdir())}
    info["manifest_sha256"] = sha256(d / "manifest.json")
    save(q / "qc_empirical.json", info)
    print("Review empirical QC and record a dated decision in", q / "qc_decision.json")


def decision(run):
    q, d = run / Q, run / D
    cfg = load(d / "sc_config.json")
    emp, path = q / "qc_empirical.json", q / "qc_decision.json"
    info, dec = load(emp), load(path)
    require(info["manifest_sha256"] == sha256(d / "manifest.json"), "Intake manifest changed")
    for folder, refs in [(d, load(d / "manifest.json")["files"]), (q, info["evidence_sha256"])]:
        for name, expected in refs.items():
            require(Path(name).name == name and sha256(folder / name) == expected, f"Evidence changed {name}")
    ts = datetime.fromisoformat(dec["timestamp_utc"].replace("Z", "+00:00"))
    require(ts.tzinfo and mtime(emp) < ts <= datetime.now(timezone.utc) and mtime(path) > mtime(emp)
            and dec["empirical_sha256"] == sha256(emp), "Decision must follow and identify empirical QC")
    require(isinstance(dec["reason"], str) and len(dec["reason"].strip()) >= 40, "Cite observed QC in reason")
    f = dec["filter"]
    check_thresholds(f)
    integers = {"min_counts", "min_genes", "min_cells_per_gene", "min_cells_per_donor"}
    if cfg["modality"] == "citeseq":
        integers.add("min_adt_counts")
    require(set(f) == integers | {"max_pct_mt", "max_doublet_score"}
            and all(type(f[k]) is int and f[k] > 0 for k in integers)
            and f["max_pct_mt"] <= 100 and f["max_doublet_score"] <= 1, "Invalid QC filter")
    return cfg, dec


def check_donor_counts(q, notes, retained):
    """Check donor cell quantities before locking the decision. The model audit rechecks the full prose."""
    if not notes:
        return
    import audit_claims
    import count_claims

    kept = set(retained)
    by_donor = {donor: [] for donor in notes}
    for row in integrity.rows(q / "cell_qc.csv"):
        if row["donor"] in by_donor:
            by_donor[row["donor"]].append(row)
    for donor, note in notes.items():
        text = audit_claims.cardinal_counts(re.sub(r"\s+", " ", note))
        for _, sentence in count_claims.sentences(text):
            for item in count_claims.quantities(sentence)[0]:
                if item["key"] != "cells" or not item["number"] or item["per_unit"]:
                    continue
                rows = by_donor[donor]
                adj = item["adj"].strip()
                if re.search(r"\bzero[- ]depth$", adj):
                    rows = [r for r in rows if float(r["total_counts"]) == 0]
                elif re.search(r"\b(?:un)?scored$", adj):
                    scored = not adj.endswith("unscored")
                    rows = [r for r in rows if bool(r["doublet_score"]) == scored]
                kinds = item["before"] + item["after"] + item["modifiers"]
                if "removed" in kinds:
                    rows = [r for r in rows if r["cell_id"] not in kept]
                elif "retained" in kinds or ("input" not in kinds and not adj):
                    rows = [r for r in rows if r["cell_id"] in kept]
                value = int(item["number"].replace(",", ""))
                valid = (value <= len(rows) if count_claims.AT_LEAST.search(item["prefix"]) else
                         value < len(rows) if count_claims.MORE.search(item["prefix"]) else value == len(rows))
                require(valid, f"donor_justifications {donor}: unsupported cell count {value}")


def approve(run):
    q, d = run / Q, run / D
    require(not (q / "threshold_gate.json").exists(), "Already approved")
    preflight(run, "stage1")
    cfg, dec = decision(run)
    mod = cfg["modality"]
    raw, canon = d / ("source" + FORMATS[mod]), q / ("filtered" + FORMATS[mod])
    intake = load(d / "design_gate.json")["inputs"]
    require(intake["counts"]["sha256"] == sha256(raw) and intake["metadata"]["sha256"] == sha256(d / "obs.csv"),
            "Stale intake design")
    original = read_pair(raw)
    rna, prot = filter_pair(q, *original, dec, cfg["isotypes"])
    check_donor_counts(q, dec.get("donor_justifications"), rna.obs_names)
    rna.obs.to_csv(q / "obs.csv", index=False)
    write_pair(canon, rna, prot)
    gate = d / "filtered_design.json"
    design_gate(gate, cfg, canon, q / "obs.csv")
    matrices = []
    for p in [raw, *([d / cfg["background"]] if cfg["background"] else []), canon]:
        matrices.append({"path": p.relative_to(run).as_posix(), "scale": "raw counts", "canonical": p == canon,
                         "format": p.suffix[1:], "sha256": sha256(p),
                         "permitted_use": "donor pseudobulk and QC" if p == canon else "source replay"})
    if prot is not None:
        matrices[-1].update(container_keys=["rna", "prot"], permitted_use=["donor pseudobulk", "ADT and WNN"])
    save(q / "matrix_registry.json", {"modality": mod, "unit_level": "cell", "unit_col": "donor",
                                      "matrices": matrices})
    save(q / "qc_thresholds.json", dec["filter"])
    threshold = q / "threshold_gate.json"
    # Every check on the decision and inputs passes before the one-time rule lock, so a rejected
    # decision can be corrected and approved again.
    integrity.register(run, "cell", dec["filter"])
    inputs = q / "model_inputs"
    inputs.mkdir()
    groups, skipped = pseudobulk(rna, cfg, inputs)
    integrity.declare_cell(run, raw, canon, original, rna, groups, skipped, multi=False)
    validate(threshold, "--thresholds-json", q / "qc_thresholds.json")
    paths = [q / name for name in ("matrix_registry.json", "qc_decision.json", "qc_empirical.json",
                                    "filter_audit.csv", "obs.csv")]
    paths += [d / "manifest.json", run / "execution_plan.json", canon, d / "sc_config.json"]
    paths += [q / name for name in load(q / "qc_empirical.json")["evidence_sha256"]]
    bind(threshold, {p.name: p for p in paths})
    gate.replace(d / "design_gate.json")
    preflight(run, "stage2")


def pseudobulk(rna, cfg, out):
    """Sum raw RNA within each observed donor and type. Never fill absent donor profiles with zeros."""
    terms = ["batch"] if cfg["batch"] else []
    groups, skipped = [], {}
    for kind, frame in rna.obs.groupby("cell_type", sort=True, observed=True):
        by = frame.groupby("donor", sort=True, observed=True)
        meta = by[["condition", *terms]].first()
        fit = None
        if meta.condition.nunique() == 2:
            fit = fit_design(meta.to_dict("records"), "condition", terms, **cfg["contrast"])
        if not fit or fit["errors"] or meta.condition.value_counts().min() < 2:
            skipped[kind] = {"donors": len(meta), "reason": "need full rank and two donors per condition"}
            continue
        rows = [np.asarray(rna.X[rna.obs_names.get_indexer(by.groups[key])].sum(axis=0)).ravel()
                for key in meta.index]
        counts = pd.DataFrame(rows, index=meta.index, columns=rna.var_names)
        counts = counts.loc[:, counts.sum(axis=0) > 0]
        require((counts.sum(axis=1) > 0).all(), "Empty pseudobulk library")
        tag = f"pb_{len(groups):03d}"
        folder = out / tag
        folder.mkdir(exist_ok=True)
        counts.T.to_csv(folder / "counts.csv", index_label="feature_id")
        meta.assign(n_cells=by.size()).to_csv(folder / "donors.csv")
        groups.append((tag, kind, counts, meta, fit["residual_df"]))
    require(groups, "No cell type has a replicated full-rank donor design with residual df")
    return groups, skipped


def fit_rna(group, cfg, out):
    from pydeseq2.dds import DeseqDataSet
    from pydeseq2.ds import DeseqStats
    tag, kind, counts, meta, df = group
    design = "~ batch + condition" if cfg["batch"] and meta.batch.nunique() > 1 else "~ condition"
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        model = DeseqDataSet(counts=counts, metadata=meta, design=design, refit_cooks=False,
                             size_factors_fit_type="poscounts", n_cpus=1, quiet=True)
        matrix = model.obsm["design_matrix"]
        require(matrix.shape == (len(meta), len(meta)-df) and np.linalg.matrix_rank(matrix) == matrix.shape[1],
                "PyDESeq2 donor design differs from gate")
        model.deseq2()
        stats = DeseqStats(model, contrast=["condition", cfg["contrast"]["numerator"],
                                            cfg["contrast"]["denominator"]],
                           independent_filter=False, n_cpus=1, quiet=True)
        stats.summary()
    de = stats.results_df.rename_axis("feature_id")
    alt = pd.read_csv(out / tag / "edgeR.csv", dtype={"feature_id": str}, keep_default_na=False).set_index("feature_id")
    require(de.index.equals(alt.index) and (alt.residual_df == df).all(), "edgeR feature or df mismatch")
    for table in (de, alt):
        valid = table.pvalue.dropna()
        require(len(valid) and valid.between(0, 1).all() and table.padj.isna().equals(table.pvalue.isna())
                and np.isfinite(table.loc[valid.index, "log2FoldChange"]).all(), "Invalid estimates or p-values")
        np.testing.assert_allclose(table.loc[valid.index, "padj"], false_discovery_control(valid), rtol=1e-8, atol=1e-15)
    result = de.join(alt.drop(columns="residual_df").add_prefix("edgeR_"))
    result.insert(0, "cell_type", kind)
    return result.assign(n_donors=len(meta), residual_df=df).reset_index(), [str(w.message)[:500] for w in caught]


def run_r(run, cfg, groups, rna, prot):
    with tempfile.TemporaryDirectory(dir=run) as tmp:
        tmp = Path(tmp)
        if prot is not None:
            save(tmp / "ids.json", {"cells": rna.obs_names.tolist(), "proteins": prot.var_names.tolist()})
            mmwrite(tmp / "rna.mtx", rna.X.T, symmetry="general")
            mmwrite(tmp / "adt.mtx", prot.X.T, symmetry="general")
            if cfg["background"]:
                bg = background(run / D / cfg["background"], prot, filtered=True)
                mmwrite(tmp / "bg.mtx", bg.X.T, symmetry="general")
        p = subprocess.run(["Rscript", "--vanilla", "04_results/scripts/model.R", ROOT / ".geo-qc/R-library",
                            tmp, *(g[0] for g in groups)], cwd=run, text=True, capture_output=True)
        require(not p.returncode, f"R fit failed\n{p.stdout}\n{p.stderr}")
        (run / OUT / "R_log.txt").write_text(p.stdout + p.stderr)
        return p.stderr.strip().splitlines()


def export_views(run, cfg, groups, obs, canonical):
    """Reviewed donor-level views for Stage 3, one folder per pseudobulk group. Written before Gate A.

    Only donors observed for that cell type appear. Counts, DE tables and the cell-level registry stay as they are."""
    def ref(path):
        return {"path": path.relative_to(run).as_posix(), "sha256": sha256(path)}

    adt = None
    if cfg["modality"] == "citeseq":
        adt = pd.read_csv(run / OUT / "adt_normalized.csv", dtype={"cell_id": str}, keep_default_na=False,
                          float_precision="round_trip").set_index("cell_id")
        require(adt.index.equals(pd.Index(obs.cell_id)) and not set(adt) & set(cfg["isotypes"] or [])
                and np.isfinite(adt.to_numpy(float)).all(), "Invalid normalized ADT table")
    for tag, kind, counts, meta, _ in groups:
        folder = run / VIEW_ROOT / tag
        folder.mkdir(parents=True)
        donors = check_ids(meta.index.tolist(), "donor IDs")
        cells = obs[obs.cell_type == kind]
        ledger = meta.reset_index().assign(cell_type=kind, n_cells=cells.groupby("donor").size()[donors].to_numpy())
        ledger.insert(0, "sample_id", donors)
        ledger.to_csv(folder / "donors.csv", index=False)
        cpm = counts.div(counts.sum(axis=1), axis=0) * 1e6
        views = {"rna": ("sum", "log2_1p_cpm", np.log2(1 + cpm), run / OUT / tag / "counts.csv", [])}
        if adt is not None:
            mean = adt.loc[cells.cell_id].groupby(cells.donor.to_numpy()).mean().loc[donors]
            views["adt"] = ("mean", "dsb" if cfg["background"] else "clr", mean, run / OUT / "adt_normalized.csv",
                            cfg["isotypes"] or [])
        for assay, (aggregation, scale, table, source, controls) in views.items():
            table.T.to_csv(folder / f"{assay}.csv", index_label="feature_id")
            descriptor = folder / f"{assay}.view.json"
            save(descriptor, {
                "schema_version": "1.0", "modality": cfg["modality"], "assay": assay, "unit_level": "donor",
                "unit_column": "donor", "cell_type": kind, "group_id": tag, "aggregation": aggregation,
                "scale": scale, "normalization": NORMALIZATION[scale], "matrix": ref(folder / f"{assay}.csv"),
                "metadata": ref(folder / "donors.csv"), "canonical": {k: canonical[k] for k in ("path", "sha256")},
                "source": ref(source), "observations": ref(run / Q / "obs.csv"), "donor_ids": donors,
                "n_donors": len(donors), "n_features": table.shape[1],
                "donor_axis_sha256": axis_sha256(donors, "donor IDs"),
                "feature_axis_sha256": axis_sha256(table.columns.tolist(), "feature IDs"),
                "membership_sha256": membership_sha256(zip(cells.donor, cells.cell_type, cells.cell_id)),
                "excluded_controls": controls})
            # The check every Stage 3 reader runs, recomputed from the files on disk.
            check_donor_view(run, descriptor.relative_to(run).as_posix())


def claims(de):
    top = de.dropna(subset=["padj", "lfcSE"]).assign(magnitude=de.log2FoldChange.abs())
    return top.sort_values(["padj", "magnitude", "cell_type", "feature_id"],
                           ascending=[True, False, True, True]).head(6)[
        ["cell_type", "feature_id", "log2FoldChange", "lfcSE", "padj", "edgeR_log2FoldChange", "edgeR_padj"]]


def model(run):
    with integrity.attempt(run):
        _model(run)
    d, out = run / D, run / OUT
    proposal = run / REV / "stage2_proposal.md"
    integrity.disclose(run, proposal)
    refs = {f"model/{p.relative_to(out)}": p for p in sorted(out.rglob("*")) if p.is_file()}
    bind(d / "design_gate.json", {**refs, "proposal": proposal})
    preflight(run, "gate_a")


def _model(run):
    q, d, out = run / Q, run / D, run / OUT
    preflight(run, "stage2")
    blockers = load_tier_a_blockers(run, "stage2", [])
    require(not blockers, f"Stale evidence {blockers}")
    cfg, dec = decision(run)
    mod = cfg["modality"]
    path = q / ("filtered" + FORMATS[mod])
    registry = load(q / "matrix_registry.json")
    design = load(d / "design_gate.json")
    require([m["path"] for m in registry["matrices"] if m.get("canonical")] == [str(path.relative_to(run))]
            and (registry["modality"], registry["unit_col"], registry["unit_level"]) == (mod, "donor", "cell")
            and load(q / "qc_thresholds.json") == dec["filter"], "Registry or thresholds differ from approval")
    with tempfile.NamedTemporaryFile(dir=d) as tmp:
        repeat = design_gate(Path(tmp.name), cfg, path, q / "obs.csv")
    require(all(design[k] == v for k, v in repeat.items() if k != "inputs")
            and all(design["inputs"][k] == v for k, v in repeat["inputs"].items()),
            "Filtered design or donor residual_df changed")
    proposal = run / REV / "stage2_proposal.md"
    require(not proposal.exists(), "Already modeled. Use a fresh run for a different fit")
    rna, prot = read_pair(path)
    require(rna.obs.to_csv(index=False) == (q / "obs.csv").read_text(), "Filtered obs mismatch")
    scripts = out / "scripts"
    scripts.mkdir(exist_ok=True)
    for name in ("run_sc.py", "sc_report.py", "validate_design.py", "stage_preflight.py", "agent_events.py",
                 "run_critic.py", "visual_gate.py", "gate_verify.py", "validate_integration.py"):
        shutil.copy2(ROOT / "scripts" / name, scripts)
    for name in ("sc_qc.py", "model.R"):
        shutil.copy2(STUDY / name, scripts)
    groups, skipped = pseudobulk(rna, cfg, out)
    integrity.verify_pseudobulk(run)
    notes = run_r(run, cfg, groups, rna, prot)
    frames, fits = [], {}
    for group in groups:
        tag, kind, counts, meta, df = group
        result, messages = fit_rna(group, cfg, out)
        notes.extend(messages)
        frames.append(result)
        fits[kind] = {"folder": tag, "donors": len(meta), "residual_df": df, "features": len(result),
                      "donors_per_condition": meta.condition.value_counts().to_dict(),
                      "same_direction": int((np.sign(result.log2FoldChange) == np.sign(result.edgeR_log2FoldChange)).sum())}
    de = pd.concat(frames, ignore_index=True)
    de.to_csv(out / DE, index=False)
    claims(de).to_csv(out / "claims_table.csv", index=False)
    minimum = int(de.residual_df.min())
    caveat = ""
    if (small_sample_reasons(run, design) or minimum <= 3
            or any(min(v["donors_per_condition"].values()) <= 2 for v in fits.values())
            or any("residual degrees of freedom" in s for s in notes)):
        caveat = (f"Small-sample caveat. The filtered donor design has {design['residual_df']} residual degrees "
                  f"of freedom. The minimum per cell type is {minimum}. Treat effect sizes and FDR as provisional.")
    adt = ""
    if prot is not None:
        adt = ("dsb estimated ambient and cell-specific noise using matched empty droplets and two-cluster k-means."
               if cfg["background"] else "CLR fallback. No empty droplets were supplied. Ambient ADT background remains uncorrected.")
        if cfg["background"] and not cfg["isotypes"]:
            adt += " No isotype controls were supplied."
        adt += " Seurat 5.2.1 WNN uses RNA and non-control ADT PCs for neighborhoods only."
    contrast = [design["numerator"], design["denominator"]]
    save(out / "runtime.json", {"model_warnings": list(dict.fromkeys(notes)), "contrast": contrast,
         "engine": "PyDESeq2 Wald and edgeR QL", "seed": SEED, "python": sys.version,
         "versions": {p: version(p) for p in ("scanpy", "mudata", "anndata", "pydeseq2", "numpy", "pandas")},
         "R": (out / "R_session.txt").read_text()})
    save(out / "analysis_summary.json", {"modality": mod, "contrast": contrast, "fits": fits, "skipped": skipped,
         "cells": rna.n_obs, "biological_units_per_condition": design["biological_units_per_condition"],
         "residual_df": design["residual_df"], "caveat": caveat, "adt": adt})
    export_views(run, cfg, groups, rna.obs, next(m for m in registry["matrices"] if m.get("canonical")))
    proposal.write_text(
        f"# {cfg['accession']} | {mod}\n\n{cfg['question']}\n\n{contrast[0]} versus {contrast[1]}. "
        f"Retained {rna.n_obs} cells from {design['biological_units']} donors. "
        f"QC rationale in 02_qc_and_prep/qc_decision.json. Donor exceptions {dec.get('donor_justifications', {})}. "
        "Unscored cells are excluded. Cell labels are supplied by the study.\n\n"
        "Raw RNA sums per donor within each type. Batch is included when supplied and variable. "
        "PyDESeq2 Wald tests use positive-count size factors. edgeR TMM quasi-likelihood is a sensitivity check. "
        "BH separately within each type and method over available p-values. No across-type FDR guarantee. "
        "The six highest ranked estimates by primary adjusted p-value and absolute effect are numerical examples. "
        f"See 04_results/differential_expression.csv and runtime.json.\n\n{adt}\n\n"
        "Donor-level views for a later matched integration are in 04_results/integration_views, one folder per "
        "fitted cell type. RNA is log2(1 + CPM) of the pseudobulk sums. ADT, when measured, is the mean normalized "
        "non-control signal per donor. Donors without cells of a type have no profile there.\n\n"
        f"Fitted donor designs {fits}\n\nSkipped {skipped}\n\n{caveat}\n")


def critic(run, *args):
    result = subprocess.run([sys.executable, "-B", "scripts/run_critic.py", "--stage", "stage2",
                             "--run-dir", str(run), *args], cwd=ROOT, text=True, capture_output=True)
    require(result.returncode == 0, result.stderr or result.stdout)


def handoff(run, fixture=False):
    cfg, _ = decision(run)
    require(fixture == cfg.get("fixture", False), "Fixture and production modes differ")
    critic(run, "--verify-approved", *(["--fixture"] if fixture else []))
    gate = verify_gate(run, "stage2", fixture=fixture, project_root=ROOT)
    preflight(run, "stage5", fixture)
    for src in (Path(__file__), ROOT / "scripts/sc_report.py"):
        require(sha256(src) == sha256(run / OUT / "scripts" / src.name), "Handoff code changed after modeling")
    de = pd.read_csv(run / OUT / DE, dtype={"cell_type": str, "feature_id": str}, float_precision="round_trip")
    require(not de.duplicated(["cell_type", "feature_id"]).any()
            and claims(de).to_csv(index=False) == (run / OUT / "claims_table.csv").read_text(),
            "Claims differ from the ranked DE estimates")
    from sc_report import package
    package(run, cfg, gate)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--self-test", action="store_true")
    parser.add_argument("--keep-test-dir", type=Path)
    sub = parser.add_subparsers(dest="command")
    roles = {"prepare": "gatekeeper-scout", "approve-qc": "qc-analyst",
             "model": "stat-modeler", "handoff": "handoff-compiler"}
    for name in roles:
        cmd = sub.add_parser(name)
        cmd.add_argument("--run-dir", type=Path, required=True)
        if name == "prepare":
            cmd.add_argument("--source", type=Path, required=True)
            cmd.add_argument("--config", type=Path, required=True)
            cmd.add_argument("--background", type=Path)
        if name == "handoff":
            cmd.add_argument("--fixture", action="store_true", help="Allow TEST_PASS for a fixture study only")
    args = parser.parse_args()
    if args.self_test and not args.command:
        from synthetic import exercise
        from test_anchors import isolated_anchors
        with isolated_anchors():
            if args.keep_test_dir:
                args.keep_test_dir.mkdir(parents=True)
                exercise(args.keep_test_dir.resolve())
            else:
                with tempfile.TemporaryDirectory(prefix="sc-test-") as tmp:
                    exercise(Path(tmp))
            return
    if not args.command or args.self_test or args.keep_test_dir:
        parser.error("Choose a phase or --self-test")
    run = args.run_dir.resolve()
    if args.command == "prepare":
        run.mkdir(parents=True)
    require(run.is_dir() and not (run / "final_handoff").exists(), "Missing run or already packaged")
    role = roles[args.command]
    event(run, role, "start", args.command)
    try:
        if args.command == "prepare":
            prepare(run, args)
        elif args.command == "approve-qc":
            approve(run)
        elif args.command == "model":
            model(run)
        else:
            handoff(run, args.fixture)
    except Exception:
        event(run, role, "blocked", args.command)
        raise
    event(run, role, "done", args.command)


if __name__ == "__main__":
    main()
