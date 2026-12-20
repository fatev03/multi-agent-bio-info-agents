#!/usr/bin/env python3
"""Wave 3A scATAC and paired RNA/ATAC. See .claude/agents/multiome-analyst.md."""
import argparse
from datetime import datetime, timezone
from importlib.metadata import version
import os
from pathlib import Path
import re
import shutil
import sys
import tempfile

import data_forensics as integrity

from agent_events import append as event
from run_critic import load_tier_a_blockers, verify_gate
# Reuse Wave 2A's read-only Wave 0 adapters, including MuData user-block intake.
from run_sc import D, Q, OUT, REV, ROOT, bind, critic, design_gate, load, preflight, save, validate
from stage_preflight import mtime, small_sample_reasons
from validate_design import sha256

STUDY = ROOT / "studies/multiome"
sys.path.insert(0, str(STUDY))
from chromatin import empirical, filter_pair, read_pair, require, write_pair
from multiome_models import PEAK_ONLY, SEED, lsi, pseudobulk, results, run_r

FORMATS = {"scatac": ".h5ad", "multiome": ".h5mu"}
CONFIG = "multiome_config.json"
DESIGN = "design_gate.json"
EMP = "qc_empirical.json"
DEC = "qc_decision.json"
REG = "matrix_registry.json"


def prepare(run, source, config):
    cfg = load(config)
    mod = cfg["modality"]
    require(mod in FORMATS and source.suffix == FORMATS[mod], "Source and modality differ")
    require(re.fullmatch(r"[A-Za-z0-9._-]+", cfg["accession"]) and cfg["question"].strip()
            and type(cfg["ncbi_taxon_id"]) is int and cfg["ncbi_taxon_id"] > 0
            and type(cfg.get("fixture", False)) is bool, "Invalid study identity")
    d, q = run / D, run / Q
    for folder in (d, q, run / OUT, run / REV):
        folder.mkdir()
    raw = d / ("source" + source.suffix)
    shutil.copyfile(source, raw)
    if "sha256" in cfg:
        require(cfg["sha256"] == sha256(raw), "Source hash mismatch")
    integrity.preregister(run, "cell", cfg.get("filter"), cfg.get("exclude_samples"))
    a, rna = read_pair(raw)
    obs = a.obs
    contrast = cfg["contrast"]
    require(set(contrast) == {"numerator", "denominator"} and len(set(contrast.values())) == 2
            and set(contrast.values()) == set(obs.condition), "Require exactly two contrast groups")
    cfg["batch"] = "batch" in obs
    save(d / CONFIG, cfg)
    obs.to_csv(d / "obs.csv", index=False)
    design = design_gate(d / DESIGN, cfg, raw, d / "obs.csv")
    samples = obs[["donor", "condition"] + (["batch"] if cfg["batch"] else [])].drop_duplicates()
    samples = samples.assign(sample_id=samples.donor)
    samples.to_csv(d / "samples.csv", index=False)
    save(d / "feasibility_report.json", {"verdict": "GO_WITH_CAVEATS", "question": cfg["question"],
         "biological_units_per_condition": design["biological_units_per_condition"]})
    save(d / "manifest.json", {"source_filename": source.name, "included": samples.to_dict("records"),
         "files": {p.name: sha256(p) for p in sorted(d.iterdir()) if p.name != DESIGN}})
    save(run / "execution_plan.json", {"assay_id": cfg["accession"], "ncbi_taxon_id": cfg["ncbi_taxon_id"],
         "modality": mod, "runner": "scripts/run_multiome.py", "fixture": cfg.get("fixture", False),
         "contrast": [design["numerator"], design["denominator"]]})
    preflight(run, "stage1")
    info = empirical(q, a, rna)
    info["evidence_sha256"] = {p.name: sha256(p) for p in sorted(q.iterdir())}
    info["manifest_sha256"] = sha256(d / "manifest.json")
    save(q / EMP, info)
    print("Record the dated QC decision after review in", q / DEC)


def decision(run):
    q, d = run / Q, run / D
    info, dec = load(q / EMP), load(q / DEC)
    require(info["manifest_sha256"] == sha256(d / "manifest.json"), "Intake manifest changed")
    for folder, refs in [(d, load(d / "manifest.json")["files"]), (q, info["evidence_sha256"])]:
        for name, digest in refs.items():
            require(Path(name).name == name and sha256(folder / name) == digest, f"Evidence changed {name}")
    ts = datetime.fromisoformat(dec["timestamp_utc"].replace("Z", "+00:00"))
    require(ts.tzinfo and mtime(q / EMP) < ts <= datetime.now(timezone.utc) and mtime(q / DEC) > mtime(q / EMP)
            and dec["empirical_sha256"] == sha256(q / EMP), "Decision must follow and identify empirical QC")
    require(isinstance(dec["reason"], str) and len(dec["reason"].strip()) >= 40, "Cite observed QC in reason")
    return load(d / CONFIG), dec["filter"]


def approve(run):
    q, d = run / Q, run / D
    threshold = q / "threshold_gate.json"
    require(not threshold.exists(), "Already approved")
    preflight(run, "stage1")
    cfg, f = decision(run)
    mod = cfg["modality"]
    raw, canon = d / ("source" + FORMATS[mod]), q / ("filtered" + FORMATS[mod])
    intake = load(d / DESIGN)["inputs"]
    require(intake["counts"]["sha256"] == sha256(raw) and intake["metadata"]["sha256"] == sha256(d / "obs.csv"),
            "Stale intake design")
    original = read_pair(raw)
    a, rna = filter_pair(q, *original, f)
    a.obs.to_csv(q / "obs.csv", index=False)
    write_pair(canon, a, rna)
    gate = d / "filtered_design.json"
    design_gate(gate, cfg, canon, q / "obs.csv")
    mats = []
    for p in (raw, canon):
        with p.open("rb") as stream:
            magic = stream.read(8).hex()
        mats.append({"path": p.relative_to(run).as_posix(), "scale": "raw counts", "canonical": p == canon,
                     "format": p.suffix[1:], "sha256": sha256(p), "magic_hex": magic,
                     "permitted_use": "donor pseudobulk and embeddings" if p == canon else "source replay"})
        if rna is not None:
            mats[-1]["container_keys"] = ["rna", "atac"]
    save(q / REG, {"modality": mod, "unit_level": "cell", "unit_col": "donor", "matrices": mats})
    save(q / "qc_thresholds.json", f)
    # Every check on the decision and inputs passes before the one-time rule lock, so a rejected
    # decision can be corrected and approved again.
    integrity.register(run, "cell", f)
    inputs = q / "model_inputs"
    inputs.mkdir()
    groups, skipped = pseudobulk(a, rna, cfg["contrast"]["numerator"], inputs)
    integrity.declare_cell(run, raw, canon, original, a, groups, skipped, multi=True)
    validate(threshold, "--thresholds-json", q / "qc_thresholds.json")
    paths = [q / name for name in (REG, DEC, EMP, "filter_audit.csv", "obs.csv")]
    paths += [d / "manifest.json", run / "execution_plan.json", canon, d / CONFIG]
    paths += [q / name for name in load(q / EMP)["evidence_sha256"]]
    bind(threshold, {p.name: p for p in paths})
    gate.replace(d / DESIGN)
    preflight(run, "stage2")


def sources():
    return [ROOT / "scripts" / name for name in ("run_multiome.py", "multiome_report.py", "run_sc.py",
            "validate_design.py", "stage_preflight.py", "run_critic.py", "visual_gate.py", "gate_verify.py",
            "agent_events.py")] + [
            STUDY / name for name in ("chromatin.py", "multiome_models.py", "model.R")] + [
            ROOT / "studies/single_cell/sc_qc.py"]


def model(run):
    with integrity.attempt(run):
        _model(run)
    d, out = run / D, run / OUT
    proposal = run / REV / "stage2_proposal.md"
    integrity.disclose(run, proposal)
    refs = {f"model/{p.relative_to(out)}": p for p in sorted(out.rglob("*")) if p.is_file()}
    bind(d / DESIGN, {**refs, "proposal": proposal})
    preflight(run, "gate_a")


def _model(run):
    q, d, out = run / Q, run / D, run / OUT
    preflight(run, "stage2")
    blockers = load_tier_a_blockers(run, "stage2", [])
    require(not blockers, f"Stale evidence {blockers}")
    cfg, f = decision(run)
    path = q / ("filtered" + FORMATS[cfg["modality"]])
    registry = load(q / REG)
    require([m["path"] for m in registry["matrices"] if m.get("canonical")] == [str(path.relative_to(run))]
            and registry["modality"] == cfg["modality"] and registry["unit_col"] == "donor"
            and load(q / "qc_thresholds.json") == f, "Registry or thresholds differ from approval")
    design = load(d / DESIGN)
    with tempfile.NamedTemporaryFile(dir=d) as tmp:
        repeat = design_gate(Path(tmp.name), cfg, path, q / "obs.csv")
    require(design == repeat, "Filtered design or donor residual_df changed")
    proposal = run / REV / "stage2_proposal.md"
    require(not proposal.exists() and integrity.fresh_output(run), "Use a fresh output directory")
    a, rna = read_pair(path)
    require(a.obs.to_csv(index=False) == (q / "obs.csv").read_text(), "Filtered obs mismatch")
    (out / "scripts").mkdir()
    for src in sources():
        shutil.copy2(src, out / "scripts" / src.name)
    excluded = lsi(a, out)
    groups, skipped = pseudobulk(a, rna, design["numerator"], out)
    integrity.verify_pseudobulk(run)
    wnn = run_r(ROOT, out, groups, a, rna)
    fits = results(out, groups, a, rna)
    if rna is None:
        # Wave 0 Gate A requires this filename even for a peak-only analysis.
        shutil.copyfile(out / "differential_accessibility.csv", out / "differential_expression.csv")
    emp = load(q / EMP)
    kept = {"cells": a.n_obs, "donors": design["biological_units"], "peaks": a.n_vars,
            "genes": rna.n_vars if rna is not None else 0}
    flow = {k: {"input": emp[k], "retained": n, "removed": emp[k]-n} for k, n in kept.items()}
    norm = ("TMM on supplied stable background bins. Stability is a study assumption."
            if "background_bins" in a.obsm else PEAK_ONLY)
    save(out / "model_attrition.json", {"flow": flow, "fits": fits, "skipped": skipped,
         "lsi_excluded": excluded, "wnn": wnn, "normalization": norm})
    contrast = [design["numerator"], design["denominator"]]
    save(out / "runtime.json", {"seed": SEED, "contrast": contrast, "python": sys.version,
         "versions": {p: version(p) for p in ("scanpy", "mudata", "anndata", "pydeseq2", "numpy",
                      "pandas", "scipy", "scikit-learn")}, "R": (out / "R_session.txt").read_text(),
         "model_warnings": (out / "R_log.txt").read_text().splitlines()})
    caveat = ""
    if small_sample_reasons(run, design) or any(v["residual_df"] <= 3 or
            min(v["donors_per_condition"].values()) <= 2 for v in fits.values()):
        caveat = "Small-sample caveat. Low donor replication makes dispersion and adjusted p-values provisional."
    paired = ("The differential_expression.csv compatibility copy contains only ATAC estimates."
              if rna is None else
              "RNA uses PyDESeq2 Wald tests with positive-count size factors, a mean dispersion trend "
              "and edgeR QL sensitivity. Seurat WNN uses RNA PCA and retained LSI for visualization only. "
              f"Weight collapse above 0.95 and mean weights {wnn}. "
              "Within 100 kb of each TSS, donor Spearman correlations are descriptive. Shared condition "
              "or batch effects can drive concordance. No regulatory direction is established.")
    save(out / "analysis_summary.json", dict(kept, fits=fits, skipped=skipped))
    proposal.write_text(
        f"# {cfg['accession']} | {cfg['modality']}\n\n{cfg['question']}\n\n"
        f"{contrast[0]} versus {contrast[1]}. Filtered donor residual df {design['residual_df']}. {caveat}\n\n"
        f"QC flow {flow}. See qc_decision.json and filter_audit.csv. Doublet scores supplied "
        f"{emp['doublet_scored']}. Excluded LSI components {excluded}.\n\n"
        "Raw sums per donor and annotated cell type, adjusted for variable batch. Withhold any feature "
        "with an empty fitted stratum. ATAC uses robust edgeR QL F-tests with limma-voom sensitivity. "
        f"{norm} {paired}\n\nBH within assay, cell type and method over available p-values. "
        "The six lowest primary adjusted p-values per assay are numerical examples only. "
        f"See 04_results/runtime.json for warnings.\n\nFits {fits}\n\nSkipped {skipped}\n")


def handoff(run, fixture=False):
    cfg, _ = decision(run)
    require(fixture == cfg.get("fixture", False), "Fixture and production modes differ")
    critic(run, "--verify-approved", *(["--fixture"] if fixture else []))
    gate = verify_gate(run, "stage2", fixture=fixture, project_root=ROOT)
    preflight(run, "stage5", fixture)
    for src in sources():
        require(sha256(src) == sha256(run / OUT / "scripts" / src.name), "Code changed since modeling")
    from multiome_report import package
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
        if name == "handoff":
            cmd.add_argument("--fixture", action="store_true")
    args = parser.parse_args()
    if args.self_test and not args.command:
        from multiome_fixture import exercise
        os.environ["PYTHONWARNINGS"] = "error"
        from test_anchors import isolated_anchors
        with isolated_anchors():
            if args.keep_test_dir:
                args.keep_test_dir.mkdir(parents=True)
                exercise(args.keep_test_dir.resolve())
            else:
                with tempfile.TemporaryDirectory(prefix="wave3a-") as tmp:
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
            prepare(run, args.source, args.config)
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
