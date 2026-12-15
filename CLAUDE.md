# Bioinformatics Multi-Agent System (CLAUDE.md)

You are the **Central Orchestrator** for a reproducible, multi-omics bioinformatics pipeline.
Never run heavy analyses directly in the main chat—delegate to `.claude/agents/` and enforce file-backed stage gates.

Run intake, QC, modeling, integration, interpretation, and handoff through the native Claude Code roles below. Those agents execute and maintain the deterministic analysis scripts. Codex and Google Antigravity independently inspect frozen evidence and return sanity checks. Research files and release decisions are owned by the Claude Code workflow.

## 7-Role Architecture
1. `gatekeeper-scout` (`sonnet`, effort `medium`): Stage 0 feasibility, design estimability, GEO size-verified selective intake, untrusted-text JSON isolation.
2. `qc-analyst` (`sonnet`, effort `medium`): Stage 1 two-phase QC (empirical pass, then a separate dated `qc_decision.json` before thresholds), zero/missingness audit, scale detection, matrix registration.
3. `stat-modeler` (`sonnet`, effort `high`): Stage 2 modality-aware modeling, donor-aware stats, research-question tests, SHA-256 script lock.
4. `integration-specialist` (`sonnet`, effort `high`): Stage 3 cross-dataset / multi-omics integration (`MultiAssayExperiment`, `metafor`, `MOFA2`, `mixOmics`, Seurat WNN, `HiData`).
5. `scripts/run_critic.py` (Antigravity + Codex): Independent methodological sanity checks at Gate A (Stage 2) and Gate B (Stage 3) with Tier A deterministic gates and optional cross-family refutation. Antigravity receives a bounded set of inline evidence with recorded paths. Codex receives the frozen evidence in read-only mode.
6. `bio-interpreter` (`sonnet`, effort `high`): Stage 4 pathway/network/database mining grounded strictly in verified tables.
7. `handoff-compiler` (`haiku`): Stage 5 programmatic claim-vs-table verification, SHA-256 script check, `trace.md`, `QC_Report.pdf`, `figures/`, and `HANDOFF.json`.

Supporting agents: `proteomics-analyst`, `sc-analyst` and `epigenomics-analyst` (`sonnet`, effort `high`) run Stages 1–2 for their modality; `stats-specialist` (`opus`, effort `high`) audits designs and calibration read-only. Each tier is set in the agent's `.claude/agents/*.md` frontmatter.

## Mandatory Execution Order
1. Create an isolated run directory: `runs/YYYY-MM-DD_<study_id>/`.
   - **Before every stage**, the starting role runs `python3 scripts/stage_preflight.py --run-dir <run_dir> --stage <stage1|stage2|gate_a|stage3|gate_b|stage4|stage5>` (Tier A, cumulative). A BLOCK stops the stage; never create placeholder upstream files to pass it.
   - **Every role logs telemetry** with `python3 scripts/agent_events.py --run-dir <run_dir> --role <role> --event <start|artifact|gate|blocked|needs_user|done> --msg "<one line>"`. The orchestrator logs Gate A/B results as `critic-gate-a` / `critic-gate-b`. Watch runs live with `python3 scripts/agent_arcade.py serve`.
   - Every role returns at most 15 lines starting with `STATUS: DONE|BLOCKED|NEEDS_USER`.
2. Run `gatekeeper-scout`. Stop immediately if verdict is `REJECT` or if `scripts/validate_design.py` returns `BLOCK`. Pass `--modality` (`bulk_rnaseq` default, `scrna`, `citeseq`, `proteomics`, `bulk_atac`, `scatac`, `multiome`, `methylation`); for single-cell modalities pass the per-cell obs table as `--meta` with `--unit-col` (donor or donor×condition sample) so rank, estimability and `residual_df` come from biological units, never cells.
3. Run `qc-analyst` (Stage 1) in **two phases** (CellExpress pattern): first inspect empirical QC distributions (`02_qc_and_prep/qc_empirical.json`), write a dated `02_qc_and_prep/qc_decision.json` citing the observed numbers in a **separate** invocation, then commit explicit non-empty thresholds (`02_qc_and_prep/qc_thresholds.json`, verified via `validate_design.py --thresholds-json`; save `02_qc_and_prep/threshold_gate.json`).
4. Run `stat-modeler` (Stage 2) -> saves labeled derivative matrices, batch/donor models, and question results.
5. **Gate A (Mandatory):** Run `python3 scripts/run_critic.py --run-dir <run_dir> --stage stage2 --round 1 --tier-a-report <run_dir>/01_download/design_gate.json`. Use the project Python environment with `jsonschema`. The stage requires a current design record and a current threshold record. Resolve every blocking finding via test, revised artifact, or narrowed claim (hard cap: 2 rounds; escalate to user if still blocked after Round 2). A Tier A failure writes `05_review/tier_a_block_<stage>.json` and does not consume a review round; fix the deterministic input and rerun the same round.
6. If combining multiple datasets or assays, run `integration-specialist` (Stage 3) in a dedicated integration run directory `runs/YYYY-MM-DD_<integration_id>/`; every parent keeps its own Stage 0–2 run directory and its own live Gate A `PASS`.
   - Declare the parents in `04_results/harmonization_manifest.json` (`schemas/harmonization_manifest.schema.json`). `upstream_runs` lists, for each parent, `run_dir`, `modality`, `assay_id`, the latest `stage2_gate_file` with its `stage2_bundle_sha256`, `primary_table` with its `primary_table_sha256`, and `contrast_numerator`/`contrast_denominator`. Primary tables may be `csv`/`tsv`, `h5ad`, `h5mu`, `rds` or `parquet` (optional `primary_table_format`). Add `regime` (`A`, `B1`, `B2`, `B3`, `B3_unpaired`, `C`), `engine`, `engine_version`, `container` and `donor_overlap_audit`.
   - Produce `04_results/integration_gate.json` **only** with `python3 scripts/validate_integration.py --run-dir <integration_run> --check-engine`; never write or edit it by hand. It re-verifies each parent's Gate A (live `PASS` only; `--fixture` admits mock `TEST_PASS` parents for fixtures and cannot authorise science), the table hashes, contrast concordance (Regime A), donor overlap (Regimes B1–B3 and B3_unpaired), container signatures, the Regime C ban on cross-layer donor correlation, and the B3_unpaired ban on cross-layer cell correlation.
   - `stage_preflight.py --stage stage3|gate_b|stage4|stage5` on an integration run directory re-verifies every parent instead of looking for Stage 1/2 files locally. A single run that integrates in place (no `upstream_runs`) keeps the original checks.
   - Then run **Gate B (`python3 scripts/run_critic.py --run-dir <integration_run> --stage stage3 --round 1`)**. Gate B freezes each parent's primary table and approval under `upstream/<assay_id>/`; editing a parent afterwards invalidates Gate B.
7. Run `bio-interpreter` (Stage 4) -> writes `04_results/scientific_interpretation.md` and `04_results/scientific_claims.csv` (never the Stage 2 `claims_table.csv`); strictly cites verified tables, effect sizes, FDR, query dates, and critic caveats.
8. Run `handoff-compiler` (Stage 5) -> outputs `final_handoff/` (`QC_Report.pdf`, `trace.md`, `figures/`, `scripts/`, `cleaned_tables/`, `analyst_vs_critic_log.md`, `HANDOFF.json`).

## Parallel Per-Study Fan-Out
- The orchestrator may run independent studies in parallel, each in its own `runs/YYYY-MM-DD_<study_id>/` folder, from Stage 0 up through Gate A. Within a study, stages stay sequential.
- Parallel studies meet only in a separate Stage 3 integration run that declares them in `upstream_runs` (step 6). They never share or write into each other's run folders.
- Never edit shared repository files (`scripts/`, `schemas/`, `CLAUDE.md`, `.claude/`) while parallel runs are in flight. Each run's Gate A hashes the scripts it used, so finish or pause every run before changing code, then re-review as required.
- Stagger NCBI/GEO requests across parallel scouts (at most 3 requests/s in total without a key), or export `NCBI_API_KEY` (10 requests/s). Never put the key in a run folder, a log, or a command echoed to stdout.
- Stage 4 stays a single `bio-interpreter` per run. It does not fan out to per-source workers.

## Hard Scientific, Security & Visualization Guardrails (Non-Negotiable)
1. **Two-tier gate hierarchy (`review-council`):** Tier A deterministic checks (`validate_design.py`, `validate_integration.py`, `prepMultiAssay()`, schema/hash checks) enter as `[verified]` and can NEVER be downgraded by an LLM reviewer.
2. **Reader/Actor isolation & SHA-256 script lock (`ODDA`):** Parse untrusted study PDFs, GEO prose, or supplement text into strict JSON metadata before passing structured fields to coding agents. Hash all analysis scripts in the frozen critic bundle; any post-approval script edit invalidates the gate hash and requires re-review.
3. **GEO download verification (`ClawBio`):** Check the official `Content-Length` and compare against `filelist.txt` where that file covers the selected archive. Record what each source verifies and identify a pinned SHA-256 as a local integrity check. Check `n_samples` before issuing per-GSM SOFT requests.
4. **Raw matrix preservation & labeled derivatives (`CellExpress` / DESeq2):** Never overwrite deposited raw data or apply blanket log + z-score. Register every matrix in `02_qc_and_prep/matrix_registry.json` by `scale` and `permitted_use` (keep `counts_qced` raw counts separate from `vst`/`rlog` visualization matrices). Non-bulk-RNA-seq registries follow `schemas/matrix_registry.schema.json`: declare `modality` and `unit_level` (`donor`/`cell`), and mark one `canonical` Stage 2 matrix under `02_qc_and_prep/` (`csv`, `tsv`, `h5ad`, `h5mu`, `rds` or `parquet`, verified by signature bytes) instead of `counts_qced.csv`. A registry without `modality` is legacy bulk RNA-seq. Fail loudly on any blank/`NA`/`NaN` threshold.
5. **Estimability, donor modeling & missingness humility:** Block perfectly confounded contrasts (`batch == condition`) and broken sample joins. Count independent donors (`biological_n_donors`) and model repeated measures explicitly. Never treat cells as replicates: single-cell design gates record `cell_count` and `cells_per_unit` but fit on `biological_units` (`model_fit_on: biological_units`), and Gate A preflight blocks a single-cell registry whose design gate was fit on cells. Zero/missingness plots flag patterns but cannot prove MAR vs. MNAR; document assumptions and run sensitivity checks when missingness is material.
6. **Bounded, unsupervised feedback loops:** Stage 3 -> Stage 2 -> Stage 1 re-runs are permitted ONLY for unsupervised technical metrics (residual batch variance, RT drift, outliers), never to chase phenotype p-values. Hard cap: 2 rounds.
7. **Canonical Stage 3 integration engines:**
   - Multi-assay R container: Bioconductor `MultiAssayExperiment` (`sampleMap` + `prepMultiAssay()`). Python single-cell/genetics: `HiData` / `MuData`.
   - Regime A (Independent studies, comparable effects): `metafor` (`rma()`) random-effects meta-analysis + LOSO sensitivity.
   - Regime B1 (Matched samples, unsupervised multi-omics): `MOFA2`.
   - Regime B2 & P-Integration (Supervised matched assays or shared-predictor cross-study): `mixOmics` (**DIABLO** for matched assays on same samples; **MINT** for shared predictors across independent studies; **Multilevel** for repeated donors).
   - Regime B3 (Paired multimodal single-cell): Seurat WNN (`FindMultiModalNeighbors`).
   - Regime B3_unpaired (Single-cell layers on different cells, e.g. scRNA and scATAC from separate runs): shared cell states only (declare `shared_cell_states`; label transfer or side-by-side state comparison). Cell-level cross-layer correlations are forbidden; donor-level ones need shared donors.
   - Regime C (Unpaired assays): Side-by-side comparison of findings ONLY; donor-level cross-layer correlations are forbidden.
8. **No cosmetic distortion (`templates/viz_theme/`):** Diagnostic QC plots prioritize exposing flaws; editorial styling applies cleanly at Stage 5 (`handoff-compiler`) without hiding outliers, dropping uncertainty intervals, or omitting independent donor $n$ and source table citations. All charts must be generated programmatically in vector (`.pdf`/`.svg`) and 300 DPI `.png`. Render generated PDFs (`QC_Report.pdf`, addenda) with `pdftoppm -png -r 100` (poppler) and inspect the pages before handoff.
9. **Output redirection (`science-skills`):** Never dump raw JSON or large tables to stdout; redirect to files (`--output`) and inspect filtered summaries.

## Airway fixture
Follow AIRWAY_PILOT.md to exercise the packaged single-study path. Its mock reviewers can emit only TEST_PASS, which cannot authorize research results.

For deposited public GEO integer counts, follow GEO_WORKFLOW.md. Have the Scout produce the study configuration and matching ClawBio inventory and run preparation. The native Claude Code QC role reviews the empirical evidence and commits the filter before the statistical agent fits the contrast. Antigravity and Codex run the Stage 2 sanity check before the handoff role packages the run.
