# Public GEO bulk RNA-seq

This runner accepts one deposited gene-by-sample integer count table in CSV or TSV format, optionally gzip-compressed. It fits an additive PyDESeq2 condition contrast with optional categorical batch and donor fixed effects. The Scout checks that the deposit contains raw counts before writing the study configuration. FASTQ processing and models requiring continuous covariates, interactions, or random effects use a separate analysis procedure.

## Study configuration

Use `studies/GSE60450_luminal.json` as a working example. Record the GEO accession, the integer `ncbi_taxon_id` (required; written to `execution_plan.json`), scientific question, supplementary file name, locally verified SHA-256, separator, feature-ID column, and any annotation columns. List every matrix sample column verbatim and map it to a unique sample ID and GEO GSM accession. Record inclusion or exclusion with a reason. Included samples require a condition and an independent biological unit ID. Repeated biological units require donor blocking. Combine technical libraries before using the runner. Set the direction of the primary contrast, the minimum count filter, and any categorical batch adjustment in the configuration.

For a new study, use the Scout inventory to select the supplementary file. Record your first verified local copy with `shasum -a 256 /path/to/counts.tsv.gz`, then use that digest in the study configuration. The subsequent runner checks the hash against those pinned bytes.

## Running a study

From the project directory, ask the Claude Code Scout to inventory the GEO study and review the sample crosswalk. Preparation creates empirical QC and stops. The Claude Code QC role inspects the empirical evidence and explicitly approves the configured filter before the statistical agent fits the contrast. Once both independent reviews pass, the Claude Code handoff agent can package the run.

```sh
.venv/bin/python -B scripts/geo_scout.py --study GSE60450 --out runs/GSE60450_inventory
.venv/bin/python -B scripts/run_geo.py prepare --config studies/GSE60450_luminal.json \
  --geo-preflight runs/GSE60450_inventory --run-dir runs/GSE60450_analysis
.venv/bin/python -B scripts/run_geo.py approve-qc --run-dir runs/GSE60450_analysis \
  --reason 'Record the decision and cite the observed empirical QC here.'
.venv/bin/python -B scripts/run_geo.py model --run-dir runs/GSE60450_analysis
.venv/bin/python -B scripts/run_critic.py --stage stage2 --run-dir runs/GSE60450_analysis
.venv/bin/python -B scripts/run_geo.py handoff --run-dir runs/GSE60450_analysis
```

When GEO deposits only per-sample count files inside `GSE…_RAW.tar`, set `file.format` to `raw_tar` with `member_format` (`tsv`/`csv`), `feature_column`, optional `annotation_columns` and `count_column`, and give every sample row its tar `member` filename and pinned `member_sha256`. Preparation then checks the tar against the official Content-Length, requires every member to appear in GEO's `filelist.txt` with its exact byte count, rejects unlisted, missing, non-file or path-bearing members, verifies each member's SHA-256, requires one header, feature order and annotation across members, and copies the integer counts unchanged into the configured columns. `01_download/column_provenance.csv` maps every column to its member, byte count, SHA-256, library total and design fields; `python3 scripts/run_geo.py --self-test` exercises these checks offline.

Use `--source /path/to/counts.tsv.gz` to reuse a local archive with the configured SHA-256. With no source argument, preparation fetches the exact file listed in the matching ClawBio receipt. The manifest records the official Content-Length, the filelist check, and how the count archive was obtained. GEO's filelist sometimes covers only the raw tar and its members. An offline replay can supply the saved official response files with `--source-headers` and `--source-filelist`. Start each analysis in a fresh run directory. For a reviewer-requested amendment, retain the first review and record the evidence changes in the stage rebuttal before running round two. A failed deterministic (Tier A) check writes `05_review/tier_a_block_stage2.json` and does not consume a review round: fix the input and rerun round one. Rerunning `model` in the same run directory refreshes its outputs.

Each command ends with the same deterministic check the next agent runs (`scripts/stage_preflight.py`), saved under `<run>/.preflight/`: `prepare` writes the Stage 0 outputs (design gate on the selected matrix, feasibility report, `execution_plan.json`, registry) and must pass `stage1`; `approve-qc` records the dated decision and only then commits `qc_thresholds.json`, the threshold gate and `counts_qced.csv`, and must pass `stage2`; `model` must pass `gate_a`, and writes a small-sample caveat into the proposal when residual df ≤ 3 or any condition has ≤ 2 biological units.

The design gate also reads sequencing lanes from an explicit `lane` metadata column or from lane tokens such as `_L001_` or `Lane2` in the deposited column name (kept in `samples.csv` as `source_column`) or the sample ID. An undeclared lane that is aliased with the contrast blocks the design; lanes that cross the contrast give a warning to declare them as batch. The approved count rule is applied overall and again within the two compared groups (capped at their sample count), so a feature expressed only in groups outside the contrast is not fitted; `approve-qc` records both counts in `02_qc_and_prep/filter_audit.json`.

The model stage rechecks the dated QC decision, the exact source subset and count filter, and per-feature Benjamini–Hochberg eligibility and recalculation. The digest-bound audit and deterministic design and threshold checks are required before the live gate. The handoff command rechecks the approved hashes and includes the count table, audit, scripts, reviewer caveats, QC PDF, and a machine-readable index. Both critics are used only for review.

## Deeper QC and edgeR sensitivity

On Apple Silicon with R 4.3.2 and the existing Python environment, run `.venv/bin/python -B scripts/install_geo_qc.py` once. The R archive checksums and pinned UMAP dependencies are in `env/geo-qc/`. The installer uses a project-local library.

Add `--deep-qc` to `prepare`. The classifier-independent preflight plots include raw positive-count distributions, zero frequencies, read concentration, Pearson and Spearman sample correlations, sample distances, PCA, and fixed-seed UMAP. The QC agent reads these before approval. Record inspected QC artifact keys via `approve-qc --inspected <key>` and describe the observed decisions. The embeddings and correlation matrices use log2(1 + CPM) and are descriptive.

Under deep QC, the modeling phase also fits pinned edgeR with TMM and a robust quasi-likelihood test on the same samples, filtered features, design, and contrast. The comparison table tracks effect sizes, direction and significance across methods. `--baseline-run <run-folder-name>` optionally compares the primary output to an earlier run in the current project. Use the independent reviewers for the subsequent evidence check and Claude Code for handoff.

Each review round freezes the active `CLAUDE.md` and `.claude/learnings.md` in `05_review/policy_snapshot/<stage>_r<N>/`, and the approval hashes those copies. Later policy edits therefore do not invalidate an approval: `--verify-approved` prints a warning, and `--strict-current-policy` turns it into a failure. The handoff ships the reviewed policy copy. For approvals made before snapshots existed, `run_critic.py --backfill-policy-snapshot` restores a snapshot only from a file whose SHA-256 matches the approved manifest.

## Combining GEO runs (Stage 3)

To combine two or more reviewed GEO runs (independent cohorts, or another assay on the same donors), create a separate integration run directory such as `runs/2026-12-11_luminal_meta/` with `04_results/` and `05_review/`. Each GEO run stays where it is and keeps its own live Gate A `PASS`. The integration directory never contains copies of their Stage 1/2 files.

The integration specialist writes `04_results/harmonization_manifest.json` following `schemas/harmonization_manifest.schema.json`. For each GEO run, `upstream_runs` records:

- the run directory, relative to the project root
- `modality` (`bulk_rnaseq`) and an `assay_id`
- the latest `05_review/critic_gate_stage2_r<N>.json` and its `bundle_sha256`
- `primary_table` (`04_results/differential_expression.csv`, with columns `log2FoldChange` and `lfcSE`) and its SHA-256
- the contrast exactly as in that run's `01_download/design_gate.json`

The manifest also names the regime, engine and version, container, and the donor-overlap audit. Each Regime A parent also needs `contrast_binding` pointing at its versioned contrast-lock addendum (`01_download/harmonization_inputs/contrast_lock_addendum.json`), which binds every contrast to its approved table and SHA-256; the validator rejects a primary table the addendum does not bind as primary. When that table carries an `eligible` column, eligible rows must have a finite effect, positive finite SE, finite p-value and a unique feature ID, and ineligible rows must have an empty p-value. Before writing such tables, screen each gene with `scripts/nb_separation.py` on the fitted design (and again on every reduced design, such as leave-one-library-out refits): a direction that lowers only zero-count means while moving the contrast means the Wald result is not valid and must be withheld. Regime A additionally requires a structured `estimand` (target population, numerator and denominator populations, feature ID type, effect scale) at the manifest level and an identical one on every parent: matching contrast labels alone do not make two studies poolable. If a parent table holds rows with a finite effect and SE whose inference was withheld at Gate A (Cook's outliers, or ineligible rows in `04_results/fdr_audit.csv`), declare `row_eligibility: {"exclude_influence_flagged": true}` for that parent and drop those rows from the meta-analysis.

The integration gate is always generated, never written by hand:

```sh
.venv/bin/python -B scripts/validate_integration.py --run-dir runs/2026-12-11_luminal_meta --check-engine
.venv/bin/python -B scripts/stage_preflight.py --run-dir runs/2026-12-11_luminal_meta --stage gate_b
.venv/bin/python -B scripts/run_critic.py --run-dir runs/2026-12-11_luminal_meta --stage stage3 --round 1
```

The validator blocks a parent that does not verify: a mock `TEST_PASS`, a superseded round, or a table changed since Gate A. It also blocks:

- a Regime A meta-analysis whose contrasts point in different directions or whose cohorts share donors
- a Regime B1–B3 manifest whose declared donor overlap differs from the overlap in the parents' `samples.csv`
- any Regime C manifest that declares donor-level cross-layer correlation
- any Regime B3_unpaired manifest that lacks `shared_cell_states`, has a non-single-cell parent, or declares cell-level cross-layer correlation
- a primary table whose signature bytes do not match its declared or inferred format (`h5ad`/`h5mu` HDF5, `parquet` PAR1, `rds`)

Gate B freezes each parent's table and approval under `upstream/<assay_id>/`. Editing a parent after approval invalidates Gate B, and Stage 4 preflight then blocks.
