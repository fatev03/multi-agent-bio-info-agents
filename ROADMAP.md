# Platform roadmap

The next proof is a reviewed cross-study result. Each subsequent step has an
exit check. Advance an item only when its evidence exists. A synthetic
`TEST_PASS` never qualifies as a live approval.

| Status | Meaning |
|---|---|
| `DONE` | Implemented with a reproducible check or a recorded live result |
| `IN_FLIGHT` | Work has started and the exit check is still open |
| `NEXT` | First queued implementation |
| `PLANNED` | Ordered later work with a defined acceptance test |

## Verified baseline at `3c2b8ff`

| Status | Capability | Evidence to replay |
|---|---|---|
| DONE | Wave 0 · shared contracts | Design rank, estimability, biological units, dated QC, canonical matrix signatures and hashes, stage preflight, integration checks and independently reviewed Gate A/B evidence |
| DONE | Wave 1A · bulk proteomics | `run_proteomics.py` handles DIA-NN including Parquet and MaxQuant, retained-cohort QC, injection order, robust limma, MNAR sensitivity and attrition |
| DONE | Wave 1B · bulk epigenomics | `run_epigenomics.py` handles ATAC, ChIP, CUT&RUN and CUT&Tag, region QC, robust edgeR QL, voom and background normalization |
| DONE | Wave 2A · single-cell | `run_sc.py` handles scRNA and CITE-seq, donor-by-cell-type pseudobulk, PyDESeq2 and edgeR, ADT processing and WNN |
| DONE | Statistics Specialist | `stats_diagnostics.py` checks design, raw QC, acquisition order and model diagnostics independently |

The baseline also includes the bulk GEO workflow. At this revision, the design
gate checks lane aliases in deposited column names, count filtering respects the
requested contrast and Regime A requires matching structured estimands and
eligible parent rows. See [GEO workflow](GEO_WORKFLOW.md).

**Ten baseline self-tests** can be invoked with
`.venv/bin/python scripts/<name>.py --self-test`. The inventory is
`validate_design`, `stage_preflight`, `validate_integration`, `run_critic`,
`audit_claims`, `db_query`, `stats_diagnostics`, `run_proteomics`,
`run_epigenomics` and `run_sc`. The miner adds an eleventh test after this baseline.

**Three Monte Carlo suites** have replay commands, assumptions and observed
failure modes in [proteomics](studies/proteomics/CALIBRATION.md),
[single-cell](studies/single_cell/CALIBRATION.md) and
[epigenomics](studies/epigenomics/CALIBRATION.md). Keep these statistical
checks distinct from the real-data regression cases below.

## Delivery sequence

### 1 · IN_FLIGHT · Live Proof #1

Combine GSE63310 and GSE227748 under Regime A. Require two independently
verified live Gate A approvals, compatible populations, direction, effect
scale and feature IDs, disjoint donors and eligible estimates. Fit
`metafor` random effects and show heterogeneity and leave-one-study-out
sensitivity. With two studies, each omission leaves a single study.
**Exit** requires a verified live Gate B PASS bound to the exact parent tables
and integration evidence. Until then the registry slot stays PENDING.

### 2 · DONE · Between-Step A — Stage 0 triage and golden registry

Run [metadata_miner.py](scripts/metadata_miner.py) before design validation.
Review exact header, sample, narrative and acquisition evidence in
`01_download/metadata_audit.json` and its Markdown summary.
[Registry and replay instructions](benchmarks/README.md) pin the initial
real contrasts separately from their synthetic regression tests.
**Exit** requires deterministic trap detection, a balanced control with zero
alerts and schema-valid, contrast-specific expected outcomes. This is a
standalone intake command. Existing runners do not invoke it automatically.

### 3 · NEXT · Wave 2B — reusable Stage 3 and replication scout

Build `scripts/run_integration.py` with a common parent verification, harmonization,
engine dispatch, sensitivity, proposal and Gate B flow. Reuse
`validate_integration.py --check-engine` as the deterministic authority.

| Regime | Required replay or rejection |
|---|---|
| A | Reproduce Proof #1 with `metafor`. Reject shared donors, incompatible estimands and ineligible rows. |
| B1 | Fit MOFA2 on matched samples and recover planted shared factors. Block incorrect donor maps. |
| B2 | Use mixOmics DIABLO for matched assays, MINT for independent studies sharing predictors and multilevel methods for repeated donors. Hold out entire donors or studies and check leakage. |
| B3 | Use WNN only for verified paired cells. For B3_unpaired require declared shared states and reject cross-layer cell correlations. |
| C | Produce side-by-side results for unpaired assays. Reject donor-level cross-layer correlations. |

Add an automated **Independent-Cohort Replication Scout**. Rank candidates by
predeclared metadata and endpoint compatibility, document overlap checks,
keep unresolved independence explicit and freeze the replication contrast
before opening effects. **Exit** requires fixtures for every regime, refusal of
stale parents and a shortlist that rejects a rediscovered parent cohort.

### 4 · PLANNED · Between-Step B — visual critic inspection

Extend `run_critic.py` to deliver selected rendered QC and model plots to both
Gate A and Gate B critics. Record plot hashes, captions and receipt per adapter.
**Exit** requires both critics to identify a planted plot-only defect, expose
missing image support and invalidate approval when reviewed pixels change.

### 5 · PLANNED · Wave 3A — scATAC-seq and 10x Multiome

Support scATAC and paired RNA/ATAC `.h5mu` with barcode matching, fragment,
TSS, FRiP, doublet and blacklist checks. Fit donor-by-state peak pseudobulk
and preserve modality-specific feature IDs. **Exit** requires a paired replay,
a rejected barcode mismatch and a design that blocks cell pseudoreplication.

### 6 · PLANNED · Wave 3B — DNA methylation

Use `minfi` for arrays and `DSS` for sequencing counts. Pin the R environment
in `renv.lock`. Track probe exclusions, coverage, donor blocks, DMP and DMR
families and effect scales separately. **Exit** requires a clean restore, known
signal recovery, a null calibration and refusal of a batch-aliased contrast.

### 7 · PLANNED · Between-Step C — complete the real-data suite

Curate one clean and one confounded real case per supported modality. Freeze
the source, contrast, expected gate, reasons and reviewed evidence per case.
**Exit** requires no unfilled modality pairs, reproducible clean passes and
blocks for the intended reasons, and a comparison report for each proposed
agent or model upgrade. Keep pending cases out of scores.

### 8 · PLANNED · Wave 4 — AI Co-Scientist Frontier

- **Quarantined Hypothesis Explorer.** Route exploratory outputs to a separate
  evidence store with `HYPOTHESIS_GENERATING` labels and provenance. Test that
  no exploratory selection enters confirmatory Gate A claims. Require a new,
  independently specified analysis to confirm a candidate.
- **Stage 5 Follow-up Experiment & Power Planner.** Produce seeded randomized
  lane or injection layouts, balancing conditions within blocks and reversing
  paired order. Report sample-size and power curves with effect, variance,
  attrition and multiplicity assumptions. Replay the layout through metadata
  triage and check predicted power against simulated operating characteristics.

### 9 · PLANNED · Wave 5 — v3 Spatial Multi-Omics

Use SpatialData `.zarr` with linked coordinate systems, masks and feature
tables. For spatial transcriptomics, run SegTraQ and flag degraded segmentation.
For spatial proteomics, quantify lineage spillover and audit field-of-view
(FOV) and region-of-interest (ROI) nesting within donors. **Exit** requires a
round-trip spatial fixture, planted mask and spillover failures, and a blocked
design that counts fields or regions as independent donors.
