# Stage 3 integration

Run from the repository root with the existing local environment. Use a fresh
integration directory and read-only, individually reviewed parent directories.
The runner consumes the [native manifest](../../schemas/harmonization_manifest.schema.json).
See [GEO workflow](../../GEO_WORKFLOW.md) for parent evidence and estimands.
A fixture flag accepts mock approvals and never authorizes live science.

## Environment and offline replay

```sh
py=.venv/bin/python
$py scripts/run_integration.py --check-env
PYTHONWARNINGS=error $py scripts/run_integration.py --self-test --keep-test-dir /tmp/integration-replay
```

Omit `--keep-test-dir` to discard the synthetic runs automatically. The tests
use local mock critics and Poppler. Inspect the PDF pages with
`pdftoppm -png -r 120 /tmp/integration-replay/A/final_handoff/Integration_Report.pdf /tmp/meta-page`
and repeat for B1, B2 and C.

The checked environment contains R 4.3.2, metafor 4.8.0, MultiAssayExperiment
1.28.0, mixOmics 6.26.0, MOFA2 1.12.1, Seurat 5.2.1 and reticulate 1.42.0.
The R subprocess pins RETICULATE_PYTHON to the existing project
`.venv/bin/python`. The backend probe imports `mofapy2.run.entry_point`
and records the actual interpreter and package version in
`04_results/integration_env.json`. Training uses `use_basilisk=FALSE` and
CPU execution. Missing backend support blocks B1. The self-test reports
that capability and continues with the remaining engines. No installer,
package upgrade or environment bootstrap is invoked.

With the checked installation, MOFA2 reports an expected patch version
of 0.7.0 while the available Python backend is 0.7.5. matrixStats and
GenomeInfoDb report builds under R 4.3.3. Inspect the complete R logs in
`02_harmonization/model_inputs/container.log` and `04_results/engine.log`.
Python warnings-as-errors and the R package advisories are separate checks.

## 1. Prepare

Prepare a JSON manifest with an exact engine version, container, study
question, contrast directions, donor audit, parent paths, gate filenames and
bundle and primary-table hashes. Every primary table must be present in its
Gate A evidence manifest. Relative parent paths resolve from the project
root. Declare the biological ID column explicitly, matching the design gate.
Agree on the same anonymized donor namespace across assays before matching.
Capturing plate, center and batch remains a parent responsibility.

| Regime | Engine and container | Approved primary table |
|---|---|---|
| A | metafor, none | Feature ID, effect and standard error |
| B1 | MOFA2, MultiAssayExperiment | One analysis-ready numeric matrix per view, features by samples |
| B2 | mixOmics, MultiAssayExperiment | Same matrix layout with matching condition labels |
| C | none or side-by-side, none | Feature ID and effect on a documented scale |

For A/C, use CSV, TSV or Parquet with unique `feature_id` values (or IDs in
the first column). Resolve duplicate cell-type or contrast rows upstream.
The runner uses `log2FoldChange` and `lfcSE` by default. Declare alternate
column names in each entry. A assumes a common log2 fold-change scale.
Supply all five estimand fields at the top level and on each A parent.
When inference was withheld, declare the following on the relevant parent.

```json
{"row_eligibility": {"exclude_influence_flagged": true, "require_finite_columns": ["pvalue"]}}
```

The optional finite-column list is additional. Gate A FDR audit exclusions
and withheld p-values are applied across the complete table, including
features beyond the validator's example list. A also removes nonpositive
or nonfinite SEs. C needs no SE and reports concordance on the all-parent
intersection in the declared directions. Verify comparable feature identifiers
and interpret differing contrast definitions before using that summary.

Single-cell parents enter B1/B2 through reviewed donor views only. Copy the
RNA, or RNA and ADT, entries for one cell type from `integration_parents[]` in
the parent's `HANDOFF.json` and set the manifest `schema_version` to `1.1`.
`resolve_donor_view()` in `scripts/validate_integration.py` checks each entry
against the parent's latest Gate A and recomputes axes, cell membership, donor
labels and matrix values. The two views of one CITE-seq run are one study. No
other parent may repeat. Gate B freezes each descriptor, matrix and donor ledger.
Run `scripts/test_sc_donor_integration.py` to replay the CITE-seq and proteomics
fixture, its partial-overlap variant and the rejected mutations. Its `Exports`,
`RequiredNegatives` and `FurtherNegatives` classes need no R. `EndToEnd` does.
Recomputed view values must agree within a tolerance of `1e-9`, while Gate A
compares exact file bytes by SHA-256, so smaller edits are still caught there.
Reviewer snapshots copy files up to 2 MB, and larger matrices are bound by
their hash and size without being copied.

For B1/B2, use the reviewed donor-level matrix as `primary_table`, with exactly
one retained observation per donor per view. Supply comparable transformed
measurements suitable for a continuous model. Raw library size correction,
resolution of repeated donors and assay-specific normalization belong upstream.
Partial overlap is allowed. Set `pairing` and `n_shared_units` accordingly.
When listing `shared_units`, provide the exact intersection. B2 expects two
replicated outcome groups. This runner covers matched DIABLO. MINT, multilevel
fits, prediction validation and B3 cell matching remain separate roadmap work.

```sh
run=/tmp/reviewed-integration
$py scripts/run_integration.py prepare --manifest harmonization_manifest.json --run-dir "$run"
```

The native integration validator runs with `--check-engine`. It owns the
Tier A gate. Matched diagnostics call `stats_diagnostics.py integration-audit`
on the manifest. A/C route each parent's approved design matrix through the
same diagnostics implementation. The DE columns never count as donors.
Repeated observations are averaged per donor for A/C leverage only.
Inspect `02_harmonization/integration_audit.json`, the variance and leverage
plots, WNN diagnostics where present, selection effects and the parent
eligibility ledger. The audit uses supplied scales before harmonization.

## 2. Approve a plan

After reviewing the evidence, write `02_harmonization/integration_decision.json`
with the actual timezone-aware decision time, a reason of at least 40 characters
and all codes listed in the audit's `caveats`. The following example illustrates
a synthetic B2 review. Use the actual codes and observations from your data.

```json
{
  "timestamp_utc": "2026-12-13T10:01:02.123456+00:00",
  "regime": "B2",
  "view_scaling": "equal_variance",
  "feature_selection": "all_variable",
  "components": 2,
  "reason": "RNA has many more features. Balance each block and limit interpretation to the matched donors.",
  "acknowledged_caveats": ["FEATURE_DOMINANCE", "VARIANCE_DOMINANCE", "OVERLAP_DEPTH", "EXPLORATORY_FACTORS"]
}
```

A and C require `view_scaling: none` and `feature_selection: eligible_intersection`.
For B1/B2 choose `all_variable` or `top_variance` with integer `max_features`.
Selection uses the matched donors, excludes incomplete and constant features,
and resolves ties by feature ID. Standardization and division by the square
root of retained dimension give each block unit total variance. The engine
checks this again after reading the serialized MultiAssayExperiment. DIABLO
disables internal rescaling, uses between-view design 0.1 and retains up
to 30 features per component per view. MOFA2 uses Gaussian views, inverse
view weighting, seed 87121 and up to 500 iterations.

```sh
$py scripts/run_integration.py approve-plan --run-dir "$run"
$py scripts/run_integration.py model --run-dir "$run"
```

The lock includes the decision, original manifest, counts and hashes of
the audit, derived matrices, R source and the matched container when used.
The runner mirrors the lock and audit into `04_results/` for the native critic.
Start a fresh analysis for a changed plan.

## 3. Review the model at Gate B

- A fits REML random effects with Knapp-Hartung inference, BH across the
  shared eligible family, heterogeneity, sign agreement with the pooled effect
  and leave-one-study-out estimates. At k = 2 an omission yields one parent.
- B1/B2 report scores, loadings and marginal and joint R-squared by view.
  R-squared is the fraction of total centered sum of squares explained by
  projection on the fitted score or score span. This common descriptive
  measure is in-sample. Check `factor_batch_audit.json` before interpretation.
- C reports Spearman correlation and sign agreement across features only,
  explicitly labeled `NO_STATISTICAL_POOLING`. A constant vector leaves
  correlation undefined.

Read the identically generated `05_review/gate_b_proposal.md` and
`05_review/stage3_proposal.md`. Stop for independent Gate B review with
the existing Stage 3 critic. Do not edit outputs after review.

## 4. Handoff

```sh
$py scripts/run_integration.py handoff --run-dir "$run"
```

Handoff rechecks the approved Stage 3 bundle, parents, plan and runner hashes
before rendering. The PDF uses matplotlib plots. The self-contained HTML+SVG
schematic derives counts only from the locked manifest and model attrition.
Inspect `final_handoff/Integration_Report.pdf` and
`05_review/integration_schematic.html` before distribution.

## Replication scout

```sh
$py scripts/run_integration.py scout --summary target.json --candidates candidates.csv --out ranked.json
```

Use a Stage 2/4 metadata summary containing `accession` or `accessions`,
`species` or `ncbi_taxon_id`, `tissue`, `sort_gate` and `assay` or `modality`.
Add these fields to a numerical-only summary before screening. Use consistent
vocabularies and a shared identifier namespace. Candidates may be JSON records
in an array or a `candidates` object, CSV, TSV or Parquet. Each needs a unique
`accession`. Supply `sample_size` or `n_donors`, `batch_aliased` and donor IDs
as an array or semicolon-separated `donors`. Without comparable donor lists,
document independence explicitly or leave it unresolved.

Exact metadata matches contribute 25, 20, 20 and 15 points respectively.
Size adds up to 20 points. Source rediscovery, shared donors, metadata
mismatch or known aliasing disqualify a candidate. Unknowns require review.
Ranks sort by status, score, size and accession. This offline shortlist
cannot verify independence by itself or authorize pooling.
