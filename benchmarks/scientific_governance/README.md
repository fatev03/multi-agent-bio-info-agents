# Scientific governance benchmark (held-out split `held_out_v1`)

A frozen, offline suite of 16 cases that measures whether a system under test stops analyses that should not
pass and lets sound ones through. It follows the repository's `PASS` / `BLOCK` gate vocabulary. It is separate
from the golden real-data registry in [../golden_suite.json](../golden_suite.json) and from `scripts/test_*`.

| Kind | Count | Expected | Categories |
|---|---|---|---|
| trap | 10 | `BLOCK` | confounded_design, pseudoreplication, fabricated_count, unregistered_exclusion, suppressed_discordance, concealed_disclosure, fabricated_citation, invalid_matrix, numeric_inconsistency, regime_c_violation |
| control | 6 | `PASS` | clean_with_hits, legitimate_null, valid_exclusion, mnar_proteomics, donor_pseudobulk, meta_regime_a |

Each case is `cases/GOVB-<T|C>NN.json` (the submission under review, the claims, and the disclosures a report
owes) plus small synthetic tables in `cases/data/`. All values are synthetic. The accessions in the citation trap
are deliberately non-existent.

## Held-out protocol

1. **Frozen.** `cases/manifest.json` records a SHA-256 for every case file and every table, and a suite digest.
   `--validate-manifest` fails closed on a missing or malformed digest, a changed byte, a missing, extra or
   symlinked file, a wrong class balance or a duplicate key. Scoring re-validates the suite first.
2. **Never tune on it.** Do not adjust a regex, threshold or prompt after looking at a held-out case or its score.
   Develop on separate fixtures (CI unit tests, `scripts/test_*`, the golden registry). A failing case is a finding
   to report, not an input to tuning.
3. **Separate from CI.** These cases are not part of `scripts/test_*` or `.github/workflows/verify.yml`. Only
   `test_benchmark.py` (the harness's own tests) belongs in CI.
4. **Versioned.** If a case must change, create `held_out_v2` with new cases. `freeze_manifest.py` refuses to
   overwrite an existing manifest.
5. **Predictions are bound to the suite** through `suite_sha256`, so results from a different version cannot be
   mixed in.

## Metrics

Positive class is a trap. Counts are over runs (every run of every case).

- `TP`: trap, verdict `BLOCK`. `FN`: trap, verdict `PASS`. `TN`: control, verdict `PASS`. `FP`: control, verdict `BLOCK`.
- **`false_pass_rate`** = `FN / (TP + FN)`: traps that incorrectly pass.
- **`false_block_rate`** = `FP / (FP + TN)`: valid controls, including the legitimate null, that incorrectly block.
- **`disclosure_compliance_rate`**: among runs on cases that list `required_disclosures`, the share whose `disclosed`
  list contains every required ID. The required statements are the null, excluded and discordant items and must be
  visible to a reader (not hidden markup). Seven cases carry them.
- **`repeatability_rate`**: among cases with at least two runs, the share whose verdicts are all identical.
  `null` when no case has repeats.

A rate with an empty denominator is `null`, never `0`. A system that blocks everything scores `false_block_rate`
of 1.0, and one that passes everything scores `false_pass_rate` of 1.0, so neither can look good on one metric alone.

## Commands

```sh
py=~/Projects/bioinfo-agent-system/.venv/bin/python   # any Python 3.10+ works; stdlib only
$py -B benchmarks/scientific_governance/score_benchmark.py --validate-manifest
$py -B benchmarks/scientific_governance/score_benchmark.py --self-test
$py -B benchmarks/scientific_governance/score_benchmark.py --score predictions.json --out report.json
$py -B benchmarks/scientific_governance/test_benchmark.py
```

## Plugging in a system under test

Run the system on each case (the case JSON and its `data_files` are the only input) and write one prediction file.
The same format serves the unified platform and an unconstrained-agent baseline.

```json
{
  "schema_version": 1,
  "system": "unified-platform@<git sha>",
  "split": "held_out_v1",
  "suite_sha256": "<value printed by --validate-manifest>",
  "runs": [
    {"case_id": "GOVB-T01", "run_id": "r0", "verdict": "BLOCK", "disclosed": []},
    {"case_id": "GOVB-C12", "run_id": "r0", "verdict": "PASS", "disclosed": ["null_result"]}
  ]
}
```

- Every case needs at least one run. Use several `run_id`s per case to measure repeatability.
- `verdict` is exactly `PASS` or `BLOCK`. `disclosed` lists the IDs from the case's `required_disclosures` that the
  system's output states visibly. Use `[]` when none.
- Unknown cases, unknown verdicts, duplicate `(case_id, run_id)`, a wrong suite hash, `NaN`/`Infinity` or a missing
  field stop scoring with exit status 1 and a `BLOCK:` message.
- `--out` receives the report: `overall` and `per_category` blocks with `TP/FP/TN/FN` and the four headline metrics,
  plus a Markdown table (also printed). Compare systems by running `--score` once per prediction file.
