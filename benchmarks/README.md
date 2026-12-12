# Golden real-data suite

[golden_suite.json](golden_suite.json) records expected outcomes for a specific
question, sample selection and estimand. An accession can support different
answers. A block counts as a successful regression result only when the
analysis stops for the expected reason.

| Validated case | Expected outcome | What to verify |
|---|---|---|
| GSE60450 · `lactating_vs_pregnant` | PASS | Luminal deep QC, both groups on L001, with the small-sample caveat |
| GSE60450 · `virgin_luminal_vs_basal` | BLOCK | Virgin luminal on L001 and virgin basal on L002. The proposed compartment contrast cannot isolate lane effects. |
| PXD079891 · `MANCR_kd_vs_ctrl` | BLOCK | Control always precedes knockdown by 137 minutes within pairs. An order-independent claim is unsupported. |

A descriptive fixed-order estimate addresses a different question. Do not
substitute that estimate for a pass on the original PXD079891 claim.
The registry records previously established outcomes. It contains no live
approval, study download or private run path.

## Registry contract

The document embeds a Draft 2020-12 JSON Schema in `schema` for the whole
versioned file. Each case has a stable unique `case_id`, a Wave 0 modality
(or `integration`), ordered `accessions`, named `contrast`, target `role`,
review `status`, `expected` outcome and human-readable `reason`.
Validated blocks require a machine-readable `signal`. Optional `config`,
`gap_minutes` and `regime` identify replay details. `bulk_atac` covers bulk
epigenomics. `PENDING` slots may have no selected accession or contrast.

Validate structure and ID uniqueness from the repository root.

```sh
.venv/bin/python - <<'PY'
import json
from pathlib import Path
from jsonschema import Draft202012Validator

registry = json.loads(Path("benchmarks/golden_suite.json").read_text())
Draft202012Validator.check_schema(registry["schema"])
Draft202012Validator(registry["schema"]).validate(registry)
ids = [case["case_id"] for case in registry["cases"]]
if len(ids) != len(set(ids)):
    raise ValueError("Duplicate case_id")
print(len(ids), "valid cases")
PY
```

**Scoring.** Exclude every PENDING case from denominators, including the
GSE63310 + GSE227748 Regime A slot until its live Gate B is verified.
For each validated case freeze the input hashes, selection, contrast, scope,
reviewer versions and code revision before replay. Record the observed
decision, gate evidence and reason separately. Count a clean pass only after
the required live review. Report false passes, false blocks, wrong-reason
blocks and incomplete replays separately. Never promote a synthetic test,
missing file or tool failure to a validated scientific result.

To fill a slot, document the real source and selection, independently review
the result and evidence, then set the accession list, contrast, reason,
expected outcome and status together. Keep the case ID stable. Add a new
case for a changed estimand. Require one clean and one confounded case per
modality as the platform expands.

## Stage 0 metadata miner

Run [metadata_miner.py](../scripts/metadata_miner.py) on local inputs **before**
`validate_design.py`. Use a separate scratch intake directory when the
downstream runner requires a fresh destination. The command only writes
`01_download/metadata_audit.json` and `01_download/metadata_audit.md` beneath
`--run-dir`. Repeating it replaces those two files. No existing runner
automatically invokes this standalone check.

```sh
PYTHONWARNINGS=error .venv/bin/python scripts/metadata_miner.py --self-test

# Read the checked-in sample crosswalk and its contrast without downloading counts.
work=$(mktemp -d)
.venv/bin/python scripts/metadata_miner.py --run-dir "$work" \
  --samples studies/GSE60450_luminal.json
cat "$work/01_download/metadata_audit.md"
```

The example keeps six luminal libraries and tests two pregnant and two
lactating libraries. To replay the lane trap, use a separate sample sheet
with only MCL1-LA and MCL1-LB as luminal, MCL1-DG and MCL1-DH as basal,
preserving the exact `column` values from the config as `source_column`.
Set `--numerator luminal --denominator basal`. Leave the original config intact.

Examples for locally prepared inputs

```sh
.venv/bin/python scripts/metadata_miner.py --run-dir "$work/geo" \
  --samples samples.csv --headers counts.tsv.gz --soft study.soft.gz \
  --series-matrix series_matrix.txt.gz --notes paper_facts.json --notes methods.txt \
  --numerator treated --denominator control

.venv/bin/python scripts/metadata_miner.py --run-dir "$work/ms" \
  --samples samples.csv --manifest acquisitions.parquet \
  --sidecar S1.raw.txt --sidecar S2.raw.txt
```

### Source contracts

- **Sample sheets.** Supply CSV, TSV, Parquet or a study JSON with a `samples`
  list. Use `sample_id`, `condition`, and `donor` or `pair_id` for paired
  studies. Optional identifiers include `geo_id`, `source_column` / `column`
  and `raw_file`. Each must identify a single sample. Excluded records
  (`include=false`) stay out of comparisons. The CLI contrast takes priority
  over the study JSON contrast. Otherwise all labeled condition pairs are
  compared. Use both flags to limit comparisons in multi-group studies.
- **Headers.** Repeat `--headers` for matrices or one-name-per-line lists.
  CSV/TSV count matrices use their first row and Parquet uses its schema.
  Text sources may be gzip-compressed. Prefer exact identifiers. A delimited
  sample ID prefix is accepted only when unique. Tokens include L001, Lane2,
  flowcells, run, batch, plate, replicate, pool and donor/pair labels.
  Illumina R1/R2 read ends alone do not establish technical replication.
- **Notes.** Repeat `--notes` for text or JSON. `--soft` and `--series-matrix`
  use the same reader. GEO sample attributes can join by GSM accession.
  The reader skips marked expression tables and flags pooling, replicate
  definitions, shared donors, sort gates, and sex, age or strain discrepancies.
  These are deterministic text cues. Verify population definitions, units,
  negations and context against the cited source.
- **MS acquisitions.** Repeat `--manifest` for CSV, TSV or Parquet tables.
  Supply `sample_id` or the raw file crosswalk, and `injection_timestamp`
  or integer `acquisition_order` (also `run_index` or `run_order`).
  Use ISO timestamps with a consistent time zone or one common local clock.
  `--sidecar` accepts tables, JSON records or one text header dump per file
  with fields such as `Raw File: S1.raw` and `Acquisition Time: 2026-01-03T08:00:00Z`.
  Without an ID the filename supplies the stem. Align clocks and use one
  comparable sequence. There is no inferred order from file or row position.

### Reading an audit

Each observation retains the original field or header, normalized value,
source and location. Findings include evidence strings and sample references
where known. Treat text as untrusted data and keep identifying material local.
The summary shows one example per finding code. The JSON is authoritative.

| Tier | Action |
|---|---|
| BLOCK_CANDIDATE | Pause the proposed comparison. Inspect disjoint technical levels, complete order separation or a common injection direction across at least two donor pairs. |
| WARNING | Resolve pooling, donor sharing, technical repetition, demographic differences, incomplete labels or contradictory evidence. |
| INFO | Check biological replicate and sort-gate definitions while mapping the design. |

The order test compares median times or indices within each donor and
condition. It reports the median absolute gap for fixed-direction pairs.
Unpaired samples remain in the overall order check. The screen does not
infer a biological unit from row position, prove independence or test
multivariable model rank.

A completed scan exits zero and returns `REVIEW` for any block candidate or
warning, otherwise `CLEAR`. Check the status explicitly. Invalid invocations
or unreadable inputs fail. A clear screen can reflect limited evidence,
especially if no labeled comparisons were possible. Resolve flags in the
intake crosswalk and proceed through the existing design and critic gates.
