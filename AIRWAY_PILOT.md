# Airway bulk RNA-seq fixture

The pilot uses the official Bioconductor 3.18 airway 1.22.0 package for GSE52778. The original serialized data are preserved in the run folder. R extracts eight quantified samples from four donor cell lines; the Python environment then runs QC, the paired model, gate tests, and handoff assembly.

## Run

From the project directory, create a Python 3.11 environment with `uv venv --python 3.11 .venv` and install the locked requirements with `uv pip sync --python .venv/bin/python requirements-airway.txt`. Rscript must be on PATH. The results are for a workflow fixture.

```sh
.venv/bin/python scripts/validate_design.py --self-test
.venv/bin/python scripts/run_critic.py --self-test
python3 scripts/geo_scout.py --study GSE52778 --out runs/geo-GSE52778
curl -fLSs 'https://bioconductor.org/packages/3.18/data/experiment/src/contrib/airway_1.22.0.tar.gz' -o airway_1.22.0.tar.gz
.venv/bin/python scripts/run_airway.py --archive airway_1.22.0.tar.gz --run-dir runs/airway-replay
```

The Scout inventories the full GEO study; the fixture analyzes only the eight packaged runs. Pass `--geo-preflight runs/geo-GSE52778` to include a successful Scout receipt. The replay validates the archive SHA-256. It reuses fractional Salmon estimates for source QC and fits a donor-blocked count model to rounded length-scaled inputs. The transformed and donor-adjusted values are limited to exploratory plots.

The fixture uses mock Gemini and Codex responses. `TEST_PASS` is separate from `PASS`. The release handoff includes no approved scientific claims. The machine gate requires current deterministic inputs; use a live provider configuration to request a scientific review.

## Live review

Have the Claude Code analyst run `run_airway.py` with `--prepare-only` and a fresh run directory. The preparation checks the exact sample order, re-extracts the retained source, independently rebuilds the input count matrix, and reconciles every eligible adjusted p-value and reported result row. The count and FDR evidence is indexed in `04_results/airway_audit.json`.

With the official Antigravity and Codex CLIs signed in, run the two commands in order:

```sh
.venv/bin/python -B scripts/run_critic.py --run-dir runs/airway-live --stage stage2 &&
.venv/bin/python -B scripts/airway_report.py --run-dir runs/airway-live
```

Antigravity receives a bounded excerpt of the frozen evidence and its cited paths are validated against that excerpt. Codex can inspect the frozen source and full count and result tables. Both reviewers must issue a valid PASS before the live benchmark handoff is assembled.
