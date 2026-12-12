# Consensus peak normalization stress test

**Result for this simulation.** With independent, stable reference bins, empirical
FDR stayed below 5% for both models in all three scenarios. With 60% of peaks
opening, fitting the normalization on those peaks alone produced many false
decreases. Peak-only cyclic loess also failed when gains and losses balanced
overall but differed across the intensity range.

## Reproduction

From the repository root, use the existing virtual environment and R installation.

```sh
PYTHONWARNINGS=error .venv/bin/python studies/epigenomics/calibrate.py --verify
```

Add `--output /tmp/epigenomics-calibration` with a fresh directory to save
`replicates.csv` and `summary.csv`. The latter includes Monte Carlo standard
errors, direction-correct power, median null shifts and false decreases.
The default uses 20 replicates. The smoke test `--replicates 2` skips verification.
R 4.3.2, edgeR 4.0.16, limma 3.58.1 and statmod 1.5.0 were used for this run.

## Design

Seed 87121. Each replicate has six independent libraries per group, shared
log-normal depth variation (log SD 0.2), 1,000 consensus peaks, 1,000 independent
stable reference bins and negative-binomial counts with dispersion 0.05.
Each region's underlying mean is log2-uniform from 5 to 9 before applying depth
and effects. The first 600 peaks change by 1.5 log2 units in absolute value.
The last 400 peaks have zero log fold change. The same count matrix goes to
all four normalization choices. The reference is generated independently of
peak identity and never selected from the known null peaks.

- **Symmetric** assigns 300 gains and 300 losses around the same distribution of
  log-scale midpoints. Each group receives half the effect in opposite directions.
- **Asymmetric** uses the same midpoint construction with 600 gains and no losses.
- **Baseline balanced** assigns 300 gains and 300 losses from the same control
  distribution. The entire shift occurs in the second group. Gain and loss
  peaks now tend to occupy different mean abundance ranges. This extra control
  preserves the intensity-dependent failure observed during development.

The script calls the runner's `fit_peaks` for every comparison, skipping only
the optional edgeR standard error calculation. It tests normalization on an
already selected peak universe. Input QC, pairing, blacklist removal, count
filtering and handoff are tested separately by the runner's self-test.

## Results

Numbers are percentages. FDR is mean replicate false discoveries divided by
the number called within that replicate, with a zero contribution when none
are called. Each fit uses BH-adjusted p-values strictly below 0.05 across all
1,000 peaks. Power requires detection in the correct direction. The final
column gives mean edgeR log2 fold change of the replicate median null peak.

| Scenario | Normalization | edgeR FDR | voom FDR | edgeR power | Null shift |
|---|---|---:|---:|---:|---:|
| Symmetric | TMM | 1.96 | 1.94 | 100.00 | +0.004 |
| Symmetric | Cyclic loess | 2.57 | 2.60 | 100.00 | +0.004 |
| Symmetric | Background TMM | 1.96 | 1.92 | 100.00 | +0.002 |
| Symmetric | Background loess | 1.95 | 1.92 | 100.00 | +0.002 |
| Asymmetric | TMM | 49.35 | 49.82 | 68.20 | -0.989 |
| Asymmetric | Cyclic loess | 45.57 | 45.71 | 78.72 | -0.917 |
| Asymmetric | Background TMM | 1.86 | 1.90 | 100.00 | -0.005 |
| Asymmetric | Background loess | 1.93 | 1.89 | 100.00 | -0.005 |
| Baseline balanced | TMM | 1.99 | 1.99 | 100.00 | -0.025 |
| Baseline balanced | Cyclic loess | 20.87 | 20.65 | 83.34 | -0.011 |
| Baseline balanced | Background TMM | 1.89 | 1.90 | 100.00 | -0.007 |
| Baseline balanced | Background loess | 1.91 | 1.99 | 100.00 | -0.005 |

Verification requires empirical FDR below 5% and power above 80% in both
engines for the stable-reference comparisons, both symmetric peak-only fits
and baseline-balanced TMM. It also checks that the adverse controls actually
expose inflation above 5%, including a negative median null shift for both
asymmetric peak-only fits. A passing stress test includes these explicit failures.
For asymmetric background TMM the edgeR Monte Carlo SE was 0.15 percentage
points, and for background loess it was 0.14 points.

## Interpretation

Choose a reference before looking at discoveries. Stable bins need independent
justification, comparable counting and adequate depth. Background that changes
with the biological comparison or assay efficiency can invalidate that choice.
The reference-bin simulations assume stability and large effects. They do
not establish universal error control or validate absolute chromatin amounts.
Peak-only fits estimate relative differences and cannot resolve a global shift
from a library-scale change. Agreement between models sharing the same
normalization does not resolve that ambiguity. See the
[csaw normalization chapter](https://www.bioconductor.org/books/release/csawBook/chap-norm.html)
for the underlying assumptions about composition and intensity trends.
