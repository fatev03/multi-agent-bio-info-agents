# Bulk proteomics calibration

The original synthetic spike-ins were **balanced in direction but concentrated at one intensity**.
Eight rose and eight fell by two log2 units from the same baseline of 21. No loading shift
was simulated. The main failure was normalization bias. The 1% identification filters and
the 5% BH threshold for differential abundance address different questions.

## Reproduce

From the repository root with the Wave 0 environment (R 4.3.2, limma 3.58.1,
statmod 1.5.0, QFeatures 1.12.0 for the peptide workflow), choose fresh output paths.

```sh
.venv/bin/python scripts/run_proteomics.py --self-test --with-peptides --keep-test-dir /tmp/protein-replay
.venv/bin/python studies/proteomics/calibrate.py --replicates 200 --out /tmp/protein-calibration
```

The replay uses mock Gate A and cannot authorize research. The calibration script uses
the runner's intake, eligibility, normalization, imputation and limma functions.
It writes the signed estimates to `false_positives.csv`, matched comparisons to
`ablation.csv`, simulation results to `replicates.csv` and `summary.csv`, and the R
environment to `session.txt`. It never edits study inputs or selects production settings.

## Original stress cases

Each study has three observations per group. The paired DIA-NN case sums precursors
with measurement noise. The independent MaxQuant case uses protein intensities.
After completeness and design checks, 91 and 95 true nulls remain, respectively.
The fixed universe for each comparison includes the same 16 planted proteins.
Counts below are unchanged proteins called at BH-adjusted p < 0.05 in one realization.

| Change from original | DIA-NN | MaxQuant |
|---|---:|---:|
| Original sample median or quantile with left-censored fill, respectively | 7 | 24 |
| Enable robust limma trend only | 13 | 27 |
| Restore truncated measurements, keeping the original protein sets | 46 | 31 |
| Keep missing values, omit imputation | 7 | 29 |
| Remove spikes, keep original detection mask and settings | 0 | 0 |
| Log2 only, diagnostic control with no loading variation | 0 | 1 |
| Median ratios, observed values only, no trend | 1 | 0 |

- **DIA-NN.** The down-shifted block crossed the sample median. The up-shifted block
  stayed above it. Median centering added +0.498 log2 units to complete-case contrasts.
  Mean fitted null log2FC moved from -0.029 without normalization to +0.470.
  All seven extra calls were positive. Median ratios brought the mean back to +0.029.
- **MaxQuant.** Quantile normalization transferred the rank changes to nearby proteins.
  Fourteen positive calls had fitted means below 21 and ten negative calls above 21.
  The mean fitted null log2FC of +0.042 conceals that local distortion.
- **Missingness.** Only one of 31 false positives had missing observations. Restoring
  intensities while holding the tested universe fixed increased false positives.
  Missingness can affect offsets, ranks and moderation indirectly. It was not required
  for the failure. Removing all spikes also changes BH cutoffs, so the zero calls in
  that control alone would not demonstrate causality.
- **Variance trend.** Robust trend moderation cannot remove a biased coefficient.
  The small fixture has roughly constant log-scale noise. Median ratios without
  imputation or trend recovered all 16 planted shifts in each study. The realized
  false discovery proportions were 1/17 and 0/16. These are single-run results.

## Repeated balanced benchmark

Each repeat generates 800 proteins with 40 increases and 40 decreases of 1.2 log2 units,
matched across baseline intensities from 17.5 to 22.5. The 720 null baselines are uniform
from 14 to 24. Simulated noise SD declines with intensity. Loading offsets have SD 0.12.
The paired design adds a donor effect. There are three units per group. The dropout
arm masks measurements below 15.5 after adding detection noise of SD 1. The complete arm
uses the same underlying draws. Each arm applies its own eligibility filter. All fits
use complete-reference median ratios, observed measurements only and robust limma.
The trend option is crossed with dropout on the same draws. Seed ranges are 840001–840200
and 940001–940200 for independent and paired designs.

Empirical FDR is the mean of false discoveries divided by total discoveries in
each replicate, assigning zero to replicates without discoveries. MCSE is the sample
standard deviation of those fractions divided by the square root of 200. Power is the
mean fraction of eligible spikes detected. Low and high columns report the fraction
of nulls with **unadjusted** p < 0.05 below or above the observed median null intensity.

| Design | Dropout | Trend | FDR | MCSE | Power | Low | High |
|---|---|---|---:|---:|---:|---:|---:|
| Independent | No | Off | 4.85% | 0.18% | 97.52% | 8.79% | 1.42% |
| Independent | No | On | 4.26% | 0.16% | 99.35% | 5.28% | 4.64% |
| Independent | Yes | Off | 5.32% | 0.18% | 98.72% | 8.96% | 1.66% |
| Independent | Yes | On | 4.08% | 0.14% | 99.26% | 5.09% | 4.79% |
| Paired | No | Off | 4.76% | 0.18% | 96.24% | 10.15% | 0.80% |
| Paired | No | On | 3.89% | 0.17% | 99.21% | 5.06% | 4.49% |
| Paired | Yes | Off | 6.21% | 0.25% | 98.65% | 10.25% | 1.19% |
| Paired | Yes | On | 3.82% | 0.17% | 98.75% | 4.87% | 4.68% |

Low-intensity nulls were already anti-conservative without dropout when the trend
was omitted. Dropout also changes which proteins can be tested. With a variance
trend in the generator, trend moderation brought both intensity strata closer to
the nominal 5% and kept mean FDP below 5% in all four arms. This result is specific
to the simulation. Predeclare normalization and trend using technical evidence.
A broadly shifting proteome or a biased complete reference may require external controls.

## Original false positives

Signed log2FC is treated minus control. Mean intensity is the fitted log2 mean.
Missing counts precede imputation. IDs are synthetic and local to each assay.

| Assay | Protein | Signed log2FC | Mean intensity | BH adjusted p | Missing of 6 |
|---|---|---:|---:|---:|---:|
| DIA-NN | P00025 | +0.92955 | 20.74909 | 0.01617 | 0 |
| DIA-NN | P00028 | +0.87190 | 18.19491 | 0.02735 | 0 |
| DIA-NN | P00105 | +0.84895 | 20.57932 | 0.03103 | 0 |
| DIA-NN | P00107 | +1.04907 | 16.22769 | 0.03022 | 1 |
| DIA-NN | P00110 | +0.83345 | 16.89126 | 0.03439 | 0 |
| DIA-NN | P00111 | +0.93239 | 18.11408 | 0.01617 | 0 |
| DIA-NN | P00114 | +0.99963 | 21.95331 | 0.00863 | 0 |
| MaxQuant | P00016 | -0.54801 | 21.23083 | 0.02354 | 0 |
| MaxQuant | P00025 | +0.69926 | 20.63423 | 0.00945 | 0 |
| MaxQuant | P00032 | +0.56133 | 19.52658 | 0.02195 | 0 |
| MaxQuant | P00035 | +0.64963 | 19.57169 | 0.03175 | 0 |
| MaxQuant | P00037 | -0.77909 | 21.78656 | 0.00279 | 0 |
| MaxQuant | P00045 | +0.54682 | 20.21354 | 0.02629 | 0 |
| MaxQuant | P00046 | -0.47654 | 22.50060 | 0.04995 | 0 |
| MaxQuant | P00052 | +0.71096 | 20.10159 | 0.01145 | 0 |
| MaxQuant | P00058 | -0.61762 | 22.14231 | 0.02764 | 0 |
| MaxQuant | P00061 | +0.51644 | 19.99692 | 0.03961 | 0 |
| MaxQuant | P00063 | +0.74036 | 20.08283 | 0.00616 | 0 |
| MaxQuant | P00084 | +0.74734 | 19.58624 | 0.00333 | 0 |
| MaxQuant | P00087 | +0.48554 | 19.48570 | 0.03776 | 0 |
| MaxQuant | P00092 | +0.61619 | 19.51663 | 0.01772 | 0 |
| MaxQuant | P00104 | +0.46757 | 19.27722 | 0.04288 | 0 |
| MaxQuant | P00105 | +0.66023 | 20.41561 | 0.01750 | 0 |
| MaxQuant | P00117 | -0.89237 | 22.46229 | 0.00094 | 0 |
| MaxQuant | P00123 | +0.63173 | 19.88371 | 0.01286 | 0 |
| MaxQuant | P00131 | -0.75691 | 22.18396 | 0.00320 | 0 |
| MaxQuant | P00132 | -0.69040 | 22.30899 | 0.00574 | 0 |
| MaxQuant | P00134 | +0.71890 | 19.91522 | 0.00700 | 0 |
| MaxQuant | P00135 | -0.53361 | 22.54879 | 0.02815 | 0 |
| MaxQuant | P00138 | -0.54709 | 21.74370 | 0.02778 | 0 |
| MaxQuant | P00139 | -0.71564 | 22.33403 | 0.00700 | 0 |
