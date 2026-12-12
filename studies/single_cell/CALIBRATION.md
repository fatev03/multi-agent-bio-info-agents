# Wave 2A statistical calibration

**Retain donor pseudobulk as the analysis unit.** With three donors per arm,
PyDESeq2 recovered 656 of 1,200 planted effects under balanced sampling and
405 under combined stress. A fourth donor per arm raised combined-stress
recovery to 711. Both ADT methods recovered all 96 markers. dsb suppressed
ambient association more strongly, yet called more null surface proteins in a
separate donor-level marker test. Treat the WNN graph as descriptive.

## Reproduce

Run from the project root using fresh output directories. Both modes use
the same initial seeds, isolated synthetic data and the unmodified Wave 2A fits.

```sh
.venv/bin/python scripts/stats_diagnostics.py --self-test
.venv/bin/python scripts/run_sc.py --self-test
.venv/bin/python studies/single_cell/calibrate.py --quick --out /tmp/sc-quick
.venv/bin/python studies/single_cell/calibrate.py --out /tmp/sc-full
```

The full run used Python 3.11.4, NumPy 2.4.6, SciPy 1.17.1, pandas 2.3.3,
scikit-learn 1.9.1, PyDESeq2 0.5.2, R 4.3.2, edgeR 4.0.16, Seurat 5.2.1
and dsb 2.0.0. Use a single numerical thread for replay. Parameters and
versions are in parameters.json and the three *_session.txt files.
The defaults are --seed 74291 --replicates 50 --adt-replicates 12.
Quick mode runs two RNA replicates per design and one paired ADT experiment.
Its replicate rows matched the corresponding full-run rows exactly.
The earlier 20 RNA repeats per design and six ADT repeats were also reproduced
exactly. These overlapping runs are counted once. Quick mode checks execution
and reproducibility only.

## RNA recovery and empirical FDR

The calibration passes synthetic cells through run_sc.pseudobulk, run_sc.run_r
and run_sc.fit_rna. Each experiment has one annotated cell type, two independent
groups and 240 genes. The model receives no truth labels. Twenty-four genes
have planted effects of ±1.3 log2 units, split evenly by direction. The remaining
216 genes have zero condition effect. Baselines are lognormal with natural-log
mean −0.7 and SD 1. Independent lognormal multipliers have log SD 0.28 for
donor-by-gene variation, 0.15 for donor loading and 0.42 for cell size. Counts
are conditionally Poisson. Group size n gives 2n−2 donor residual df.

- **balanced** has 80 cells per donor.
- **5x** has 32, 160 and 48 cells per arm's donors, plus 80 for the fourth.
  The yield schedule is identical across arms. Total yield also changes, so
  the comparison measures the combined effect of allocation and library size.
- **ambient** uses balanced sampling and masks each count x with probability
  0.45/(1+x), then adds independent Poisson ambient counts with mean equal to
  the gene baseline times a donor-specific uniform draw from 0.12 to 0.48.
- **5x+ambient** combines the yield schedule and ambient/dropout stress.

For scenario index j from 0 to 3 in that order, seeds are
74291 + (10n + j) × 10000 + i for i from 0 to 49. Methods use identical
draws within each experiment. Each method applies BH <0.05 across genes within
the experiment. PyDESeq2 uses positive-count size factors and Wald tests with
independent filtering off. edgeR uses TMM and robust quasi-likelihood.
Both tested all 240 genes in every experiment.

TP and FP are cumulative counts over 50 experiments. FDR is the mean of
FP/max(1, TP + FP) **per experiment**. MCSE is the sample SD of those
proportions divided by √50. Power is the mean fraction of planted genes
detected. All discovered true effects had the correct sign. Values are
rounded to five decimals from rna_replicates.csv and rna_summary.csv.

| n per arm | Stress | Method | TP / planted | FP | FDR | MCSE | Power |
|---:|---|---|---:|---:|---:|---:|---:|
| 3 | balanced | PyDESeq2 | 656/1200 | 29 | 0.03947 | 0.00884 | 0.54667 |
| 3 | balanced | edgeR | 731/1200 | 40 | 0.04863 | 0.00761 | 0.60917 |
| 3 | 5x | PyDESeq2 | 574/1200 | 23 | 0.03531 | 0.00831 | 0.47833 |
| 3 | 5x | edgeR | 678/1200 | 38 | 0.04803 | 0.00972 | 0.56500 |
| 3 | ambient | PyDESeq2 | 536/1200 | 8 | 0.01071 | 0.00408 | 0.44667 |
| 3 | ambient | edgeR | 621/1200 | 21 | 0.02893 | 0.00575 | 0.51750 |
| 3 | 5x+ambient | PyDESeq2 | 405/1200 | 10 | 0.02386 | 0.00802 | 0.33750 |
| 3 | 5x+ambient | edgeR | 549/1200 | 29 | 0.04563 | 0.00839 | 0.45750 |
| 4 | balanced | PyDESeq2 | 923/1200 | 53 | 0.05102 | 0.00667 | 0.76917 |
| 4 | balanced | edgeR | 940/1200 | 53 | 0.04908 | 0.00747 | 0.78333 |
| 4 | 5x | PyDESeq2 | 850/1200 | 28 | 0.02836 | 0.00595 | 0.70833 |
| 4 | 5x | edgeR | 895/1200 | 43 | 0.04147 | 0.00677 | 0.74583 |
| 4 | ambient | PyDESeq2 | 784/1200 | 29 | 0.03339 | 0.00657 | 0.65333 |
| 4 | ambient | edgeR | 831/1200 | 45 | 0.04932 | 0.00816 | 0.69250 |
| 4 | 5x+ambient | PyDESeq2 | 711/1200 | 22 | 0.02755 | 0.00613 | 0.59250 |
| 4 | 5x+ambient | edgeR | 770/1200 | 35 | 0.03843 | 0.00710 | 0.64167 |

The largest PyDESeq2 estimate, 0.05102, exceeded 0.05 by less than one MCSE.
The mean-based dispersion trend fallback appeared in 103 of 400 fits.
Review runtime warnings and compare signs and intervals with edgeR. The edgeR
sensitivity fit recovered more effects in all eight scenarios. Keep the primary
method prespecified and avoid choosing the more favorable adjusted p-value.
These simulations identified no implementation error warranting a runner change.
They cannot guarantee FDR control for other expression distributions, batch
structures, multiple cell types, selective QC or condition-linked dropout.

## CITE-seq recovery, background and neighborhoods

The same 12 paired inputs (seeds 974291–974302) entered the production dsb
and CLR paths, including Seurat WNN. Each contains eight donors with 30 cells
of each of two types per donor, 160 RNA genes, 36 surface proteins and four
isotypes. Ten RNA genes have weak type shifts (1.65-fold). Eight proteins
have type-specific signals of 6 or 10 expected counts, four in each direction.
Twenty-eight have constant surface signal and the isotypes have only ambient
counts. Background varies by protein (uniform mean 2–10) and cell (lognormal
load, log SD 0.65). dsb receives 300 matched empty droplets and the isotype
IDs. The CLR path receives the same cells without empty droplets.

The **calibration-only** marker test takes one difference of type means per
donor, uses a two-sided paired t-test across eight donors and applies BH <0.05
across all 40 ADTs. Isotypes participate in dsb fitting, so they are internal
checks, not independent validation. The RNA workflow makes no ADT DE claims.

| Method | True surface hits | Null surface FP | Isotype FP | Mean FDP | MCSE |
|---|---:|---:|---:|---:|---:|
| dsb | 96/96 | 13/336 | 0/48 | 0.09683 | 0.03776 |
| CLR | 96/96 | 6/336 | 1/48 | 0.06111 | 0.02339 |

Each experiment's FDP includes both kinds of false positives. Compute it
from the signal, null and isotype counts in adt_replicates.csv. Six of
dsb's 13 false positives came from seed 974296. Twelve experiments leave
substantial uncertainty about method differences.

For each experiment, average the absolute Spearman correlation with the
planted cell ambient load over the 32 null and isotype features. Suppression
is one minus the normalized/raw ratio of those averages. WNN purity is the
fraction of non-self weighted SNN edge mass connecting the same type.
Adjusted Rand index (ARI) compares two spectral clusters of that graph to
the planted types. The number of types is supplied to clustering. Weight
is the within-experiment median ADT weight. Entries are means across the
12 experiments from adt_summary.csv.

| Method | Raw abs rho | Residual abs rho | Suppression | WNN purity | ARI | ADT weight |
|---|---:|---:|---:|---:|---:|---:|
| dsb | 0.76605 | 0.06931 | 0.90936 | 0.97268 | 0.96493 | 0.61920 |
| CLR | 0.76605 | 0.18301 | 0.76104 | 0.97575 | 0.95891 | 0.60893 |

Use dsb with matched empties and reviewed controls when ambient association
is the concern. With no empties disclose the CLR limitation. Strong marker
recovery and high neighborhood purity coexisted with false positives.
Require a separately calibrated donor-level test before making ADT claims.
Check WNN weights by donor and type, compare single-view graphs and repeat
with held-out donors before claiming a multimodal advantage.
