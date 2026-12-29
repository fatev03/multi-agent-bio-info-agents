---
name: geo-bulk-rnaseq
description: Use when analyzing a GEO bulk RNA-seq study with deposited count matrices and donor metadata. Not for single-cell, proteomics, or metabolomics.
---

# GEO bulk RNA-seq

1. **Matrix Discipline (`02_qc_and_prep/matrix_registry.json`):**
   - Follow `registry()` in [run_geo.py](../../../scripts/run_geo.py). Preserve the deposited archive for provenance. Use `01_download/raw_selected_counts.csv` for QC and filtering, then `02_qc_and_prep/counts_qced.csv` for the filtered raw integer model input.
   - The runner calculates exploratory PCA on log2(1 + CPM) in memory. Register any additional VST or rlog matrices separately for visualization. Never feed them into count-based differential expression.
2. **Design & Estimability:**
   - Validate 1-to-1 sample ID join and contrast estimability via `scripts/validate_design.py` before modeling.
   - Model repeated donors explicitly (`duplicateCorrelation`, mixed-effects, or donor blocking).
3. **Zero & Missingness Discipline:**
   - Report gene-level and sample-level zero fractions and library sizes; never claim zero plots prove MAR vs. MNAR.

## Deeper QC and method sensitivity

- Use the GEO runner's `prepare --deep-qc` option for raw integer counts. Review the unfiltered sample scorecard, positive-count distributions, zero fractions, read concentration, the sample correlation and distance matrices, and labeled PCA before committing the gene filter. Record the exact evidence examined and any flags or exclusions.
- Treat fixed-seed UMAP and sample correlations as exploratory. Use the same sample labels throughout, report the transformation and features used, and distinguish low-depth alerts from exclusion decisions. Record read-level QC as unavailable unless sequencing reads or an appropriate upstream QC report are supplied.
- For a sensitivity comparison, use the pinned edgeR TMM quasi-likelihood fit on the same eligible sample set, additive design, and contrast. Compare effect direction and magnitude and record threshold disagreements. Mark numerical p-value underflow and retain model warnings. A matched refit measures sensitivity within the same data and cannot establish independent replication.
