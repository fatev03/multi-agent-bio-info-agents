# External Tools, Engines & Skills Integration Roadmap

Consolidated cherry-pick map for `~/Desktop/bioinfo-agent-system`.

| Resource | Phase | Integrated / Cherry-Picked | Skipped / Guarded |
| :--- | :--- | :--- | :--- |
| **`ClawBio/geo-fetch`** | **v1 (Active)** | Size-only GEO verification (`Content-Length` + `filelist.txt`), `n_samples` rate-limit check, deterministic metadata parser | Ban on false `"MD5-verified"` claims for GEO |
| **`deployhq/review-council`** | **v1 (Active)** | Tier A `[verified]` un-overridable gates, advisory cross-family refutation pass, dual timeout/budget caps, `.claude/learnings.md` | Never let learnings suppress Tier A gates |
| **`xomicsdatascience/odda`** | **v1 Security + v2 Proteomics** | Reader/Actor JSON isolation for untrusted text, SHA-256 script lock tied to critic sign-off; v2 containerized `DIA-NN`/`MaxQuant` | Full Apptainer/PyQt6 stack skipped for v1 |
| **`AstraZeneca/cellatria` (`CellExpress`)** | **v1 Pattern + v2 scRNA-seq** | Two-phase QC (`--only_qc` empirical check before thresholds), loud fail on blank/NA/NaN thresholds, raw `counts_qced` vs normalized separation; v2 pinned container backend | Default chatbot orchestrator skipped |
| **`google-deepmind/science-skills`** | **v1 (Install 8)** | `ensembl`, `reactome`, `string` (Taxon ID), `gtex`, `hpa`, `opentargets`, `embl-ebi-ols`, `pubmed` + `--output` rule + `citation.bib` | Epigraphy, PyMOL/PDB/FoldSeek, full 40-skill dump |
| **`phylobio/BiomniBench-DA`** | **v1 Eval & Calibration** | Selective 6–8 small tasks (calibration + held-out), 5-axis `trace.md` output in Agent 7, ordinal 100-pt rubric grading | Full 83 GB download, replacing harness with `Biomni` |
| **`wapsyed/nature-news-and-views-style`** | **v1 Stage 5 Slot** | Drop-in `templates/viz_theme/` editorial styling for `QC_Report.pdf` & vector+300 DPI figures | "No Cosmetic Distortion" rule prevents hiding outliers/CI/n |
| **5 Canonical R/Bioconductor Engines** | **v1/v2 Stage 3 (Active)** | `MultiAssayExperiment` (`sampleMap`+`prepMultiAssay()`), `metafor` (`rma()`), `MOFA2`, `mixOmics` (DIABLO/MINT/Multilevel), Seurat WNN (`FindMultiModalNeighbors`) | Ad-hoc manual multi-assay merges & MINT-as-late-fusion error |
| **`Mirix-AI/MIRIX`** | **Calibration Branch Only** | Offline `AutoDream` wrangling-error distillation on `calibration/v1` branch with provenance citations | Killed before `v1.0-frozen`; never edits `CLAUDE.md` or gates |
| **`theislab/cellink` + `HiData`** | **v2 (sc-Genetics)** | `cellink-tools` (`HiData` `hd.G`/`hd.C`, `.hd.zarr`), eQTL/coloc/GWAS wrappers + binary pre-checks | `cellink-luo` (wrong package), legacy `DonorData` API |
| **`PharMolix/OpenBioMed` & `GPTomics/bioSkills`** | **v2 (Selective)** | OpenBioMed: `cellxgene-census-query`, `scanpy`/`scvi`, `pyOpenMS`/`MSFragger`; bioSkills: `multi-omics-integration` 5-skill category | Drug discovery/docking/ADMET, duplicate DB skills, full repo installs |
