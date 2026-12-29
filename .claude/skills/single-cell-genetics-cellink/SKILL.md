---
name: single-cell-genetics-cellink
description: Use when analyzing single-cell datasets paired with donor genotypes or GWAS summary statistics using cellink and HiData.
---

# Single-Cell Genetics & Multi-Donor Alignment (cellink + HiData)

1. **Package & API Rules:**
   - Check the approved environment for [cellink-tools](https://github.com/theislab/cellink) and record its version. A missing dependency is a setup issue. Never substitute `cellink-luo` or change a frozen environment.
   - Use the `HiData` API (`hd.G` for donor/group level, `hd.C` for cell `AnnData`/`MuData`, `cl.io.write_hd` to `.hd.zarr`), NOT legacy `DonorData`.
   - Verify required external tools and their versions (`plink2`, `tensorQTL`, `jaxQTL`, `SAIGE-QTL`, `LDSC`, `MAGMA`) before planning steps that depend on them.
2. **QC & Modeling:**
   - Audit donor ID intersection between `hd.G` and `hd.C`, plus minimum cells per donor per cell type before eQTL mapping.
   - Overlap alone cannot establish a shared signal. Require colocalization (`PP.H4`) or LD-aware fine-mapping before linking a GWAS signal to a cell-type eQTL.
