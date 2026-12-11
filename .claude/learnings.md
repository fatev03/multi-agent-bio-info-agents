# Project Learnings (Conventions & Fingerprinted Suppressions)

Loaded by `scripts/run_critic.py` unless `--ignore-learnings` is passed.
**Hard Rule:** Entries here can ONLY inform Tier B soft warnings and style conventions. They can NEVER suppress or override a Tier A `[verified]` deterministic gate failure.

## Conventions
- `CONV-001`: Always pass explicit `ncbi_taxon_id` (e.g., `9606` for human, `10090` for mouse) inside `execution_plan.json` so `string-database` runs autonomously.
- `CONV-002`: Strip Ensembl version suffixes (`.12`) into a separate `ensembl_gene_id_base` column while preserving the original raw feature ID column.
- `CONV-003`: Save all publication-facing figures via `templates/viz_theme/` in both `.pdf` (vector) and `.png` (300 DPI).

## Fingerprinted Suppressions
<!-- Format: - `SUPP-XXX` [fingerprint: <stage>:<check_id>]: <reason> (expires: YYYY-MM-DD) -->
