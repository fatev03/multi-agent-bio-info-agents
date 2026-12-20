# multi-agent-bio-info-agents
multi agent bio info agents

## Numeric integrity

Before QC, configure `BIOINFO_ANCHORS` as a stable absolute directory outside
the run tree. The default is `~/.local/state/bioinfo/attempts`. Use the same
protected directory and environment for preparation, modeling and verification.
Each run has a mode 0700 subdirectory keyed by the SHA-256 digest of its
canonical JSON-encoded absolute path. Keep the path stable after registration.
Back up this store separately. Restoring a run to an earlier attempt or losing
a commitment blocks release.

The operator controls the store and the environment. The application uses
fcntl locks and exclusive, append-only event publication for rule registration,
plan approval and every attempt start and outcome. Local filesystem permissions
cannot protect against an administrator or writer able to erase or replace both
histories. That threat requires an independently signed remote write-once
(WORM) log. Keep live runs on one clean Git revision with unchanged raw inputs.

Clone checks cover exact duplicates and multiplicative scaling, including
negative scales and matching zeros. The screen requires absolute Pearson
correlation above 0.9999 and a standard deviation of nonzero ratios at most
0.000001 times the absolute mean ratio. General affine shifts with a nonzero
intercept are outside the detector's scope.

Reports include **Null, Excluded & Discordant**. Long exclusion lists use
a summary and the complete `numeric_integrity.txt` manifest. Release checks
compare the disclosure with PDF text extracted by Poppler (`pdftotext`) and
HTML body text. Text extraction cannot establish visual legibility or detect
every CSS or PDF overlay. Inspect the rendered pages before approval.
