# multi-agent-bio-info-agents
multi agent bio info agents

## Numeric integrity

Before QC, configure `BIOINFO_ANCHORS` as a stable absolute directory outside
the run tree. The default is `~/.local/state/bioinfo/attempts`. Use the same
protected directory and environment for preparation, modeling and verification.
Each run has a mode 0700 subdirectory keyed by the SHA-256 digest of its
canonical JSON-encoded absolute path. Keep the path stable after registration.
Back up this store separately. Restoring a run to an earlier attempt or losing
a commitment blocks release. Relative paths, paths inside the run, and symlinks
at the root or along its path leave a persistent tamper marker. On macOS only,
the standard /var and /tmp aliases may appear as ancestors.

Preparation commits the allowed rules before empirical QC. Supply a numeric
`filter` object in the intake configuration for proteomics, epigenomics,
single-cell and multiome runs. For proteomics and epigenomics, list proposed
sample exclusions in `exclude_samples` as a mapping from sample ID to reason.
The dated decision must match the registered filters and exclusions. Verification
replays the source measurements, including incomplete protein signal or a
flagged peak-library QC metric for excluded samples. GEO uses its study
configuration and Airway uses fixed thresholds. For paired integration,
pass `--max-features N` during preparation to register a variance cap.
The default keeps all variable features. Independent cohorts use the eligible
intersection. Start a fresh run if the policy is missing or needs to change.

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
use Poppler (`pdftotext`, `pdftohtml`, `pdftocairo`, `pdftoppm`, `pdffonts`) and
Pillow to check PDF text, drawing operations and raster ink for each disclosure
word. Keep disclosure pages text-only except for header and footer rules. Use
the standard Helvetica, Courier or Times fonts without embedding, at a contrast
of at least 4.5:1 on white. Overlapping glyphs block release.
HTML disclosure checks accept only the tags, attributes and styles that the
schematics use. Comments and self-closing syntax on non-void tags are rejected.
These checks cannot establish legibility in every viewer. Inspect the
rendered pages before approval.

The claim audit reads each clause for significance, removal and retention and
compares its count with the ledger, in digits or words. Naming a retained
sample, donor or feature as excluded blocks release, including in prose about a
leave-one-out fit. The audit also reads text, claim, comment, description,
finding and result columns of CSV and TSV files in the intake, QC, confounder
and handoff folders. It is a pattern check, not a substitute for review.
