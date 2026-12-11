# Agent weak-point review (2026-12-10)

Evidence: the 7 role definitions, the 4 runs in `runs/`, the Gate A logs, and the role probes in `runs/2026-12-10_GSE60450_luminal/evaluation/`. All six roles scored 100% on their closed-book probes. Every weakness below therefore appeared during real runs, at the joins between roles and files, not in the reasoning tests.

## Weak points and fixes

| # | Role | Weak point | Evidence | Fix |
|---|---|---|---|---|
| 1 | all | Three agents had two definition files declaring the same `name:` (`gatekeeper-scout 2.md`, …). The stale copies lacked the `geo_scout.py` entry point, the `--out` paths, and `--verify-approved`. Which copy loads is undefined. | `.claude/agents/` | Moved the stale copies (plus `CLAUDE 2.md`, `run_critic 2.py`, `validate_design 2.py`) to `.archive/duplicates_2026-12-10/`. |
| 2 | all | No machine-checked preconditions. Each role trusted that upstream files existed and were current. | Gate A round 1 on GSE60450 live found 4 blockers that a script could have caught | New `scripts/stage_preflight.py` (Tier A, cumulative). Every agent runs it first and stops on BLOCK. |
| 3 | all | No structured progress signal or return format, so there was nothing to watch and no consistent hand-back. | — | New `scripts/agent_events.py` telemetry plus a ≤15-line `STATUS: DONE/BLOCKED/NEEDS_USER` return contract in every agent. |
| 4 | qc-analyst | Told to use a `--only_qc` flag that does not exist. In practice empirical QC and thresholds ran in one pass. | Finding `QC_THRESHOLD_SEQUENCE`; `run_geo.py` has `prepare` / `approve-qc` | The agent now names the real two commands and requires a dated `qc_decision.json` citing observed numbers. Preflight checks that the decision postdates the empirical QC. |
| 5 | qc-analyst | Missingness computed along the wrong axis: blank `na_fraction` for every gene, and sample IDs mixed in as rows. | Finding `QC_MISSINGNESS_AXIS` | Explicit per-feature vs per-sample file contract. Preflight asserts finite values, no sample rows, and a row count equal to the source features. |
| 6 | qc-analyst | The deposited source archive was left out of `matrix_registry.json`. | Finding `MATRIX_REGISTRY_SOURCE` | Required in the agent. Preflight checks every registry path exists and that a `01_download/` source is registered. |
| 7 | gatekeeper-scout | Size verification was claimed without saving `Content-Length` and without saying that GEO's filelist did not list the file. | Finding `SOURCE_SIZE_VERIFICATION` | The agent must save headers and filelist and record `filelist_covers_file`. |
| 8 | gatekeeper-scout | Manifest sample IDs contained literal quote characters, giving 0/8 exact matches against metadata. | Airway live-critic README; preflight flags this in `GSE52778_airway_live` | ID-hygiene rule. Preflight requires an exact 1:1 match between manifest and `samples.csv`. |
| 9 | gatekeeper-scout | `execution_plan.json` (holding `ncbi_taxon_id`) is missing from the GEO live run, so Stage 4 could not start safely. | `GSE60450_luminal_live` | Made a required output. Preflight blocks Stage 4 without a taxon ID. |
| 10 | stat-modeler | Residual df = 3 with n=2 per group. PyDESeq2 warned that dispersion is poorly estimated, yet neither proposal says so. It survived only as a PASS-reviewer caveat. | `runtime.json`, `stage2_proposal.md` in both live runs | A small-sample caveat paragraph is now mandatory and model warnings must be copied into the proposal. Preflight `gate_a` checks for it. |
| 11 | bio-interpreter | Told to write `04_results/claims_table.csv`, the same file Stage 2 writes and Gate A hash-locks. Running Stage 4 would have overwritten approved evidence and broken `--verify-approved`. | `run_critic.py` hashes `04_results/` | The output is now `04_results/scientific_claims.csv`, and the agent is forbidden to touch `claims_table.csv`. |
| 12 | bio-interpreter | Fetches web/DB text with no injection rule. It could map numeric gene IDs to symbols from memory, and it depends on science-skills that are not installed in `.claude/skills/`. | — | Untrusted-content rule, annotation-backed `id_map.csv`, REST fallback with saved raw responses, tested-universe enrichment, no causal wording. |
| 13 | integration-specialist | Never told to write the `integration_gate.json` that `CLAUDE.md` requires for Gate B. No engine-installed check. τ² is unreliable with few studies. | `CLAUDE.md` step 6 | Scripted gate file with harmonization SHA-256, engine version preflight (`NEEDS_USER` rather than a silent substitution), Knapp–Hartung when k < 5, and a feedback-loop counter file. |
| 14 | handoff-compiler | "Halt" had no defined output, and PASS-with-caveats from reviewers could be dropped. | — | `HANDOFF_BLOCKED.json` on any failure (never a partial `HANDOFF.json`). The claim audit is saved as a file. All reviewer caveats are carried into the log. |
| 15 | critic (Antigravity) | In round 1 it returned PASS and missed all 4 blockers that Codex found. It only sees a bounded inline excerpt. | `critic_gate_stage2_r1.json` | **Not changed** (`run_critic.py` needs live-provider testing). Recommendation: include `zero_audit.csv` head/tail rows and `matrix_registry.json` in its inline set. Note that the new preflight now catches 3 of those 4 deterministically. |

## Preflight against existing runs

| Run | Result |
|---|---|
| GSE60450_luminal_live | Stage 2 PASS. `gate_a` blocks on the missing small-sample caveat. Stage 4 also needs a taxon ID. |
| GSE52778_airway_reviewed | Blocks on the missing `qc_decision.json` and the small-sample caveat. |
| GSE52778_airway_live | Also blocks on quoted manifest IDs and the mock TEST_PASS. |
| GSE60450_luminal (old) | Pre-protocol layout: no registry, no per-feature zero audit, and the manifest lacks `sample_id`. |

These runs are not rewritten. The checks apply to new runs.

## `CLAUDE.md` patch (applied 2026-12-11, after policy snapshots)

`run_critic.py` hashes `CLAUDE.md` into every approval. Editing it makes `--verify-approved` fail for the live GSE60450 run. `GSE52778_airway_reviewed` already fails this check because `CLAUDE.md` changed after that review. This is now fixed: approvals hash a frozen copy in `05_review/policy_snapshot/<stage>_r<N>/`, and the existing runs were backfilled from hash-matching copies. Both live approvals (GSE60450 round 2, airway reviewed) verify under the patched policy with a drift warning. `--strict-current-policy` makes that drift fail. The mock-only `GSE60450_luminal` run cannot be backfilled because no copy of its original policy exists. Applied patch:

```diff
- 2. `qc-analyst` …: Stage 1 two-phase QC (`--only_qc` empirical pass before thresholds), …
+ 2. `qc-analyst` …: Stage 1 two-phase QC (empirical pass, then a separate dated `qc_decision.json` before thresholds), …

  1. Create an isolated run directory: `runs/YYYY-MM-DD_<study_id>/`.
+    - Before every stage, the starting role runs `python3 scripts/stage_preflight.py --run-dir <run_dir> --stage <stage1|stage2|gate_a|stage3|gate_b|stage4|stage5>` (Tier A, cumulative). A BLOCK stops the stage; never create placeholder upstream files to pass it.
+    - Every role logs telemetry with `python3 scripts/agent_events.py --run-dir <run_dir> --role <role> --event <start|artifact|gate|blocked|needs_user|done> --msg "<one line>"`. The orchestrator logs Gate A/B results as `critic-gate-a` / `critic-gate-b`. Watch runs live with `python3 scripts/agent_arcade.py serve`.
+    - Every role returns at most 15 lines starting with `STATUS: DONE|BLOCKED|NEEDS_USER`.

- 3. … first inspect empirical QC distributions (`…/qc_empirical.json`), then commit explicit non-empty thresholds …
+ 3. … first inspect empirical QC distributions (`…/qc_empirical.json`), write a dated `02_qc_and_prep/qc_decision.json` citing the observed numbers in a separate invocation, then commit explicit non-empty thresholds …

- 7. Run `bio-interpreter` (Stage 4) -> strictly cites verified tables, …
+ 7. Run `bio-interpreter` (Stage 4) -> writes `04_results/scientific_interpretation.md` and `04_results/scientific_claims.csv` (never the Stage 2 `claims_table.csv`); strictly cites verified tables, …
```

## Agent Arcade

`python3 scripts/agent_arcade.py serve` → http://127.0.0.1:8765, also available as `agent-arcade` in `.claude/launch.json`. It is read-only and polls every 3 s. Rooms are stages, gates are boss fights against the two critics (findings shown as hits, rebuttals as counters), and preflight failures are weak-spot badges. `build` writes a static snapshot to `runs/agent_arcade.html`.
