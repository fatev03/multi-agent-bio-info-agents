---
name: neon-scientific-review
description: Review frozen scientific evidence, investigate unsupported claims and distinguish a Gate A or Gate B result from release approval.
---

# Independent review

Start from the original question and frozen evidence without the author's verdict. Use a fresh reviewer who did not create the artifact. Name the strongest alternative explanation and a check that would distinguish it. Trace consequential numbers to the exact table, units and independent donors. For predictive claims check subject separation and whether learned preprocessing used held-out data.

For literature claims obtain a receipted PubMed or Europe PMC record through `scripts/db_query.py`. Compare title, identifiers, authors and year where available. Read the relevant passage to establish what the paper supports. Separate identifier verification from claim support. If support is unavailable, mark the claim unresolved. MCP previews and generated summaries are discovery aids only.

Follow the stage commands and round limits in [CLAUDE.md](../../../CLAUDE.md). Use `scripts/run_critic.py --help` for this checkout's adapters and options. The explicit Codex overrides are `--codex-model` and `--codex-effort`. Keep the configured defaults unless a change is authorized. Both Codex and Google reviewers must assess the same frozen evidence. Preserve dissent. Never reroll a failed verdict or weaken Tier A.

Fixture `TEST_PASS` cannot authorize live results. Run the required claim and selector checks. A text review cannot attest rendered pages. Use the qualifying `--visual-pages` or human attestation path and require `scripts/visual_gate.py verify` for release.
