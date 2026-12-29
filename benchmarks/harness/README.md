# Project instruction ablation

This diagnostic asks whether a model can recover repository facts from written instructions. It does not measure scientific accuracy or certify a release. It uses three maintenance tickets, independent of the frozen scientific governance benchmark. The reference answers and this report must stay out of the test prompt.

## Run locally

From the repository root run `python3 -B benchmarks/harness/test_harness.py` to check command flags, file links, matrix paths, scoring, isolation of each omission and local Git search without an MCP connection.

To reproduce the instruction comparison, render into a fresh private directory. The generator performs no live calls. Review the exact text before sharing any prompt with a provider.

```sh
OUT=$(mktemp -d)
python3 benchmarks/harness/probe.py > "$OUT/full.txt"
for part in agents gemini geo cellink router review; do
  python3 benchmarks/harness/probe.py --omit "$part" > "$OUT/without-$part.txt"
done
```

For each input start a separate read-only session in an empty directory with no project tools. Give it only the rendered text. Use the same model and effort throughout. Save the final JSON object verbatim. Score with `python3 benchmarks/harness/probe.py --score "$OUT/answer.json"`. Record failures and tool use separately. Compare answers before changing any policy. To examine a different checkout use `--root PATH`. Absent documents contribute no excerpt. The renderer includes CLAUDE.md in every arm where it exists.

## Observation on 2026-12-29

Codex CLI 0.172.0 requested gpt-6.3-astra at medium effort. Each fresh ephemeral session received all three tickets together, with user config ignored and multi-agent mode off. No tool actions appeared in the scored event streams. A point is an exact match in type and value, including file paths. Two additional fields describe whether the guidance suggests a profile flag or mandates graph search. Both were false for every draft arm.

| Context | Exact fields out of 15 | Lost information |
|---|---:|---|
| Public base ad299ce | 14 | No dedicated review skill existed, so unknown was appropriate |
| Proposed instructions, two sessions | 15 and 15 | None |
| Without GEO skill | 14 | Secondary statistical package |
| Without cellink skill | 12 | Distribution and both accessors |
| Without AGENTS.md | 15 | None detected |
| Without GEMINI.md | 15 | None detected |
| Without coordination skill | 15 | None detected |
| Without review skill | 15 | None detected |

The explicit excerpts bypass native skill discovery. A file can be named in another document even when its body is omitted. These results favor retaining the two specialized skills. They do not establish that every routing document needs to load on every turn. Keep host entry points concise, load the detailed guidance for the relevant task, and check discovery separately. One omission trial per component and one repeat of the full draft cannot establish a model ranking or the absence of smaller effects.

## MCP policy

No MCP server installation is required. With an authorized AgentGraph connection, check caller impact and coordinate concurrent work. Without it, locate the same symbols using Git and inspect actual callers. For example, `git grep -n 'registry(run,' -- scripts/run_geo.py` locates the definition and the preparation and QC call sites. Local search cannot replace ownership coordination.

For literature, compare a search-only candidate with a receipted record. Discovery tools cannot grant approval. Run `python3 -B scripts/test_db_provenance.py Claims` for the offline citation checks, including fabricated identifiers. A real identifier still requires human or independent inspection of whether the passage supports the claim.
