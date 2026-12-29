---
name: neon-orchestration
description: Coordinate independent work across Gemini, Claude Code and Codex when a task needs multiple owners or an independent challenge.
---

# Independent handoffs

Preserve the complete original request and its corrections. Pass a pointer to the approved source or the exact text, the base revision, relevant artifacts, write scope and the observable outcome. Keep hypotheses separate from instructions. Let the worker choose its approach.

When Gemini leads, it coordinates and integrates. Native Claude Code roles run scientific stages under [CLAUDE.md](../../../CLAUDE.md). Codex can handle isolated engineering work or independent review. Use the configured role and honor explicit model choices. Stop on a refusal or missing permission and record the blocker. Never rephrase to bypass a safeguard.

Use separate worktrees for independent writers and separate run directories for independent studies. Keep dependent stages sequential. Confirm ownership before editing. If AgentGraph is configured for this checkout, check its inbox and claims, use impact for shared changes and release your own claims when finished. A missing MCP connection cannot establish exclusive ownership. Never expand access to make a tool work.

Inspect the actual diff and rerun the relevant check. For gates follow [independent review](../neon-scientific-review/SKILL.md). Preserve failed attempts, disagreements and the last verified checkpoint.
