#!/usr/bin/env python3
"""PreToolUse guard: confine each pipeline subagent to its stage paths, keep visual release out of its hands and
keep credentials out of every tool call.

Decisions are deterministic and depend only on agent_type and the resolved target path:
- credentials (main thread and subagents alike): a call is denied when it carries the value of a secret environment
  variable, passes a credential in a URL or a db_query parameter, or, in Bash, expands or prints a secret variable, dumps
  the environment or reads a credential file (.env, .netrc, private keys, cloud and CLI logins). Naming a variable, loading
  a file with `source` and testing ${NAME:+set} stay allowed. Only scripts/db_proxy.py attaches credentials. This is a
  tripwire for plain spellings, not a sandbox: obfuscated shell code is not analysed;
- otherwise the main thread is never restricted here, including a session started with --agent: Claude Code sets
  agent_type there too, but adds agent_id only inside a subagent, so agent_id is what marks a subagent;
- subagents never write shared repository files (scripts/, schemas/, CLAUDE.md, .claude/, ...);
- inside runs/<run>/ each role may write only its documented scope (.claude/agents/<role>.md), and no role
  may write validator- or reviewer-owned files (gate files, review records, frozen upstream copies);
- targets are resolved with realpath, so '..' segments and symlinks cannot reach a forbidden folder;
- no subagent may write a visual PASS or a release APPROVED into final_handoff/ (for HANDOFF.json also the
  legacy "status": "APPROVED", checked on the parsed JSON too): only scripts/visual_gate.py verify sets them,
  from a receipt bound to the rendered page hashes. This hook is a tripwire, not the authority:
  visual_gate.verify re-derives release from the files and ignores whatever HANDOFF.json says;
- Bash: subagents may not attest a visual inspection (visual_gate.py attest) or start the page inspection
  (run_critic.py --visual-pages); those belong to a human and the orchestrator;
- an unparseable payload is denied (fail closed).
Other writes through Bash are outside this hook's reach; Tier A gates still hash-check the evidence.
"""
from __future__ import annotations

import json
import os
import re
import sys
from fnmatch import fnmatch
from pathlib import Path

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _common import MODALITY_ANALYSTS, emit, project_root, read_payload  # noqa: E402

STAGE_DIRS = ("01_download", "02_qc_and_prep", "03_confounders", "04_results", "05_review", "final_handoff",
              "upstream")
# Written only by scripts (validators, run_critic, run_geo) or the orchestrator: never by a subagent's Write.
PROTECTED = ("01_download/design_gate.json", "02_qc_and_prep/threshold_gate.json", "04_results/integration_gate.json",
             "05_review/critic_gate_*", "05_review/raw_*", "05_review/evidence_manifest_*", "05_review/tier_a_block_*",
             "05_review/release_decision.json", "05_review/reviewer_substitution.json", "05_review/policy_snapshot/*",
             "05_review/visual_inspection_receipt*", "05_review/visual_receipts*", "05_review/visual_receipts/*",
             "05_review/claim_audit/*", "04_results/db_queries/provenance", "04_results/db_queries/provenance*",
             "04_results/db_queries/*/provenance/*", "05_review/visual_transcripts/*", "05_review/visual_pages/*", "upstream/*", "agent_events.jsonl")
# Release fields only scripts/visual_gate.py may set to their passing values. HANDOFF.json also carries the legacy
# top-level "status"; claims tables elsewhere in final_handoff/ may legitimately say "status": "APPROVED".
RELEASE_CLAIM = re.compile(r'"release_status"\s*:\s*"APPROVED"|"visual_inspection"\s*:\s*"PASS"')
HANDOFF_CLAIM = re.compile(RELEASE_CLAIM.pattern + r'|"status"\s*:\s*"APPROVED"')
CLAIM_VALUES = {"release_status": "APPROVED", "visual_inspection": "PASS", "status": "APPROVED"}
# Script path, `-m scripts.audit_claims` / `-m audit_claims`, or a direct attest_selectors call. `--at` also catches
# shortened options; audit_claims.py itself refuses them (allow_abbrev=False), this is the second barrier.
SELECTOR_SIGNOFF = re.compile(r"\baudit_claims\b[^;&|]*--at|\battest_selectors\b")
VISUAL_SIGNOFF = re.compile(r"visual_gate\.py\b[^;&|]*\battest\b|run_critic\.py\b[^;&|]*--visual-pages\b")
ROLE_SCOPE = {
    "gatekeeper-scout": ("01_download/*", "execution_plan.json"),
    "qc-analyst": ("02_qc_and_prep/*",),
    "stat-modeler": ("03_confounders/*", "04_results/*", "05_review/stage2_*.md", "02_qc_and_prep/matrix_registry.json"),
    "integration-specialist": ("04_results/*", "05_review/stage3_*"),
    "bio-interpreter": ("04_results/scientific_interpretation.md", "04_results/scientific_claims.csv",
                        "04_results/db_queries/*", "references/*"),
    "handoff-compiler": ("final_handoff/*", "05_review/proposed_validations.md"),
}
for _role in MODALITY_ANALYSTS:
    ROLE_SCOPE[_role] = ("02_qc_and_prep/*", "03_confounders/*", "04_results/*", "05_review/stage2_*.md", "config*.json")
WHY = {
    "04_results/claims_table.csv": "Stage 2 claims_table.csv is hash-locked Gate A evidence",
    "04_results/differential_expression.csv": "the Stage 2 primary table is hash-locked Gate A evidence",
}


# Same names and pattern as scripts/db_proxy.py (scripts/test_hooks.py checks they agree).
SECRET_ENV = ("NCBI_API_KEY", "GEMINI_API_KEY", "GOOGLE_API_KEY", "OPENAI_API_KEY", "ANTHROPIC_API_KEY")
SECRET_NAME = re.compile(r"[A-Z][A-Z0-9_]*(?:API_KEY|ACCESS_KEY|SECRET_KEY|PRIVATE_KEY|_TOKEN|_SECRET|_PASSWORD|_PAT)")
MIN_SECRET = 8
_NAME = SECRET_NAME.pattern + r"(?![A-Z0-9_])"
EXPANSION = re.compile(r"\$(?:" + _NAME + r"|\{[!#]?" + _NAME + r"(?!:?\+[^}$]*\})[^}]*\})")
ACCESSOR = re.compile(r"(?:environb?\s*(?:\[|\.\s*(?:get|pop)\s*\()|getenv\s*\(|ENV\s*(?:\[|\.fetch\s*\()|process\.env\s*\[)"
                      r"\s*b?['\"]" + _NAME + r"|process\.env\." + _NAME)
ASSIGNMENT = re.compile(r"(?:^|[\s;&|(])(?:export\s+)?" + _NAME + r"=(?!\s|$|[;&|)]|''|\"\"|\$)")
ENV_DUMP = re.compile(r"(?:print|dumps?|repr|str|log|write|cat|stringify)\s*\([^)]*(?:os\.environ\b(?!\s*[.\[])|"
                      r"os\.environ\.(?:items|values|copy)|Sys\.getenv\(\s*\)|process\.env\b(?!\s*[.\[]))|"
                      r"/proc/[^/\s]+/environ")
CREDENTIAL_QUERY = re.compile(r"(?:[?&]|--(?:param|form)[=\s]+['\"]?)(?:api[-_]?key|access[-_]?(?:key|token)|auth[-_]?token|"
                              r"client[-_]?secret|password)=[^&\s'\"]", re.I)
CREDENTIAL_FILE = re.compile(
    r"(?:^|[\s/'\"=<>:@])(?:\.env(?:\.(?!example|sample|template|dist)[\w-]+)?|\.envrc|\.netrc|_netrc|\.pgpass|\.Renviron|"
    r"\.aws/credentials|\.config/gh/hosts\.yml|\.codex/auth\.json|\.gemini/oauth_creds\.json|"
    r"application_default_credentials\.json|credentials\.json|id_(?:rsa|ed25519|ecdsa)|[\w.-]+\.(?:pem|p12|pfx))"
    r"(?=$|[\s'\";|&)<>:])")
# Commands that may name a credential file: they load, test or remove it without showing it.
QUIET = {"source", ".", "ls", "test", "[", "[[", "stat", "chmod", "touch", "rm", "echo", "printf"}
SEGMENT = re.compile(r"\|\||&&|[;|&\n`]|\$\(|(?<![\w$])\(")
PREFIX = re.compile(r"^(?:\w+=\S*\s+|(?:sudo|command|exec|time|nohup|then|do|else)\s+)+")


def shell_exposure(command: str) -> str | None:
    if EXPANSION.search(command) or ACCESSOR.search(command):
        return "it expands a secret environment variable (test its presence with ${NAME:+set})"
    if ASSIGNMENT.search(command):
        return "it puts a credential value on a command line"
    if ENV_DUMP.search(command):
        return "it dumps the environment, which holds credentials"
    for part in SEGMENT.split(command):
        part = PREFIX.sub("", part.strip())
        words = part.split()
        if not words:
            continue
        head, rest = os.path.basename(words[0]), words[1:]
        redirects = next((i for i, w in enumerate(rest) if re.match(r"\d?[<>]", w)), len(rest))
        args = rest[:redirects]
        if head == "printenv" and (not args or any(SECRET_NAME.fullmatch(a) for a in args)):
            return "it prints environment variables that hold credentials"
        if head in ("env", "set", "export", "declare", "typeset") and all(
                head != "set" and a in ("-p", "-x", "-px", "-xp", "-0") for a in args):
            return "it dumps the environment, which holds credentials"
        if head in ("declare", "typeset", "export") and "-p" in args and any(SECRET_NAME.fullmatch(a) for a in args):
            return "it prints environment variables that hold credentials"
        if CREDENTIAL_FILE.search(part) and head not in QUIET and words[:2] != ["git", "check-ignore"]:
            return "it reads or copies a credential file"
    return None


def _strings(obj):
    if isinstance(obj, str):
        yield obj
    elif isinstance(obj, dict):
        for v in obj.values():
            yield from _strings(v)
    elif isinstance(obj, list):
        for v in obj:
            yield from _strings(v)


def secret_exposure(tool: str, tool_input: dict) -> str | None:
    """Why this call would expose a credential, or None. Reasons never contain the value."""
    texts = list(_strings(tool_input))
    for name, value in os.environ.items():
        if len(value) >= MIN_SECRET and SECRET_NAME.fullmatch(name) and any(value in t for t in texts):
            return f"it carries the value of {name}"
    if tool == "Bash":
        command = tool_input.get("command")
        if isinstance(command, str):
            return "it passes a credential in a URL or parameter" if CREDENTIAL_QUERY.search(command) \
                else shell_exposure(command)
    if tool == "WebFetch" and CREDENTIAL_QUERY.search(str(tool_input.get("url") or "")):
        return "it passes a credential in a URL"
    if tool in ("Read", "Grep"):
        target = str(tool_input.get("file_path") or tool_input.get("path") or "")
        if target and (CREDENTIAL_FILE.search(target) or CREDENTIAL_FILE.search(os.path.realpath(target))):
            return "it reads a credential file"
    return None


def written_text(tool_input: dict) -> str:
    parts = [tool_input.get("content"), tool_input.get("new_string"), tool_input.get("new_source")]
    parts += [e.get("new_string") for e in tool_input.get("edits") or [] if isinstance(e, dict)]
    return "\n".join(p for p in parts if isinstance(p, str))


def json_claims(obj) -> bool:
    """True when parsed JSON sets a release field to its passing value anywhere (catches escaped spellings)."""
    if isinstance(obj, dict):
        return any(CLAIM_VALUES.get(k) == v for k, v in obj.items() if isinstance(v, str)) or \
            any(json_claims(v) for v in obj.values())
    if isinstance(obj, list):
        return any(json_claims(v) for v in obj)
    return False


def claims_release(inner: str, text: str) -> bool:
    if inner == "final_handoff/HANDOFF.json":
        if HANDOFF_CLAIM.search(text):
            return True
        try:
            return json_claims(json.loads(text))
        except ValueError:
            return False                               # an Edit fragment: the pattern above is the check
    return bool(RELEASE_CLAIM.search(text))


def decide(payload: dict | None) -> str | None:
    """None to allow, else the reason for denying."""
    if payload is None:
        return "hook payload was not valid JSON; refusing the write (fail closed)"
    exposed = secret_exposure(payload.get("tool_name"), payload.get("tool_input") or {})
    if exposed:
        return (f"credential guard: refused because {exposed}. Secrets stay in the environment; scripts/db_query.py "
                "attaches them through scripts/db_proxy.py")
    agent = payload.get("agent_type")
    if not agent or not payload.get("agent_id"):
        return None
    tool_input = payload.get("tool_input") or {}
    if payload.get("tool_name") == "Bash":
        command = tool_input.get("command")
        if isinstance(command, str) and SELECTOR_SIGNOFF.search(command):
            return (f"{agent} may not sign the selector review: a reviewer other than the claim's author does, through the "
                    "orchestrator. Return the derived tables and STATUS: NEEDS_USER.")
        if isinstance(command, str) and VISUAL_SIGNOFF.search(command):
            return (f"{agent} may not sign off visual inspection: a human attests with visual_gate.py attest and the "
                    "orchestrator runs run_critic.py --visual-pages. Return STATUS: NEEDS_USER with the release "
                    "still BLOCKED_PENDING_VISUAL_REVIEW.")
        return None
    if payload.get("tool_name") in ("Read", "Grep", "WebFetch"):
        return None                                   # read-only tools: only the credential guard applies
    target = tool_input.get("file_path") or tool_input.get("notebook_path")
    if not isinstance(target, str) or not target:
        return f"{agent}: write target missing from tool_input"
    root = project_root(payload)
    base = payload.get("cwd") or str(root)
    real = Path(os.path.realpath(os.path.join(base, os.path.expanduser(target))))
    try:
        rel = real.relative_to(root)
    except ValueError:
        return None                                   # outside the project: scratch space
    parts = rel.parts
    if len(parts) < 3 or parts[0] != "runs":
        return f"{agent} may not write shared repository files ({rel}); only its run folder"
    run_name, inner = parts[1], "/".join(parts[2:])
    if any(fnmatch(inner, pat) for pat in PROTECTED):
        return f"{agent} may not write {inner}: it is produced by a validator, reviewer or the orchestrator"
    if inner.startswith("final_handoff/") and claims_release(inner, written_text(tool_input)):
        return (f"{agent} may not write a visual PASS or release APPROVED into {inner}: run "
                "scripts/visual_gate.py verify, which sets them only from a receipt bound to the rendered pages")
    if agent == "gatekeeper-scout" and run_name.startswith("_"):
        return None                                   # staging folders such as runs/_staging_<study>
    if agent == "stats-specialist":
        if parts[2] in STAGE_DIRS:
            return f"stats-specialist writes only to a fresh diagnostic folder, not {parts[2]}/"
        return None
    scope = ROLE_SCOPE.get(agent)
    if scope is None:
        if parts[2] in STAGE_DIRS:
            return f"{agent} is not a pipeline role and may not write run stage folders ({parts[2]}/)"
        return None
    if any(fnmatch(inner, pat) for pat in scope):
        return None
    reason = WHY.get(inner, f"{inner} is outside its stage scope ({', '.join(scope)})")
    return f"{agent} may not write {run_name}/{inner}: {reason}"


def main() -> int:
    payload = read_payload()
    reason = decide(payload)
    if reason:
        emit({"hookSpecificOutput": {"hookEventName": "PreToolUse", "permissionDecision": "deny",
                                     "permissionDecisionReason": reason}})
    return 0


if __name__ == "__main__":
    sys.exit(main())
