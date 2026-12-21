#!/usr/bin/env python3
"""Deterministic claim-vs-table auditor and trace writer for Stage 5.

Usage:
  audit_claims.py --run-dir <run> [--fixture] [--out-dir <dir>]
  audit_claims.py --run-dir <run> --selectors                                   show what a selector review signs
  audit_claims.py --run-dir <run> --attest-selectors <digest> --reviewer <name> [--verdict FAIL]
  audit_claims.py --self-test

CSV metric_key forms (Stage 4 summary/database claims):
  <column>                      row key = the claim's feature_id
  <row key>:<column>            row found by first column / feature_id / sample_id / term_id / entrez_id
  <sel>&<sel>...:<column>       rows selected by conditions, e.g. query_key=milk&rank=1:hit_count
  @count  |  @count[<sel>&...]  number of rows (optionally matching the conditions)
  where <sel> is <col><op><value>, op in = != >= <= > < (numeric comparison when both sides are numbers).
When several rows are selected, every selected value of <column> must be identical.
A quoted phrase ('...' or "...") that is exactly the title of a cited bib entry is ignored by the
causal-language check (it is a retrieved title, not our wording).

Only titles confirmed by a receipted literature record get that exemption.

Citations and database lookups are checked against the receipt ledger written by scripts/db_proxy.py: a PMID counts
only when a receipted PubMed or Europe PMC response holds its record and the bib title matches. A claim may cite a file
in 04_results/db_queries/ only when it is a receipted response or a table db_proxy.py rebuilds from receipted responses
("db_proxy.py derive"). A live audit refuses fixture receipts; --fixture (offline test runs) accepts them. A field that
repeats the request, or a number the request sent, is never evidence. Whether a selector means what its column says is a
judgement: release needs 05_review/claim_audit/selector_review.json, written by --attest-selectors for exactly these
selectors, receipts and claims (gate_verify.selector_review_errors).

Causal wording FAILs unless 01_download/study_design.json (study_design/1, see validate_design.py) was frozen in the
approved Gate A, declares an interventional design, and the claim is a gene-level result (FDR <= 0.05) of the contrast
whose stated cause is that intervention. No record means no causal claims. Direction words must agree with the sign of
the effect.

Writes claim_audit.csv, claim_audit_summary.json and trace.md into --out-dir (default <run>/05_review/claim_audit) and
always the hash-bound 05_review/claim_audit/claim_audit_receipt.json that release re-verifies
(gate_verify.verify_claims). Exit 0 only if no check FAILs. Nothing large is printed: one summary line plus at most 8
failure lines.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import math
import os
import re
import shutil
import sys
import tempfile
import unicodedata
from collections import Counter, OrderedDict
from datetime import datetime, timezone
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import count_claims  # noqa: E402
import db_proxy  # noqa: E402
import gate_verify  # noqa: E402
import visual_gate  # noqa: E402
from validate_design import study_design_errors  # noqa: E402

TIERS = {"REPLICATED_CONSISTENT", "HETEROGENEOUS_MIXED", "SINGLE_STUDY_ONLY", "EXPLORATORY_HYPOTHESIS"}
# The part of a claim that says which database value it uses, and as what.
SELECTOR_FIELDS = ("claim_id", "statement", "source_table", "feature_id", "symbol", "effect_column", "fdr_column",
                   "metric_key", "metric_value")
INTEGRATION_TIERS = {"REPLICATED_CONSISTENT", "HETEROGENEOUS_MIXED"}
S4_COLS = ["claim_id", "statement", "evidence_tier", "source_table", "feature_id", "symbol", "effect_column",
           "effect_size", "fdr_column", "fdr", "metric_key", "metric_value", "loso_stable", "citation_keys", "caveats"]
AUDIT_COLS = ["source_file", "claim_id", "feature_id", "symbol", "check", "expected", "observed", "status", "detail"]
CONSTANTS = [0.05, 1.0, 10.0]
# Wording that asserts cause and effect: FAIL unless the reviewed design supports it.
CAUSAL_FAIL = re.compile(
    r"\b(?:(?:caused|driven|induced|activated|regulated|controlled|triggered|mediated|repressed|suppressed|inhibited)"
    r"\s+by|causes|caused|causing|drives|drove|"
    r"leads?\s+to|led\s+to|leading\s+to|results?\s+in|resulted\s+in|resulting\s+in|induces|regulates|controls|mediates|"
    r"triggers|triggered|promotes|promoted|activates|represses|suppresses|inhibits|underl(?:ies|ie)|responsible\s+for|"
    r"(?:required|essential|necessary|sufficient)\s+for|causal(?:ly)?\s+(?:role|effect|driver|link\w*|relationship)|"
    r"causative|drivers?\s+of)\b", re.I)
# Words that are often descriptive ("induced genes"): WARN.
CAUSAL_WARN = re.compile(r"\b(cause|drive|driven|driving|induce|induced|regulate|regulated|mediate|trigger|"
                         r"due\s+to|attributable\s+to)\b", re.I)
UP = re.compile(r"\b(?:higher|increased|increases|elevated|greater|enriched|up-?regulated)\b", re.I)
DOWN = re.compile(r"\b(?:lower|decreased|decreases|reduced|depleted|down-?regulated)\b", re.I)
CAUSAL_UP = re.compile(r"\b(?:(?:induced|activated)\s+by|induces|activates|promotes)\b", re.I)
CAUSAL_DOWN = re.compile(r"\b(?:(?:repressed|suppressed|inhibited)\s+by|represses|suppresses|inhibits)\b", re.I)
FOLD_COLUMN = re.compile(r"log2?_?(?:fc|fold)|lfc", re.I)
VERSUS = re.compile(r"\b(?:than|versus|vs\.?|over|against|(?:compared|relative)\s+(?:to|with))\s+(?:in\s+|the\s+)*$", re.I)
SMALL_N = re.compile(r"n\s*=\s*2\b|residual[_ ]?df", re.I)

REL = {
    "claims2": "04_results/claims_table.csv",
    "claims4": "04_results/scientific_claims.csv",
    "de": "04_results/differential_expression.csv",
    "mc": "04_results/method_comparison.csv",
    "idmap": "04_results/db_queries/id_map.csv",
    "bib": "04_results/citation.bib",
    "bib_ref": "references/citation.bib",
    "interp": "04_results/scientific_interpretation.md",
    "study": "01_download/study_design.json",
    "registry": "02_qc_and_prep/matrix_registry.json",
    "qlog": "04_results/db_queries/query_log.json",
    "dbdir": "04_results/db_queries",
    "derived": f"04_results/db_queries/{db_proxy.DERIVATIONS}",
    "design": "01_download/design_gate.json",
    "samples": "01_download/samples.csv",
    "manifest": "01_download/manifest.json",
    "summary": "04_results/analysis_summary.json",
    "sens": "04_results/sensitivity_summary.json",
    "thr": "02_qc_and_prep/qc_thresholds.json",
    "thrgate": "02_qc_and_prep/threshold_gate.json",
    "plan": "execution_plan.json",
    "harm": "04_results/harmonization_manifest.json",
    "proposal": "05_review/stage2_proposal.md",
}


# ----------------------------------------------------------------- helpers
def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def safe_path(run: Path, rel: str) -> Path:
    """Resolve rel inside run; reject absolute, '..', or symlink escapes."""
    if rel is None or not str(rel).strip():
        raise ValueError("empty path")
    rel = str(rel).strip()
    if os.path.isabs(rel) or rel.startswith(("/", "\\", "~")) or re.match(r"^[A-Za-z]:", rel):
        raise ValueError(f"absolute path rejected: {rel}")
    if ".." in Path(rel.replace("\\", "/")).parts:
        raise ValueError(f"path traversal rejected: {rel}")
    root = os.path.realpath(run)
    real = os.path.realpath(os.path.join(root, rel))
    if real != root and not real.startswith(root + os.sep):
        raise ValueError(f"path escapes run directory: {rel}")
    return Path(real)


def fnum(x):
    if x is None:
        return None
    if isinstance(x, bool):
        return None
    if isinstance(x, (int, float)):
        return float(x)
    s = str(x).strip()
    if not s:
        return None
    try:
        return float(s)
    except ValueError:
        return None


def eq(a, b) -> bool:
    if a is None or b is None or math.isnan(a) or math.isnan(b):
        return False
    return math.isclose(a, b, rel_tol=1e-12, abs_tol=0.0)


def fmt(x):
    return "" if x is None else str(x)


def read_csv(path: Path):
    """(columns, rows). A row that is longer or shorter than the header is refused, never padded."""
    with open(path, newline="", encoding="utf-8-sig") as f:
        rd = csv.reader(f)
        cols = [c.strip() for c in next(rd, [])]
        rows = []
        for cells in filter(None, rd):
            if len(cells) != len(cols):
                raise ValueError(f"{path.name} line {rd.line_num}: {len(cells)} cells under {len(cols)} columns")
            rows.append(dict(zip(cols, cells)))
    return cols, rows


def read_json(path: Path):
    with open(path, encoding="utf-8") as f:
        return json.load(f)


class Audit:
    def __init__(self):
        self.rows = []

    def add(self, src, cid, fid, sym, check, expected, observed, status, detail=""):
        self.rows.append(OrderedDict(zip(AUDIT_COLS, [src, cid, fid, sym, check, fmt(expected), fmt(observed),
                                                      status, detail])))

    def counts(self):
        return Counter(r["status"] for r in self.rows)

    def fails(self):
        return [r for r in self.rows if r["status"] == "FAIL"]


# ------------------------------------------------------------- table access
class Table:
    def __init__(self, path: Path):
        self.cols, self.rows = read_csv(path)
        self.index = {}
        first = self.cols[0] if self.cols else None
        self.keycols = []
        for c in [first, "feature_id", "sample_id", "term_id", "entrez_id"]:
            if c and c in self.cols and c not in self.keycols:
                self.keycols.append(c)
        for c in self.keycols:
            d = {}
            for r in self.rows:
                d.setdefault(r[c].strip(), []).append(r)
            self.index[c] = d

    def find(self, key):
        key = str(key).strip()
        for c in self.keycols:  # first column has priority
            hit = self.index[c].get(key)
            if hit:
                return hit
        return []


_SEL = re.compile(r"^(?P<c>[^=!<>]+?)(?P<op>!=|>=|<=|=|>|<)(?P<v>.*)$")


def parse_selectors(text):
    out = []
    for part in text.split("&"):
        m = _SEL.match(part.strip())
        if not m:
            raise ValueError(part)
        out.append((m["c"].strip(), m["op"], m["v"].strip()))
    return out


def select_rows(tbl, sels):
    def ok(row, c, op, v):
        if c not in row:
            raise KeyError(c)
        a, b = fnum(row[c]), fnum(v)
        if a is not None and b is not None:
            return {"=": a == b, "!=": a != b, ">": a > b, "<": a < b, ">=": a >= b, "<=": a <= b}[op]
        s = row[c].strip()
        if op in ("=", "!="):
            return (s == v) == (op == "=")
        raise ValueError(f"non-numeric comparison {c}{op}{v}")
    return [r for r in tbl.rows if all(ok(r, c, op, v) for c, op, v in sels)]


def resolve_csv_metric(tbl, key, fid):
    """Return (value, rows, error) for a CSV metric_key; see module docstring."""
    try:
        if key.startswith("@count"):
            inner = key[len("@count"):].strip()
            if inner and not (inner.startswith("[") and inner.endswith("]")):
                return None, [], "bad @count syntax"
            rows = select_rows(tbl, parse_selectors(inner[1:-1])) if inner else list(tbl.rows)
            return str(len(rows)), [], None
        if ":" in key:
            rk, col = key.rsplit(":", 1)
        elif fid:
            rk, col = fid, key
        else:
            return None, [], "no row key (use <row key>:<column>, selectors or @count)"
        rows = select_rows(tbl, parse_selectors(rk)) if _SEL.match(rk.split("&")[0]) and not tbl.find(rk) else tbl.find(rk)
    except (KeyError, ValueError) as e:
        return None, [], f"bad selector: {e}"
    if not rows:
        return None, [], "no row matches"
    if col not in rows[0]:
        return None, [], f"column {col!r} missing"
    vals = {r[col].strip() for r in rows}
    if len(vals) != 1:
        return None, [], f"{len(rows)} rows disagree on {col}"
    return rows[0][col], rows, None


def strip_cited_titles(statement, keys, bib):
    titles = {re.sub(r"\s+", " ", bib[k].get("title", "")).strip(" {}.").lower() for k in keys if k in bib}
    def drop(m):
        inner = re.sub(r"\s+", " ", m.group(2)).strip(" .").lower()
        return " " if inner and inner in titles else m.group(0)
    return re.sub(r"(['\"‘“])(.+?)(['\"’”])", drop, statement)


_TABLES = {}


def get_table(path: Path):
    k = str(path)
    if k not in _TABLES:
        _TABLES[k] = Table(path)
    return _TABLES[k]


def json_path(obj, dotted):
    cur = obj
    parent = None
    for part in dotted.split("."):
        parent = cur
        if isinstance(cur, dict) and part in cur:
            cur = cur[part]
        elif isinstance(cur, list) and part.isdigit() and int(part) < len(cur):
            cur = cur[int(part)]
        else:
            raise KeyError(dotted)
    return cur, parent


# --------------------------------------------------------- statement numbers
_POW = re.compile(r"(?<![\w.])(?P<m>\d+(?:\.\d+)?)\s*[×x\*]\s*10\s*\^?\s*\{?(?P<e>[-+−–]?\d+)\}?")
_POW10 = re.compile(r"(?<![\w.])10\s*\^\s*\{?(?P<e>[-+−–]?\d+)\}?")
_NUM = re.compile(r"(?<![\w.])(?P<sign>[-−–]?)(?P<mant>\d{1,3}(?:,\d{3})+(?:\.\d+)?|\d+(?:\.\d+)?)"
                  r"(?:[eE](?P<e>[-+−–]?\d+))?(?P<pct>%)?(?![\w])")


def _ival(s):
    return int(s.replace("−", "-").replace("–", "-"))


def extract_numbers(statement: str, drop_terms=(), pmids=()):
    """Standalone numeric tokens: list of dicts(text, value, dec, exp, pct, signed). pmids: receipted citations."""
    s = statement
    for t in sorted({t for t in drop_terms if t}, key=len, reverse=True):
        s = s.replace(t, " ")
    s = count_claims.citations(s, pmids)[0]
    s = re.sub(r"\bPMC\d+", " ", s)
    s = re.sub(r"\b(?:Fig(?:ure)?s?|Tables?|Supplementary)\.?\s*S?\d+[A-Za-z]?", " ", s, flags=re.I)
    s = re.sub(r"\[[^\]]*\]", " ", s)  # bracketed citation keys
    s = re.sub(r"\([^()]*[A-Za-z][^()]*\b(?:19|20)\d{2}[a-z]?\)", " ", s)  # (Author 2015)
    toks = []

    def blank(m):
        return " " * (m.end() - m.start())

    def pw(m):
        mant = m.group("m")
        dec = len(mant.split(".")[1]) if "." in mant else 0
        toks.append(dict(text=m.group(0), value=float(mant), dec=dec, exp=_ival(m.group("e")), pct=False, signed=False))
        return blank(m)

    s = _POW.sub(pw, s)

    def pw10(m):
        toks.append(dict(text=m.group(0), value=1.0, dec=0, exp=_ival(m.group("e")), pct=False, signed=False))
        return blank(m)

    s = _POW10.sub(pw10, s)
    for m in _NUM.finditer(s):
        sign = m.group("sign")
        pre = s[m.start() - 1] if m.start() > 0 else ""
        pre2 = s[m.start() - 2] if m.start() > 1 else ""
        if not sign and pre in "-−–" and pre and pre2.isalpha():
            continue  # hyphenated identifier such as virgin-mouse-1
        mant = m.group("mant").replace(",", "")
        dec = len(mant.split(".")[1]) if "." in mant else 0
        val = float(mant) * (-1 if sign else 1)
        toks.append(dict(text=m.group(0), value=val, dec=dec, exp=_ival(m.group("e")) if m.group("e") else None,
                         pct=bool(m.group("pct")), signed=bool(sign)))
    return toks


def _match_one(c, v, dec, exp, integer_only):
    if v == 0:
        return c == 0
    if exp is not None:
        if c == 0:
            return False
        return abs(round(c / 10.0 ** exp, dec) - v) <= 1e-9 * max(1.0, abs(v))
    if integer_only and abs(c - round(c)) > 1e-9:
        return False
    return abs(round(c, dec) - v) <= 1e-9 * max(1.0, abs(v))


def token_matches(tok, cands):
    v, dec, exp = tok["value"], tok["dec"], tok["exp"]
    for c in cands:
        if c is None or math.isnan(c) or math.isinf(c):
            continue
        for cc in ([c] if tok["signed"] else [c, -c]):
            if exp is not None:
                if tok["text"].lstrip("-−–").startswith("10") and v == 1.0 and exp is not None and dec == 0:
                    pass
                if _match_one(cc, v if not tok["signed"] else v, dec, exp, False):
                    return True
            elif tok["pct"]:
                if _match_one(cc, v, dec, None, False) or _match_one(cc, v / 100.0, dec + 2, None, False):
                    return True
            elif _match_one(cc, v, dec, None, dec == 0):
                return True
    return False


# -------------------------------------------------------------- bibliography
def parse_bib(text: str):
    entries = {}
    heads = list(re.finditer(r"@(\w+)\s*\{\s*([^,\s]+)\s*,", text))
    for i, h in enumerate(heads):
        end = heads[i + 1].start() if i + 1 < len(heads) else len(text)
        body = text[h.end():end]
        fields = {}
        for fm in re.finditer(r"(\w+)\s*=\s*(\{(?:[^{}]|\{[^{}]*\})*\}|\"[^\"]*\"|[\w.\-]+)", body):
            val = fm.group(2).strip()
            if val[:1] in "{\"":
                val = val[1:-1]
            fields[fm.group(1).lower()] = val.strip()
        entries[h.group(2)] = {"type": h.group(1).lower(), **fields}
    return entries


def norm_title(text: str) -> str:
    """Titles compare without markup, braces, accents, case or punctuation."""
    text = re.sub(r"<[^>]*>", "", str(text))
    text = unicodedata.normalize("NFKD", re.sub(r"\\[a-zA-Z]+|[\\{}]", "", text))
    return "".join(c for c in text.casefold() if c.isalnum())


def plain_text(text: str) -> str:
    """Statement text with look-alike and zero-width characters normalised, so wording checks cannot be dodged."""
    return "".join(c for c in unicodedata.normalize("NFKC", text) if unicodedata.category(c) != "Cf")


def database_evidence(run, fixture):
    """What the verified receipt ledger supports, re-derived from the files. The only source of database evidence for
    the claim checks and the numeric gate: the ledger state, the usable receipts, the receipted literature records and
    files = {run-relative path: receipts}, which holds receipted responses and tables rebuilt from them."""
    home = run / REL["dbdir"]
    state = db_proxy.verify_ledger(home)
    receipts = [] if state["mode"] == "fixture" and not fixture else state["receipts"]
    literature, files = {}, {}
    for r in receipts:
        files.setdefault(f"{REL['dbdir']}/{r['response_file']}", []).append(r)
        if r["ok"]:
            for key, rec in db_proxy.literature_records(r, (home / r["response_file"]).read_bytes()).items():
                literature.setdefault(key, []).append(rec)
                if rec["doi"]:
                    literature.setdefault(f"doi:{rec['doi']}", []).append(rec)
    tables, errors = db_proxy.derived_tables(home, receipts) if home.is_dir() else ({}, [])
    files.update({f"{REL['dbdir']}/{name}": used for name, used in tables.items()})
    return {"state": state, "receipts": receipts, "literature": literature, "files": files, "tables": tables,
            "errors": errors}


def check_provenance(run, ctx, A):
    """Verify the db_proxy ledger, match every logged lookup to a receipt and rebuild every derived table."""
    src = f"{REL['dbdir']}/{db_proxy.LEDGER}"
    home, fixture = run / REL["dbdir"], ctx["fixture"]
    ctx["database"] = evidence = database_evidence(run, fixture)
    ctx["database_claims"], ctx["sent"] = [], {}
    state, receipts, ctx["literature"], ctx["sources"] = evidence["state"], evidence["receipts"], evidence["literature"], {}
    ctx["ledger"] = {k: state[k] for k in ("mode", "ledger_id", "head_sha256")}
    ctx["ledger"]["receipts"] = len(state["receipts"])
    for error in state["errors"][:10]:
        A.add(src, "", "", "", "db_receipt_ledger", "verifiable receipt ledger", "corrupt", "FAIL", error)
    for error in evidence["errors"][:10]:
        A.add(REL["derived"], "", "", "", "db_table_derived", "table rebuilt from receipted responses", "differs", "FAIL", error)
    if (run / REL["idmap"]).exists():                   # symbols are judged against it, whatever table a claim cites
        db_source(ctx, REL["idmap"], lambda *row: A.add(REL["idmap"], "", "", "", *row))
    if state["mode"] == "fixture" and not fixture:
        A.add(src, "", "", "", "db_receipt_mode", "live receipts", "fixture", "FAIL",
              "fixture receipts cannot support a live run")
    elif state["present"] and not state["errors"]:
        A.add(src, "", "", "", "db_receipt_ledger", "verifiable receipt ledger",
              f"{len(receipts)} {state['mode']} receipts", "PASS")
    by_sha = {r["receipt_sha256"]: r for r in receipts}
    for log in sorted(home.rglob("query_log.json")) if home.is_dir() else []:
        rel = log.relative_to(run).as_posix()
        ctx["used"].add(rel)
        try:
            entries = visual_gate.load_json_strict(visual_gate.safe_path(run, rel))
            if not isinstance(entries, list):
                raise ValueError("not a list")
        except (OSError, ValueError) as exc:
            A.add(rel, "", "", "", "db_lookup_receipted", "readable query log", "unreadable", "FAIL", str(exc))
            continue
        bad = []
        for e in entries:
            r = by_sha.get(e.get("receipt_sha256")) if isinstance(e, dict) else None
            if r is None or (r["response_sha256"], r["http_status"]) != (e.get("response_sha256"), e.get("status")):
                bad.append(str(e.get("url", "?"))[:80] if isinstance(e, dict) else "?")
        A.add(rel, "", "", "", "db_lookup_receipted", f"{len(entries)} lookups with a receipt",
              f"{len(entries) - len(bad)} receipted", "FAIL" if bad else "PASS",
              f"unreceipted lookup: {bad[0]}" if bad else "")


def db_source(ctx, rel, add):
    """A database file is evidence only through the receipts it is, or is rebuilt from. Binds rel to their hashes."""
    used = ctx["database"]["files"].get(rel, [])
    good = bool(used) and any(r["ok"] for r in used)
    if good:
        ctx["sources"][rel] = [{k: r[k] for k in ("receipt_sha256", "response_sha256")} for r in used]
    add("db_source_receipted", "a receipted response, or a table rebuilt from receipted responses",
        "receipts " + ",".join(str(r["seq"]) for r in used) if good else "unregistered", "PASS" if good else "FAIL",
        "" if good else f"{rel} is not derived from any verified query receipt: build it with scripts/db_proxy.py derive")


def echo_error(ctx, rel, path, value):
    """Why a value of a database file is the question and not an answer, or None. Known echo fields go by name, any other
    field by value: a number the request itself sent proves nothing about the database."""
    if db_proxy.is_echo(path) or path.split(".")[-1].startswith("query_"):
        return f"{path} repeats the request (query_* columns, request.*, querytranslation, ...), so it is not a finding"
    if rel not in ctx["sent"]:
        ctx["sent"][rel] = {fnum(v) for r in ctx["database"]["files"].get(rel, [])
                            for v in db_proxy.request_values(r["query"])} - {None}
    if fnum(value) in ctx["sent"][rel]:
        return f"{path} = {value} equals a value sent in the request, so it cannot count as a finding"
    return None


def check_pmids(ctx, text, add):
    """PMIDs written in prose need a receipted record, like those in the bibliography, and may not carry a count."""
    _, cited, counts = count_claims.citations(plain_text(text), ctx["literature"])
    missing = sorted({p for p in cited if p not in ctx["literature"]})
    if cited or counts:
        add("inline_pmid_receipted", f"{len(set(cited))} PMIDs with a receipted record",
            f"counts {counts[:4]}" if counts else f"missing {missing}" if missing else "all", "FAIL" if missing or counts else "PASS",
            f"{counts[0]} is written as a citation but reads as a count: end the citation before the next word" if counts else
            f"PMID {missing[0]} has no receipted literature record" if missing else "")


def load_study_design(run, ctx, A):
    """Set ctx["causal"] = {"terms": [...]} when a reviewed interventional design backs causal wording, else a reason."""
    fixture = ctx["fixture"]
    parents = gate_verify.upstream_runs(run)
    if parents:
        root = visual_gate.project_root_of(run)
        folders = [gate_verify.upstream_dir(e, root) for e in parents if isinstance(e, dict)]
    else:
        folders = [run]
    terms, reasons, classes, levels = None, [], [], set()
    for folder in folders:
        tag = "" if folder == run else f"{folder.name}: "
        found, reason, label = set(), None, "undeclared"
        try:
            path = visual_gate.safe_path(folder, REL["study"])
            if not path.is_file():
                reason = f"no {REL['study']}: the design is treated as observational"
            else:
                doc = visual_gate.load_json_strict(path)
                gate = read_json(visual_gate.safe_path(folder, REL["design"]))
                problems = study_design_errors(doc, [v for v in (gate.get("numerator"), gate.get("denominator")) if v])
                if problems:
                    reason, label = f"invalid study design: {problems[0]}", "invalid"
                elif gate_verify.reviewed_evidence(folder, "stage2", fixture=fixture).get(
                        f"run/{REL['study']}") != sha256_file(path):
                    reason, label = "the study design record was not reviewed in an approved Gate A", "unreviewed"
                else:
                    label = doc["design_class"]
                    if label == "interventional":
                        levels |= {i["condition_level"] for i in doc["interventions"] if i.get("condition_level")}
                        found = {n.strip().casefold() for i in doc["interventions"] for n in [i["name"], *(i.get("aliases") or [])]}
                    else:
                        reason = f"a reviewed {label} design supports association only"
        except (OSError, ValueError, KeyError, TypeError, AttributeError) as exc:
            reason, label = f"study design cannot be read: {exc}", "invalid"
        classes.append(tag + label)
        if reason:
            reasons.append(tag + reason)
        terms = found if terms is None else terms & found
    if not reasons and not terms:
        reasons.append("the integrated studies share no intervention")
    ctx["causal"] = {"terms": sorted(terms) if terms and not reasons else [], "reason": "; ".join(reasons[:3]), "levels": levels,
                     "design": "; ".join(classes)}
    bad = any("invalid" in c or "unreviewed" in c for c in classes)
    A.add(REL["study"], "", "", "", "study_design_reviewed", "reviewed study design", ctx["causal"]["design"],
          "WARN" if reasons and (bad or "undeclared" in ctx["causal"]["design"]) else "PASS", ctx["causal"]["reason"])


def causal_support(own, m, ctx, gene, fdr, names):
    """None when the reviewed design backs this causal assertion, else why not."""
    terms = ctx["causal"]["terms"]
    if not terms:
        return ctx["causal"]["reason"]
    alt = "(?:" + "|".join(re.escape(t) for t in sorted(terms, key=len, reverse=True)) + ")"
    noun = r"(?:[\s-]+(?:treatment|exposure|stimulation|knockdown|knockout|overexpression|inhibition|administration))?"
    adverb = r"(?:\s+(?:significantly|strongly|directly|acutely))?"
    subject = re.search(rf"(?:^|[.;:,]\s*|\b(?:that|and)\s+){alt}{noun}{adverb}\s+$", own[:m.start()], re.I)
    agent = m.group(0).lower().endswith("by") and re.match(rf"\s+{alt}{noun}(?![\w-])", own[m.end():], re.I)
    if not (subject or agent):
        return "the stated cause is not the reviewed intervention (" + ", ".join(terms[:4]) + ")"
    if not gene or fdr is None or fdr > 0.05 or not any(re.search(rf"(?<![\w-]){re.escape(n)}(?![\w-])", own, re.I)
                                                       for n in names if n):
        return "a causal claim must name one measured feature with FDR <= 0.05 in the source table"
    return None


def check_causal(ctx, own, gene, fdr, names, add):
    problem, hits = None, list(CAUSAL_FAIL.finditer(own))
    for m in hits:
        problem = causal_support(own, m, ctx, gene, fdr, names)
        if problem:
            add("causal_language", f"association wording ({ctx['causal']['design']} design)", m.group(0), "FAIL",
                f"unsupported causal assertion: {problem}")
            return
    if hits:
        add("causal_language", "backed by a reviewed interventional design", hits[0].group(0), "PASS")
        return
    w = CAUSAL_WARN.search(own)
    add("causal_language", "no causal verbs", w.group(0) if w else "none", "WARN" if w else "PASS",
        "possible causal wording" if w else "")


def check_direction(ctx, own, effect, primary, add):
    """The stated direction must agree with the sign of the stored fold change of the contrast."""
    num, den = (str(ctx["design"].get(k) or "") for k in ("numerator", "denominator"))
    up, down = UP.search(own), DOWN.search(own)
    verb_up, verb_down = CAUSAL_UP.search(own), CAUSAL_DOWN.search(own)
    if not up and not down and bool(verb_up) != bool(verb_down) and effect:
        # "X induces Y" is relative to the treated level, whichever side of the contrast it is on.
        treated = -1 if den in ctx["causal"]["levels"] and num not in ctx["causal"]["levels"] else 1
        agrees = (effect * treated > 0) == bool(verb_up)
        add("direction_consistent", "stated direction matches the effect sign",
            f"{(verb_up or verb_down).group(0)}; effect {effect:g}", "PASS" if agrees else "FAIL" if primary else "WARN",
            "" if agrees else "the statement contradicts the sign of the effect")
        return
    if bool(up) == bool(down) or not effect:
        return                                          # no single direction stated
    word = up or down

    def where(level):
        return re.search(rf"(?<![\w-]){re.escape(level)}(?![\w-])", own[word.end():], re.I) if level else None

    n, d = where(num), where(den)
    tail = own[word.end():]
    if n and d:
        flip = d.start() < n.start()
    elif d:
        flip = not VERSUS.search(tail[:d.start()])
    else:
        flip = bool(n and VERSUS.search(tail[:n.start()]))
    stated = (1 if up else -1) * (-1 if flip else 1)
    agrees = (effect > 0) == (stated > 0)
    certain = primary and (bool(n) and bool(d) or not n and not d)
    add("direction_consistent", "stated direction matches the effect sign", f"{word.group(0)}; effect {effect:g}",
        "PASS" if agrees else "FAIL" if certain else "WARN",
        "" if agrees else f"the statement contradicts the sign of the effect ({num or '?'} vs {den or '?'})")


# ------------------------------------------------------------------- audit
def load_context(run: Path, fixture=False):
    ctx = {"missing": [], "fixture": fixture, "used": set()}

    def j(key):
        try:
            p = safe_path(run, REL[key])
            return read_json(p) if p.is_file() else None
        except (ValueError, json.JSONDecodeError):
            return None

    ctx["design"] = j("design") or {}
    ctx["summary"] = j("summary") or {}
    ctx["plan"] = j("plan") or {}
    ctx["sens"] = j("sens") or {}
    ctx["thr"] = j("thr") or {}
    ctx["thrgate"] = j("thrgate") or {}
    ctx["manifest"] = j("manifest") or {}
    ctx["modality"] = (j("registry") or {}).get("modality") or ctx["design"].get("modality") or "bulk_rnaseq"
    ctx["samples"] = []
    sp = run / REL["samples"]
    if sp.is_file():
        ctx["samples"] = read_csv(sp)[1]
    ctx["gates"] = []
    rv = run / "05_review"
    if rv.is_dir():
        for p in sorted(rv.glob("critic_gate_stage*_r*.json")):
            try:
                g = read_json(p)
                g["_path"] = f"05_review/{p.name}"
                ctx["gates"].append(g)
            except json.JSONDecodeError:
                pass
    s2 = [g for g in ctx["gates"] if g.get("stage") == "stage2"]
    ctx["gate2"] = max(s2, key=lambda g: g.get("round", 0)) if s2 else None
    cnt = Counter(r.get("condition", "") for r in ctx["samples"])
    ctx["cond_counts"] = dict(cnt)
    nums = [fnum(ctx["design"].get("residual_df")), float(len(ctx["samples"])) if ctx["samples"] else None,
            float(len(cnt)) if cnt else None, fnum(ctx["summary"].get("features_tested")),
            fnum(ctx["gate2"].get("round")) if ctx["gate2"] else None] + [float(v) for v in cnt.values()]
    ctx["numbers"] = [n for n in nums if n is not None]
    ctx["integration"] = (run / REL["harm"]).is_file()
    return ctx


def check_stage2(run, ctx, A, de, mc, idmap):
    src = REL["claims2"]
    if ctx["integration"] or ctx["modality"] not in ("bulk_rnaseq", "proteomics"):
        # Several rows per feature (cell types, contrasts) or parent runs: those tables are hash-locked by Gate A.
        A.add(src, "", "", "", "stage2_claims_table_present", "bulk claims table",
              "integration" if ctx["integration"] else ctx["modality"], "WARN", "row check applies to bulk tables only")
        return 0
    p = safe_path(run, src)
    if not p.is_file():
        A.add(src, "", "", "", "stage2_claims_table_present", "exists", "missing", "FAIL", "Stage 2 claims table not found")
        return 0
    cols, rows = read_csv(p)
    need = ["feature_id", "log2FoldChange", "lfcSE", "padj"]
    miss = [c for c in need if c not in cols]
    if miss:
        A.add(src, "", "", "", "stage2_required_columns", ",".join(need), ",".join(cols), "FAIL", f"missing {miss}")
        return len(rows)
    for i, r in enumerate(rows, 1):
        fid = r["feature_id"].strip()
        cid = f"stage2_row{i}"
        d = de.find(fid)[:2] if de else []
        sym = ""
        if len(d) != 1:
            A.add(src, cid, fid, "", "s2_feature_exists", "exactly 1 row in differential_expression.csv",
                  f"{len(d)} rows", "FAIL")
            continue
        A.add(src, cid, fid, "", "s2_feature_exists", "1 row in differential_expression.csv", "1 row", "PASS")
        d = d[0]
        for col, dcol in (("log2FoldChange", "log2FoldChange"), ("lfcSE", "lfcSE"), ("padj", "padj")):
            a, b = fnum(r[col]), fnum(d.get(dcol))
            A.add(src, cid, fid, "", f"s2_{col}_match", fmt(d.get(dcol)), r[col], "PASS" if eq(a, b) else "FAIL",
                  "" if eq(a, b) else "stored value differs from differential_expression.csv")
        if mc:
            m = mc.find(fid)
            if len(m) != 1:
                A.add(src, cid, fid, "", "s2_method_comparison", "1 row in method_comparison.csv", f"{len(m)} rows", "FAIL")
            else:
                m = m[0]
                ok1 = eq(fnum(r["log2FoldChange"]), fnum(m.get("log2FoldChange_pydeseq2")))
                ok2 = eq(fnum(r["padj"]), fnum(m.get("padj_pydeseq2")))
                A.add(src, cid, fid, "", "s2_method_comparison", f"{m.get('log2FoldChange_pydeseq2')}|{m.get('padj_pydeseq2')}",
                      f"{r['log2FoldChange']}|{r['padj']}", "PASS" if ok1 and ok2 else "FAIL",
                      "" if ok1 and ok2 else "pydeseq2 columns of method_comparison.csv disagree")
        im = idmap.find(fid) if idmap else []
        if im and im[0].get("status", "").strip() == "mapped" and im[0].get("symbol", "").strip():
            sym = im[0]["symbol"].strip()
            A.add(src, cid, fid, sym, "s2_symbol_lookup", "mapped in id_map.csv", sym, "PASS")
        else:
            A.add(src, cid, fid, "", "s2_symbol_lookup", "mapped in id_map.csv", "unmapped", "WARN",
                  "no mapped symbol in id_map.csv")
    return len(rows)


def check_bib(run, ctx, A):
    """Parse the bibliography and confirm each paper in a receipted literature record. Returns (bib, confirmed keys)."""
    found = {}
    for k in ("bib", "bib_ref"):
        p = safe_path(run, REL[k])
        if p.is_file():
            found[REL[k]] = p.read_text(encoding="utf-8", errors="replace")
            ctx["used"].add(REL[k])
    if not found:
        A.add(REL["bib"], "", "", "", "bib_present", "exists", "missing", "WARN", "citation.bib not found")
        return {}, set()
    src = next(iter(found))
    if len(set(found.values())) > 1:
        A.add(src, "", "", "", "bib_present", "one bibliography", "two different files", "FAIL",
              f"{REL['bib']} and {REL['bib_ref']} differ")
    bib, confirmed = parse_bib(found[src]), set()
    for key, e in bib.items():
        has_year = bool(e.get("year"))
        ok = bool(e.get("title")) and (has_year or (e["type"] == "misc" and (e.get("note") or e.get("urldate"))))
        A.add(src, "", "", "", "bib_entry_fields", "title and year (or misc note/urldate)",
              f"{key}:{'ok' if ok else 'incomplete'}", "PASS" if ok else "FAIL", "" if ok else f"{key} lacks required fields")
        pm, doi = e.get("pmid", "").strip(), re.sub(r"^https?://(?:dx\.)?doi\.org/", "", e.get("doi", "").strip().lower())
        if "pmid" not in e and e["type"] == "misc":
            continue                                    # a database, not a paper
        if "pmid" in e and not pm.isdigit():
            A.add(src, "", "", "", "bib_pmid_traceable", "numeric pmid", pm, "FAIL", f"{key}: non-numeric pmid")
            continue
        label = f"PMID {pm}" if pm else f"DOI {doi}" if doi else "PMID or DOI"
        records = ctx["literature"].get(str(int(pm)) if pm else f"doi:{doi}", [])
        A.add(src, "", "", "", "bib_pmid_traceable", f"{label} in a receipted literature record", "found" if records else "absent",
              "PASS" if records else "FAIL", "" if records else f"{key}: {label} has no receipted literature record")
        if records:
            same = [r for r in records if norm_title(r["title"]) == norm_title(e.get("title", ""))]
            good = bool(same) and (not doi or any(not r["doi"] or r["doi"] == doi for r in same))
            A.add(src, "", "", "", "bib_matches_record", records[-1]["title"][:80], e.get("title", "")[:80],
                  "PASS" if good else "FAIL", "" if good else f"{key}: title or DOI differs from the receipted record of {label}")
            if good:
                confirmed.add(key)
    return bib, confirmed


def check_stage4(run, ctx, A, de, idmap, bib, confirmed):
    src = REL["claims4"]
    p = safe_path(run, src)
    if not p.is_file():
        A.add(src, "", "", "", "stage4_claims_present", "exists", "absent", "WARN", "scientific_claims.csv absent (Stage 4 not run)")
        return []
    cols, rows = read_csv(p)
    miss = [c for c in S4_COLS if c not in cols]
    A.add(src, "", "", "", "required_columns", ",".join(S4_COLS), ",".join(cols), "FAIL" if miss else "PASS",
          f"missing {miss}" if miss else "")
    if miss:
        return []
    ids = Counter(r["claim_id"].strip() for r in rows)
    for r in rows:
        cid, fid, sym = r["claim_id"].strip(), r["feature_id"].strip(), r["symbol"].strip()

        def add(check, exp, obs, st, detail=""):
            A.add(src, cid, fid, sym, check, exp, obs, st, detail)

        add("claim_id_unique", "unique non-empty", ids[cid], "PASS" if cid and ids[cid] == 1 else "FAIL")
        tier = r["evidence_tier"].strip()
        add("evidence_tier_valid", "|".join(sorted(TIERS)), tier, "PASS" if tier in TIERS else "FAIL")
        if tier in INTEGRATION_TIERS:
            add("tier_requires_integration", "harmonization_manifest.json for replicated tiers",
                "present" if ctx["integration"] else "absent", "PASS" if ctx["integration"] else "FAIL",
                "" if ctx["integration"] else "no Stage 3 integration in this run")
        else:
            add("tier_requires_integration", "n/a", tier, "PASS")
        # source table
        stbl, jdata, tbl, database, rel = r["source_table"].strip(), None, None, False, ""
        try:
            sp = safe_path(run, stbl)
            ok = sp.is_file()
            if ok:
                ctx["used"].add(sp.relative_to(os.path.realpath(run)).as_posix())
            add("source_table_in_run", "existing file inside run", stbl, "PASS" if ok else "FAIL", "" if ok else "file not found")
        except ValueError as e:
            sp, ok = None, False
            add("source_table_in_run", "existing file inside run", stbl, "FAIL", str(e))
        if ok:
            try:
                if sp.suffix.lower() == ".json":
                    jdata = read_json(sp)
                else:
                    tbl = get_table(sp)
            except Exception as e:  # noqa: BLE001
                ok = False
                add("source_table_readable", "parseable", stbl, "FAIL", str(e)[:120])
            rel = sp.relative_to(os.path.realpath(run)).as_posix()
            database = "db_queries" in rel.casefold().split("/")
            if database:
                db_source(ctx, rel, add)
                ctx["database_claims"].append({k: r[k].strip() for k in SELECTOR_FIELDS})

        def echoed(column, value):
            return echo_error(ctx, rel, column, value) if database else None

        def numbers(row):
            return [x for k, x in ((k, fnum(v)) for k, v in row.items()) if x is not None and not echoed(k, x)]
        cands = [fnum(r["effect_size"]), fnum(r["fdr"]), fnum(r["metric_value"]),
                 None if echoed("feature_id", fid) else fnum(fid)] + [float(x) for x in ctx["numbers"]] \
            + CONSTANTS
        gene = bool(fid and (r["effect_column"].strip() or r["fdr_column"].strip()))
        metric = bool(r["metric_key"].strip())
        if not gene and not metric:
            add("claim_kind", "gene-level or summary-level", "neither", "FAIL", "needs feature_id+effect_column/fdr_column or metric_key")
        if gene:
            hit = tbl.find(fid) if (ok and tbl) else []
            if not ok or tbl is None:
                add("gene_feature_exists", "feature in source_table", fid, "FAIL", "source table unavailable")
            elif len(hit) != 1:
                add("gene_feature_exists", "exactly 1 row", f"{len(hit)} rows", "FAIL")
            else:
                add("gene_feature_exists", "1 row", "1 row", "PASS")
                row = hit[0]
                cands += numbers(row)
                for lab, ccol, vcol in (("effect", "effect_column", "effect_size"), ("fdr", "fdr_column", "fdr")):
                    col = r[ccol].strip()
                    if not col:
                        if r[vcol].strip():
                            add(f"gene_{lab}_match", "column named", "blank", "FAIL", f"{ccol} blank but {vcol} stored")
                        continue
                    if col not in row:
                        add(f"gene_{lab}_match", f"column {col}", "absent", "FAIL")
                        continue
                    a, b, echo = fnum(r[vcol]), fnum(row[col]), echoed(col, row[col])
                    add(f"gene_{lab}_match", row[col], r[vcol], "PASS" if eq(a, b) and not echo else "FAIL",
                        echo or ("" if eq(a, b) else f"stored {vcol} differs from {col}"))
        if fid and fid.isdigit() and (gene or sym):
            im = idmap.find(fid) if idmap else []
            mapped = [x for x in im if x.get("status", "").strip() == "mapped"]
            if mapped:
                exp = mapped[0].get("symbol", "").strip()
                add("symbol_match", exp, sym, "PASS" if sym == exp and sym else "FAIL",
                    "" if sym == exp else "symbol differs from id_map.csv")
            else:
                add("symbol_match", "mapped in id_map.csv", sym, "FAIL", "entrez id not mapped in id_map.csv")
        elif fid:
            add("symbol_match", "n/a", sym, "PASS", "non-gene feature, skipped")
        if metric:
            key, mv = r["metric_key"].strip(), r["metric_value"].strip()
            if not ok:
                add("metric_match", "source table", key, "FAIL", "source table unavailable")
            elif jdata is not None:
                try:
                    val, parent = json_path(jdata, key)
                    if isinstance(parent, dict):
                        cands += numbers(parent)
                    echo = echoed(key, val)
                    good = not echo and (eq(fnum(val), fnum(mv)) if fnum(val) is not None and fnum(mv) is not None
                            else str(val).lower() == mv.lower() and not isinstance(val, (dict, list)))
                    add("metric_match", fmt(val), mv, "PASS" if good else "FAIL",
                        echo or ("" if good else "differs from JSON value"))
                except KeyError:
                    add("metric_match", "dotted key resolves", key, "FAIL", "key path not found")
            else:
                val, hit, err = resolve_csv_metric(tbl, key, fid)
                if not err and not key.startswith("@count"):
                    err = echoed(key.rsplit(":", 1)[-1], val)
                if err:
                    add("metric_match", "metric_key resolves", key, "FAIL", err)
                else:
                    if len(hit) == 1:
                        cands += numbers(hit[0])
                    good = (eq(fnum(val), fnum(mv)) if fnum(val) is not None and fnum(mv) is not None else val.strip() == mv)
                    add("metric_match", val, mv, "PASS" if good else "FAIL",
                        ("" if good else "differs from table value") + (f" ({len(hit)} rows agree)" if len(hit) > 1 else ""))
        # statement numbers
        keys = [k for k in re.split(r"[;,|\s]+", r["citation_keys"].strip()) if k]
        toks = extract_numbers(r["statement"], list(keys) + [cid, fid if not fid.isdigit() else ""], ctx["literature"])
        bad = [t["text"] for t in toks if not token_matches(t, cands)]
        add("statement_numbers", f"{len(toks)} numeric tokens verified", f"{len(toks) - len(bad)} verified",
            "FAIL" if bad else "PASS", ("unverified number: " + ", ".join(bad[:6])) if bad else "")
        # citations
        if keys:
            miss = [k for k in keys if k not in bib]
            add("citation_keys_in_bib", ";".join(keys), "missing " + ";".join(miss) if miss else "all present",
                "FAIL" if miss else "PASS")
            for k in keys:
                e = bib.get(k)
                if not e or ("pmid" not in e and e["type"] == "misc"):
                    continue
                good = k in confirmed
                add("citation_traceable", f"{k} in a receipted record", "found" if good else "absent",
                    "PASS" if good else "FAIL", "" if good else "citation not confirmed by a receipted literature record")
        else:
            add("citation_keys_in_bib", "none cited", "none", "PASS")
        check_pmids(ctx, f"{r['statement']} {r['caveats']}", add)
        # causal language and direction, judged on our own wording
        own = plain_text(strip_cited_titles(r["statement"], [k for k in keys if k in confirmed], bib))
        check_causal(ctx, own, gene, fnum(r["fdr"]), (sym, fid), add)
        if gene and FOLD_COLUMN.search(r["effect_column"]):
            check_direction(ctx, own, fnum(r["effect_size"]), stbl == REL["de"], add)
        # small-sample caveat
        if tier == "SINGLE_STUDY_ONLY" and gene:
            ok_c = bool(SMALL_N.search(r["caveats"]))
            add("small_sample_caveat", "caveats mention n = 2 or residual_df", "present" if ok_c else "absent",
                "PASS" if ok_c else "FAIL")
    return rows


# The release path uses typed values, never a pool of interchangeable numbers.
_METRICS = {
    "p": "p", "pvalue": "p", "pval": "p", "padj": "fdr", "fdr": "fdr", "qvalue": "fdr",
    "adjustedpvalue": "fdr", "log2fc": "effect", "log2foldchange": "effect", "logfc": "effect",
    "effect": "effect", "effectsize": "effect", "beta": "effect", "estimate": "effect",
}
_TYPED = re.compile(r"\b(n|(?:donor|sample|feature|gene|protein|peak|cell|attempt|model)s?(?: count)?|p(?:[-_ ]?val(?:ue)?)?|adjusted p[- ]?value|"
                    r"fdr|padj|q[- ]?value|log2\s*(?:fc|fold[- ]?change)|logfc|effect(?: size)?|beta|estimate)"
                    r"\s*(?:was|is|of|were)?\s*(<=|>=|[=:<>≈≤≥])?\s*$", re.I)


def rounded_number(token, actual, operator=None):
    """Signed, half a unit in the last displayed place. Integers and zero are exact."""
    from decimal import Decimal
    if actual is None or not math.isfinite(actual):
        return False
    value = Decimal(str(token["value"])).scaleb(token["exp"] or 0)
    actual = Decimal(str(actual))
    if operator in ("<", ">", "≤", "≥", "<=", ">="):
        return {"<": actual < value, ">": actual > value, "≤": actual <= value,
                "≥": actual >= value, "<=": actual <= value, ">=": actual >= value}[operator]
    if not value or (not token["dec"] and token["exp"] is None and not token["pct"]):
        return actual == value
    return abs(actual-value) <= Decimal(".5").scaleb((token["exp"] or 0)-token["dec"])


_CARDINAL = {word: i for i, word in enumerate(
    "zero one two three four five six seven eight nine ten eleven twelve thirteen fourteen fifteen "
    "sixteen seventeen eighteen nineteen".split())}
_CARDINAL.update({word: i*10 for i,word in enumerate(
    "twenty thirty forty fifty sixty seventy eighty ninety".split(),2)})
_COHORT = re.compile(r"\b(?:cohort|sample size)(?:\s+size)?\s+(?:of|was|is)\s*$", re.I)
_PART = "(?:"+"|".join(_CARDINAL)+"|hundred|thousand)"
_WORD_COUNT = re.compile(rf"(?<![\w-]){_PART}(?:[ -](?:and )?{_PART})*(?![\w-])", re.I)


_DOZENS = {"half a dozen": "6", "two dozen": "24", "a dozen": "12", "one dozen": "12", "a score of": "20",
           "a couple of": "2", "a hundred": "100", "a thousand": "1000"}


def cardinal_counts(text):
    """Normalize English cardinals in count assertions before applying the digit rules."""
    text = re.sub(rf"\b(?:{'|'.join(_DOZENS)})\b(?=\s+(?:[a-z-]+\s+){{0,3}}?{count_claims.NOUN})",
                  lambda m: _DOZENS[m[0].lower()], text, flags=re.I)

    def convert(match):
        # Bind a cardinal to its own count noun, predicate or label, not to a later noun as in
        # "one folder per fitted cell type".
        before, after = text[max(0, match.start()-120):match.start()], text[match.end():match.end()+200]
        part = count_claims.PARTITIVE.match(after)
        target = count_claims.NP.match(after) or (part and (
            count_claims.NP.match(after, max(part.end()-1, 0)) or _WORD_COUNT.match(after, part.end()) or part["total"]))
        if not target and match[0].lower() != "one":
            target = count_claims.STARTS.match(after)
        if not target and not _TYPED.search(before) and not _COHORT.search(before):
            label = count_claims.LABEL.search(before)
            if not label or not re.search(count_claims.NOUN, label["label"], re.I):
                return match[0]
        total = group = 0
        for word in re.split(r"[ -]",match[0].lower()):
            if word == "hundred":
                group = max(group,1)*100
            elif word == "thousand":
                total += max(group,1)*1000
                group = 0
            elif word != "and":
                group += _CARDINAL[word]
        return str(total+group)
    return _WORD_COUNT.sub(convert,text)


def numeric_errors(run, embedded=(), *, staging=None, claim_audit=True):
    """Check proposals and subsequent interpretation against frozen artifacts only.

    claim_audit=False ignores the claim audit's own output files: only for compute_audit, whose callers overwrite them
    or compare them themselves."""
    import data_forensics as df
    from collections import defaultdict
    result = df.read(run, df.RECEIPT)
    if result.pop("sha256") != df.vg.canonical_sha256(result):
        return ["invalid data forensics hash"]
    if result["status"] == "BLOCK" or any(f["severity"] == "SANITY_FAIL" for f in result["findings"]):
        return ["SANITY_FAIL cannot be waived or omitted"]
    for key, digest in result["artifacts"].items():
        if df.digest(run, key) != digest:
            return [f"stale numeric artifact {key}"]
    ledger = df.read(run, df.LEDGER)
    axes = ledger["axes"]
    counts = {k: v["N_retained"] for k, v in axes.items()}
    counts["n"] = counts["donors"]
    summary = df.read(run, df.SUMMARY)
    per_group = list(summary.get("biological_units_per_condition", {}).values())
    passing_pct = [100 * result["passing"]/result["features_tested"]] if result["features_tested"] else []
    def claim_fields(row):
        # A text column can carry a claim under any name. Keep identifiers,
        # source keys and scalar measurements separate from prose.
        identifiers = {"id","symbol","donor","sample","cell","source_table","metric_key",
                       "citation_keys","gene","protein","peak","feature"}
        return [k for k,v in row.items() if v and fnum(v) is None
                and k.lower() not in identifiers and not k.lower().endswith("_id")]

    index = defaultdict(list)
    by_feature = defaultdict(list)
    for path in result["artifacts"]:
        if path == "04_results/claims_table.csv":
            continue  # selection verified against primary rows at fit, never independent evidence
        if not path.startswith("04_results/") or Path(path).suffix not in (".csv", ".tsv"):
            continue
        for row in df.rows(run/path):
            if any(re.search(r"(?:^|[ _-])(text|claims?|statements?|notes?|narrative|prose)$",k,re.I)
                   or _NUM.search(row[k]) or _WORD_COUNT.search(row[k]) for k in claim_fields(row)):
                continue  # a claim-bearing row cannot supply its own proof
            record = {}
            for key, value in row.items():
                metric = _METRICS.get(re.sub("[ _-]", "", key.lower()))
                if metric and fnum(value) is not None:
                    record[metric] = float(value)
            if record:
                for key in ("feature_id", "symbol", "gene_id"):
                    if row.get(key):
                        by_feature[row[key]].append((path, record))
                index[path].append(record)
    errors = []
    database = database_evidence(run, result["fixture"])
    summary_record = {_METRICS[k.lower()]: fnum(v) for k, v in summary.items() if k.lower() in _METRICS}
    if summary_record:
        index[df.SUMMARY].append(summary_record)

    attrition = (df.read(run,"04_results/model_attrition.json")
                 if "04_results/model_attrition.json" in result["artifacts"] else {})
    views = attrition.get("views", {})
    flow = attrition.get("flow", {})
    aliases = dict(genes="features", proteins="features", peaks="features", models="attempts")
    counts["attempts"] = result["attempts"]
    aliases.update(degs="features", hits="features")
    aliases.update({k.replace(" ","")+"s": v for k,v in count_claims.AXIS.items() if k+"s" != v})
    units = re.compile(rf"\s+((?:[a-z-]+\s+)*?)({count_claims.NOUN})(?!\s+{count_claims.NOUN})", re.I)

    plan = df.read(run,df.PLAN)
    inputs = plan["numeric_integrity"]["inputs"]
    audit_path = "04_results/integration_audit.json"
    integration = df.read(run,audit_path) if audit_path in inputs else None

    def projections():
        """Exact typed rows emitted by reporters. A changed cell leaves the row subject to audit."""
        thresholds = df.read(run,df.PLAN)["numeric_integrity"].get("thresholds",{})
        if "min_count" in thresholds:
            yield f"{thresholds['min_count']} counts in at least two samples" if thresholds.get("min_samples")==2 else ""
        design = df.vg.read_json(run/df.D/"design_gate.json") or {}
        if "residual_df" in design:
            yield f"{design['residual_df']} residual degrees of freedom"
            yield f"Filtered donor residual df {design['residual_df']}."
        if plan.get("runner") == "scripts/run_geo.py":
            deep = df.Q+"/deep_qc_summary.json"
            if deep in inputs:
                qc = df.read(run,deep)
                n = min(plan["ordination_limit"], qc["similarity_features"])
                if n == qc["ordination_features"]:
                    yield f"top {n} variable features from that set"
                    yield "variable genes detected in at least two libraries"
            limit = plan.get("dispersion_warning_df")
            runtime = df.OUT+"/runtime.json"
            if limit == 3 and design.get("residual_df", math.inf) <= limit and runtime in result["artifacts"]:
                # PyDESeq2 emits this literal for residual df <= 3, including equality.
                warning = (f"As the residual degrees of freedom is less than {limit}, the distribution "
                           "of log dispersions is especially asymmetric and likely to be poorly estimated by the MAD.")
                if warning in df.read(run,runtime).get("model_warnings",[]):
                    yield warning
        if flow:
            yield f"QC flow {flow}."
            yield f"Fits {summary.get('fits',{})}"
            yield f"Excluded LSI components {attrition.get('lsi_excluded',[])}."
            if attrition.get("wnn"):
                yield f"Weight collapse above 0.95 and mean weights {attrition['wnn']}."
        if summary.get("biological_units_per_condition"):
            units = summary["biological_units_per_condition"]
            yield f"independent units {units}"
            yield "Donors by condition. "+", ".join(f"{k} ({v})" for k,v in units.items())
        if summary.get("modality") == "proteomics" and "attrition" in summary:
            from proteomics_report import attrition_text, sensitivity_text
            for item in summary["attrition"].values():
                yield attrition_text(item)
            for name,check in summary["sensitivity"].items():
                yield sensitivity_text(name,check)
            yield f"{len(axes['samples']['excluded'])} excluded after intake."
            unit_counts = ", ".join(f"{k} ({v})" for k,v in summary["biological_units_per_condition"].items())
            minimum = min(int(r["residual_df"]) for r in df.rows(run/df.OUT/"differential_expression.csv"))
            yield f"with biological units by condition of {unit_counts}."
            yield f"The minimum residual degrees of freedom among fitted proteins is {minimum}."
            yield f"Excluded {len(axes['samples']['excluded'])}."
            yield f"Minimum observed fraction {thresholds['min_completeness']:.0%}, minimum per contrast group {thresholds['min_per_group']}."
            yield f"{design['residual_df']} design residual df."
            yield f"{result['passing']:,} of {result['features_tested']:,} groups had BH-adjusted p-values below 0.05."
            for page in range(1,6):
                yield f"BULK PROTEOMICS / {page:02d}"
            yield "precursor/protein q-value evidence (both <= 0.01)"
            yield "half-normal of scale 0.3 SD (seed 1729)"
        if "blacklist_audited" in summary:
            from epigenomics_report import attrition as region_counts, intake_text, sensitivity
            emp = df.read(run,df.Q+"/qc_empirical.json")
            yield from intake_text(plan["assay"],emp).values()
            yield emp["acquisition_order"]["message"]
            yield summary["acquisition_order"]["message"]
            yield "centered log2(CPM + 1)"
            yield f"{design['residual_df']} residual df"
            for page in range(1,5):
                yield f"CONSENSUS REGIONS / {page:02d}"
            yield "with fitted means floored at 0.125"
            yield region_counts(summary["attrition"])
            yield sensitivity(summary["sensitivity"])
        cohort = summary.get("biological_units_per_condition") or design.get("biological_units_per_condition")
        if cohort:
            units_text = ", ".join(f"{level} {n}" for level,n in cohort.items())
            yield f"{min(cohort.values())} biological units in the smallest condition ({units_text})"
            yield f"{min(cohort.values())} donor cell lines per condition ({units_text})"
        if "library_min_millions" in summary:
            if counts["donors"] == 4 and counts["samples"] == 8:
                yield "Four donors contributed one sample each per condition."
            yield f"{counts['donors']} {counts['samples']} {axes['features']['N_input']:,} Independent donors Sequencing runs Source genes"
            yield f"Library totals span {summary['library_min_millions']:.2f} to {summary['library_max_millions']:.2f} million estimated counts."
            yield f"{summary['all_zero_source']:,} genes are zero in all eight samples."
            yield "Both views use the same 500 high-variance genes"
            yield (f"Median unique variance fractions in the exploratory matrix were "
                   f"{summary['median_donor_unique_fraction']:.1%} for donor "
                   f"and {summary['median_condition_unique_fraction']:.1%} for condition across genes with nonzero variance.")
            yield (f"{result['features_tested']:,} genes entered the PyDESeq2 model. "
                   f"{result['features_tested']:,} received an adjusted p-value.")
            yield f"{result['passing']:,} met BH FDR < 0.05 in this fixture."
            yield "pinned SHA-256"
            yield "Himes et al., 2014, PMID 24926665"
            for page in range(1,4):
                yield f"GSE52778 / airway 1.22.0 / fixture run {page}/3"
        for axis, row in flow.items():
            yield f"{axis.title()} {row['input']:,} {row['removed']:,} {row['retained']:,}"
        if flow:
            yield " ".join(f"{r['retained']:,} of {r['input']:,}" for r in flow.values() if r["input"])
            yield f"{flow['cells']['retained']:,} matched barcodes"
        if attrition.get("wnn"):
            w = attrition["wnn"]
            yield (f"Mean RNA weight {w['mean_rna_weight']:.3f}. Mean ATAC weight {w['mean_atac_weight']:.3f}. "
                   f"Either weight exceeded 0.95 in {w['collapsed_cells']:,} cells.")
        for name,row in views.items():
            yield (f"{name} {row['input']:,} input features {row['input']-row['retained']:,} excluded "
                   f"{row['retained']:,} retained")
        if views and "common" in attrition:
            lock = "04_results/harmonized_manifest_locked.json"
            if lock in df.read(run,df.PLAN)["numeric_integrity"]["inputs"]:
                from integration_report import parent_label
                from integration_report import narrative as integration_narrative
                locked = df.read(run,lock)
                doc = locked["manifest"]
                yield parent_label(doc["upstream_runs"])
                yield f"Regime {doc['regime']} with {doc['engine']} {doc['engine_version']}."
                yield from integration_narrative(locked,summary)[1:]
                yield f"{doc['engine']} {doc['engine_version']}"
                yield f"{attrition['common']:,} common {attrition['common_unit']}"
                if integration:
                    yield (f"Maximum to minimum variance ratio {integration['total_variance_ratio']:.2f}. "
                           f"Feature count ratio {integration['features_ratio']:.2f}.")
                    for item in integration["findings"]:
                        yield f"{item['view']} / {item['code']}. {item['detail']}"
                    for label, row in views.items():
                        detail = f" / {row['unmatched']} unmatched donors" if "unmatched" in row else ""
                        yield f"{label} / {row['retained']:,} of {row['input']:,} features retained{detail}"
                        removed = [f"{n} {k.replace('_',' ')}" for k,n in row.get("reasons",{}).items() if k != "eligible"]
                        if removed:
                            yield "Excluded rows by reason. "+", ".join(removed)+"."
                    yield f"STAGE 3 / REGIME {doc['regime']}"
                    for gate in (run/"05_review").glob("critic_gate_stage3_r*.json"):
                        yield f"Gate B round {df.read(run,gate.relative_to(run).as_posix())['round']}."
                    for page in range(1,5):
                        yield f"INTEGRATION / {page:02d}"
            else:
                yield f"{len(views)} parent studies"
            yield f"{attrition['common']:,} shared {attrition['common_unit']}"
        if "fits" in summary:
            yield f"Fitted donor designs {summary['fits']}"
            yield f"Skipped {summary.get('skipped',{})}"
            for kind,fit in summary["fits"].items():
                if "same_direction" in fit:
                    yield (f"Cell type {kind} / {fit['donors']} donors, {fit['residual_df']} residual df. "
                           f"The two methods agree on direction for {fit['same_direction']} of {fit['features']} features.")
            if "residual_df" in summary and summary["fits"]:
                yield f"{summary['residual_df']} residual degrees of freedom"
                yield f"The minimum per cell type is {min(v['residual_df'] for v in summary['fits'].values())}."
        for name in df.read(run,df.PLAN)["numeric_integrity"]["inputs"]:
            if name.endswith("qc_empirical.json"):
                emp = df.read(run,name)
                if "identification_filters" in emp and summary.get("modality") == "proteomics":
                    filt = emp["identification_filters"]
                    yield (f"{filt['input_rows']:,} source rows. {filt['flagged_or_decoy']:,} flagged rows excluded. "
                           f"{filt['retained_rows']:,} rows passed identification filters. Precursor and protein group FDR "
                           "cutoffs were at most 1%.")
                    yield (f"{emp['sample_count']} samples across {emp['biological_units']} biological units. "
                           f"{emp['source_feature_count']:,} protein groups before completeness filtering. "
                           f"{emp['missing_fraction']:.1%} missing ({emp['zeros']} zeros and {emp['na_entries']} absent values).")
                    rho = emp["intensity_missingness_spearman"]
                    if rho is not None:
                        yield f"Spearman correlation between observed mean log2 intensity and missing fraction was {rho:.3f}."
                    yield f"{emp['all_missing_groups']} groups with no positive observations"
                    fractions = emp["missing_by_sample"].values()
                    yield f"Missingness ranged from {min(fractions):.1%} to {max(fractions):.1%} across samples."
                    yield f"Observed {emp['missing_entries']} missing values."
                if "doublet_scored" in emp:
                    yield f"Doublet scores supplied {emp['doublet_scored']}."
                if "blacklist_audited" in summary:
                    flagged = sum(bool(r["flags"]) for r in emp["samples"])
                    yield f"Intake flagged {flagged} of {len(emp['samples'])} libraries."
                if "doublets" in emp:
                    d = emp["doublets"]
                    yield f"Scrublet flagged {d['flagged']} profiles above {d['diagnostic_cutoff']}."
                    yield f"QC excluded {d['unscored']} without a score."
                    yield f"{counts['cells']:,} of {axes['cells']['N_input']:,} cells retained"
                if "empty_droplets" in emp:
                    yield f"{emp['empty_droplets']} empty droplets and {len(emp['isotypes'])} isotype controls."
        if "04_results/claims_table.csv" in result["artifacts"]:
            for row in df.rows(run/"04_results/claims_table.csv"):
                if "library_min_millions" in summary:
                    yield (f"{row['feature_id']} {float(row['log2FoldChange']):.3f} "
                           f"{float(row['lfcSE']):.3f} {float(row['padj']):.2e}")
                elif row.get("assay") == "atac":
                    yield (f"{row['cell_type'][:14]} {row['feature_id'][:20]} {row['n_donors']} "
                           f"{float(row['log2FoldChange']):.2f} {float(row['padj']):.3g}")
                elif "edgeR_padj" in row:
                    yield row["cell_type"]+" "+row["feature_id"]+" "+" ".join(
                        f"{float(row[k]):.3g}" for k in ("log2FoldChange","padj","edgeR_log2FoldChange","edgeR_padj"))
        # Last, so that it cannot break a sentence above: an accession such as scrna-0 ends in a number.
        accession = str(plan.get("assay_id",""))
        if re.fullmatch(r"[A-Za-z][\w.-]*",accession) and _NUM.search(accession):
            yield accession

    exact = [re.compile(r"(?<![\w.])"+r"\s+".join(map(re.escape,line.split()))+r"(?!\w)")
             for line in projections() if line]

    known = {}
    for axis_name, axis in axes.items():
        for status in ("retained","excluded"):
            for key in axis[status]:
                known.setdefault(key,{})[axis_name] = status

    # Cell QC vocabulary with a hashed per-cell or per-gene record behind each word.
    traits, donor_cells = defaultdict(set), defaultdict(list)
    if "cells" in axes and df.Q+"/cell_qc.csv" in inputs:
        for row in df.rows(run/df.Q/"cell_qc.csv"):
            donor_cells[row["donor"]].append(row["cell_id"])
            if "doublet_score" in row:
                traits["cells","scored" if row["doublet_score"] else "unscored"].add(row["cell_id"])
            if fnum(row.get("total_counts")) == 0:
                traits["cells","zero-depth"].add(row["cell_id"])
        if df.Q+"/zero_audit.csv" in inputs:
            traits["features","silent"] = {row["feature_id"] for row in df.rows(run/df.Q/"zero_audit.csv")
                                           if row.get("assay") == "rna" and fnum(row["zero_fraction"]) == 1}

    def trait_count(key, words, kinds=()):
        """Count for a qualified noun such as "zero-depth cells", or None when no QC record backs the word."""
        for (axis_name, word), members in traits.items():
            if axis_name != key or not re.search(rf"(?<![\w-]){word.replace('-','[- ]')}\s*$", words, re.I):
                continue
            if key == "cells":
                members = members & set(axes[key]["input"])
                for kind,status in (("removed","excluded"),("retained","retained")):
                    members = members & set(axes[key][status]) if kind in kinds else members
            elif "retained" in kinds:
                return 0  # every gene threshold is positive, so a silent gene cannot pass
            return len(members)
        return None

    def supported(item, kind):
        """Compare one quantity and predicate with the ledger. None means the ledger has no such record."""
        key = item["key"]
        if item["per_unit"]:
            return None  # a rate, checked below against the per-group record
        if kind in ("removed","retained") and item["number"]:
            qualified = trait_count(key,item["adj"],(kind,))
            if qualified is not None:
                return int(item["number"].replace(",","")) == qualified
        if key not in axes or kind in ("sig","notsig","tested") and key != "features":
            return None
        axis, tested, passing = axes[key], result["features_tested"], result["passing"]
        inputs_ = {axis["N_input"]} | ({row["input"] for row in views.values()} if key == "features" else set())
        actual = {"sig": {passing}, "notsig": {tested-passing}, "tested": {tested}, "input": inputs_,
                  "removed": {len(axis["excluded"])}, "retained": {axis["N_retained"]}}.get(kind)
        if actual is None:
            return None
        everyone = {tested} if kind in ("sig","notsig") else inputs_
        if item["total"] is not None and item["total"] not in everyone | {axis["N_retained"], axis["N_input"]}:
            return False
        if item["number"]:
            value = int(item["number"].replace(",",""))
            if count_claims.AT_LEAST.search(item["prefix"]):
                return any(value <= n for n in actual)
            if count_claims.MORE.search(item["prefix"]):
                return any(value < n for n in actual)
            return value in actual
        n, whole = max(actual), max(everyone)
        word = item["word"]
        if word in ("no","none"):
            return n == 0
        if kind not in ("sig","notsig","removed") or kind in item["modifiers"]:
            return None
        if word in ("all","every","each"):
            return n == whole
        if word in ("most","half") or "majority" in word:
            return 2*n >= whole and (word == "half" or 2*n > whole)
        return n >= (1 if word == "some" else 2)

    def assertions(text, label):
        """Check every counted subject and named ID against its own clause. Mark verified counts as read."""
        last, done = None, []
        for offset, sentence in count_claims.sentences(count_claims.soft_wrap(text)):
            found, last = count_claims.quantities(sentence, last)
            for item in found:
                kinds = dict.fromkeys(item["before"]+item["after"]+([] if item["total"] is not None or item["word"] else item["modifiers"]))
                if item["key"] != "features" and any(re.search(rf"\bCell type {re.escape(k)}\b",sentence)
                                                     for k in summary.get("fits",{})):
                    continue
                verdicts = [supported(item,kind) for kind in kinds]
                if item["total"] is not None:
                    whole = dict(item, number=str(item["total"]), total=None, prefix="")
                    verdicts += [supported(whole,kind) for kind in item["modifiers"]]
                phrase = " ".join(sentence[item["start"]:item["end"]].split())
                if False in verdicts:
                    errors.append(f"{label} unsupported count claim {phrase} ({', '.join(kinds)})")
                elif True in verdicts and None not in verdicts:
                    done.append((offset+item["start"], offset+item["end"]))
            for ids, kinds in count_claims.id_claims(sentence, known):
                for key, noun in ids:
                    status = known[key]
                    status = {status[noun]} if noun in status else set(status.values())
                    if "removed" in kinds and status == {"retained"}:
                        errors.append(f"{label} false exclusion of {key}")
        for start, end in reversed(done):
            text = text[:start]+re.sub(r"[^\n]","\x1f",text[start:end])+text[end:]
        return text

    def inspect(text, label, fid="", source="", extra=(), loose=False):
        # Preserve sentence boundaries but collapse layout padding before any context window.
        text = re.sub(r"[^\S\n]+", " ", text)
        for pattern in exact:
            text = pattern.sub(" ",text)
        if excluded and re.search(r"\b(no|zero|0)\b[^.\n]{0,20}\bexclu|\ball (samples|donors) (were )?retained",text,re.I):
            errors.append(f"{label} contradicts exclusions")

        text = re.sub(r"(?m)^\s*Evidence SHA-256\s*/\s*[0-9a-f]{24}\s+\d+\s*$","",text)
        text = re.sub(r"(?m)^\s*\d+\.\s+","",text)
        text = re.sub(r"\bairway \d+\.\d+\.\d+","airway",text)
        text = re.sub(r"(?im)^(?:.*Stage [0-5] numerical evidence\s+\d+\s*/\s*\d+|#+ Round \d+ / \w+)\s*$","",text)
        text = re.sub(r"\b(?:Stage [0-5]|within\s+100 kb|Absolute depth correlations\s+above 0\.70|Either weight exceeded 0\.95|log2\(1 \+ CPM\))(?=\W|$)","",text,flags=re.I)
        # Keep punctuation adjacent to identifiers out of the identifier itself.
        text = re.sub(r"(?<=\w)\.\s+(?=(?:p(?:adj|value)?|fdr|log2fc)\s*[=:<>])", " ", text, flags=re.I)
        text = re.sub(r"\b(?:Seurat|PyDESeq2|edgeR)\s+v?\d+(?:\.\d+){1,3}", "", text)
        text = re.sub(r"\b(?:0[0-5]_\w+/)*[\w.-]+\.(?:csv|tsv|json|pdf|h5ad|h5mu)\b", "", text)
        text = re.sub(r"\b(p|padj|fdr|log2fc)\s+(?:was |is )?(?:about|approximately)\s+", r"\1=", text, flags=re.I)
        text = re.sub(r"(?<=\d)\s+independent\s+(?=donors?|samples?)", " ", text, flags=re.I)
        if re.search(r"\b(?:p|padj|fdr|log2fc|effect size|n)\s*[=:]\s*[+-]?(?:inf(?:inity)?|nan)\b", text, re.I):
            errors.append(f"{label} nonfinite assertion")
        text = text.replace("**", "").replace("`", "").replace("−", "-")
        text = count_claims.citations(text, database["literature"])[0]  # a receipted PMID is not a statistic
        text = re.sub(r"(?<![\w.])\.(?=\d)", "0.", text)
        text = re.sub(r"(\d)\s+%", r"\1%", text)
        text = _POW.sub(lambda m: m["m"]+"e"+str(_ival(m["e"])), text)
        text = _POW10.sub(lambda m: "1e"+str(_ival(m["e"])), text)
        # A number at a line end counts the noun that opens the next line.
        text = re.sub(rf"(?<=\d)[ \t]*\n[ \t]*(?={count_claims.NOUN})", " ", cardinal_counts(text))
        text = assertions(text, label)
        for sentence in re.split(r"(?<=[.!?])\s+|\n|;", text):
            features = {word.strip(".") for word in re.findall(r"[\w.-]+", sentence)} & by_feature.keys()
            if fid:
                if features - {fid}:
                    errors.append(f"{label} conflicting feature in statement")
                features = {fid}
            matches = []
            for match in _NUM.finditer(sentence):
                prefix, suffix = sentence[:match.start()], sentence[match.end():]
                tag = _TYPED.search(prefix.rstrip("+"))
                unit = units.match(suffix)
                if not tag and not unit and _COHORT.search(prefix):
                    tag = _TYPED.search("n=")
                if loose and not unit and not (tag and (tag[2] or _METRICS.get(re.sub("[ _-]", "", tag[1].lower())))):
                    continue  # "donor 3" or "2 h" in study metadata is an identifier or a condition
                if loose and re.match(r"\s+per (?:well|lane|library|dish|plate|reaction|ml)\b", suffix[unit.end():] if unit else "", re.I):
                    continue
                token = extract_numbers(match.group())[0]
                op = tag[2] if tag else None
                typed = _METRICS.get(re.sub("[ _-]", "", tag[1].lower())) if tag else None
                if typed:
                    if token["pct"]:
                        if typed not in ("p","fdr"):
                            errors.append(f"{label} invalid metric percentage")
                        token = dict(token, exp=(token["exp"] or 0)-2)
                    matches.append((typed, token, op))
                    continue
                if token["pct"]:
                    if tag and not unit:
                        errors.append(f"{label} percentage used as a count")
                        continue
                    pool = []
                    if re.search(r"pass|significant|fdr", sentence, re.I):
                        pool = passing_pct
                    elif re.search("retained|excluded", sentence, re.I):
                        for axis_name, axis in axes.items():
                            if axis["N_input"] and axis_name in sentence.lower():
                                count = len(axis["excluded"]) if "excluded" in sentence.lower() else axis["N_retained"]
                                pool = [100*count/axis["N_input"]]
                                break
                elif unit or tag:
                    key = (unit[2] if unit else tag[1]).lower()
                    key = re.sub("[ _-]", "", key.replace(" count", ""))
                    key = _METRICS.get(key, key)
                    if key in ("p", "fdr", "effect"):
                        matches.append((key, token, op))
                        continue
                    if key != "n":
                        key = key.rstrip("s")+"s"
                    key = aliases.get(key,key)
                    pool = [counts.get(key)]
                    for name, fit in summary.get("fits",{}).items():
                        if re.search(rf"\bCell type {re.escape(name)}\b",sentence):
                            pool = [fit.get(key)]
                    if key == "features" and re.search(r"direction for .* of $", prefix):
                        pool = [fit.get("features") for fit in summary.get("fits",{}).values()]
                    following = suffix[unit.end():] if unit else suffix
                    qualified = trait_count(key, unit[1]) if unit else None
                    if qualified is not None:
                        pool = [qualified]
                    elif key == "samples" and (
                            re.match(r"\s+(?:per|from each) (?:donor|patient|subject|participant)\b", following, re.I) or
                            re.search(r"\b(?:each|every) (?:donor|patient|subject|participant)\s+\w+\s*$", prefix, re.I)):
                        # Equal totals leave exactly one sample for each donor.
                        pool = [1] if counts["samples"] == counts["donors"] else []
                    elif re.match(r"\s+per (group|condition|arm)", following, re.I):
                        pool = per_group if key in ("donors", "n") else []
                    elif key in axes:
                        # Do not let the previous count's stage carry across a clause boundary.
                        clause = re.split(r"[,;:\x1f]|\b(?:and|but|or|with|of)\b|\d+", prefix, flags=re.I)[-1]
                        context = (clause+" "+(unit[1] if unit else "")).lower()
                        tail = re.split(r"[,;:\x1f]|\b(?:and|but|or|with|of)\b|\d+", following, flags=re.I)[0]
                        assertion = context+" "+tail.lower()
                        significant = (key == "features" and (
                            (unit and unit[2].lower() in ("deg","degs","hit","hits")) or
                            re.search(r"\b(?:significant|differentially\s+expressed|de|fdr|bh[- ]adjusted|pass(?:ed|ing)?\s+(?:the\s+)?bh)\b", assertion)))
                        if unit:
                            post = re.match(r"\s+(?:(?:were|are)\s+)?(tested|excluded|retained|analyzed|ingested)\b",
                                            suffix[unit.end():], re.I)
                            if post:
                                context += " "+post[1].lower()
                        stages = [bool(re.search(pattern, context)) for pattern in (
                            r"\b(input|ingested|original|initial)\b", r"\btested\b",
                            r"\bexcluded\b", r"\b(retained|analyzed)\b")]
                        removal = re.search(r"\b(?:excluded|removed|dropped|filtered|discarded|removal|exclusion)\b",assertion)
                        if significant and removal:
                            pool = []
                        elif significant:
                            pool = [result["passing"]]
                        elif removal:
                            pool = [len(axes[key]["excluded"])]
                        elif sum(stages) > 1:
                            pool = []
                        elif stages[0]:
                            pool = [axes[key]["N_input"]]
                            if key == "features" and views:
                                pool = [row["input"] for row in views.values()]
                        elif stages[1]:
                            pool = [result["features_tested"]] if key == "features" else []
                        elif stages[2]:
                            pool = [len(axes[key]["excluded"])]
                        elif key == "features" and re.match(r"\s+features? (?:pass|significant)", suffix, re.I):
                            pool = [result["passing"]]
                        elif key == "features" and "discordant" in suffix.lower():
                            pool = [len(result["discordant"])]
                    from decimal import Decimal
                    count = Decimal(match.group().replace(",", "").replace("–","-"))
                    if count != count.to_integral_value() or count not in pool:
                        errors.append(f"{label} unsupported count {match.group()}")
                    continue
                else:
                    pool = extra
                if not any(rounded_number(token, v, op) for v in pool):
                    errors.append(f"{label} unsupported {match.group()}")
            if matches:
                if len(features)>1:
                    errors.append(f"{label} ambiguous feature")
                candidates = ((df.SUMMARY, r) for r in index.get(df.SUMMARY, ()) if source == df.SUMMARY)
                if features:
                    candidates = (item for feature in features for item in by_feature[feature])
                if not any((not source or path == source) and all(rounded_number(tok, row.get(k), op)
                           for k, tok, op in matches) for path, row in candidates):
                    errors.append(f"{label} unsupported {[(k, tok['text']) for k,tok,_ in matches]}")

    out, review = run/"04_results", run/"05_review"
    handoff = [p for p in {run/"final_handoff", Path(staging or run/"final_handoff").resolve()} if p.is_dir()]

    def shown(path):
        """Run-relative path, with a handoff under construction shown as final_handoff/."""
        home = next((p for p in handoff if path.is_relative_to(p)), None)
        return "final_handoff/"+path.relative_to(home).as_posix() if home else path.relative_to(run).as_posix()

    # The claim auditor's own files hold quoted checks, not prose. Each is exempt at its exact path, and only while its
    # bytes are what the auditor writes for the files as they are now.
    own = {f"{gate_verify.CLAIM_AUDIT_DIR}/{n}": n for n in ("claim_audit.csv", "trace.md")}
    own[f"final_handoff/{gate_verify.PACKAGED_CLAIMS}/claim_audit.csv"] = "claim_audit.csv"
    regenerated = {}

    def audit_output(path):
        name = own.get(shown(path))
        if name is None:
            return False
        if claim_audit:
            if not regenerated:
                regenerated.update(audit_outputs(run, *compute_audit(run, result["fixture"], numeric=False)))
            if path.is_symlink() or path.read_bytes() != regenerated[name]:
                errors.append(f"{shown(path)} is not the current claim audit: run scripts/audit_claims.py again")
        return True
    def preview_page(path):
        """Stage 0's page counts raw files; it is not prose. Exempt only at its exact path, and only while its bytes are
        what data_preview renders from the JSON beside it."""
        source = path.with_name("data_preview.json")
        if (path.relative_to(run).as_posix() != "00_preview/data_preview.html"
                or any(p.is_symlink() for p in (path, path.parent, source))):
            return False
        try:
            import data_preview
            data = source.read_bytes()
            page = data_preview.render_html(json.loads(data), hashlib.sha256(data).hexdigest())
            return path.read_bytes() == page.encode()
        except Exception:
            return False    # anything unreadable or foreign is scanned like any other page

    narratives = []
    for path in run.rglob("*"):
        rel = path.relative_to(run)
        if rel.parts[0] in ("00_raw", "01_download", "02_qc_and_prep", "02_harmonization",
                            "03_confounders", "attempt_starts", "attempt_ledger", ".preflight"):
            continue
        if staging and path.is_relative_to(staging) and staging != run/"final_handoff":
            rel = Path("final_handoff")/path.relative_to(staging)
        if any(part in ("agent_instructions","scripts","policy_snapshot","receipts") for part in rel.parts):
            continue
        if path.suffix.lower() not in (".md",".txt",".rst",".markdown",".html",".htm"):
            continue
        if path.is_file() and (audit_output(path) or preview_page(path)):
            continue
        if rel.as_posix() in ("final_handoff/CLAUDE.md","final_handoff/requirements-airway.txt"):
            continue
        if path.name in ("R_session.txt","R_log.txt","QFeatures_library.txt","numeric_integrity.txt"):
            continue
        if path.is_dir():
            continue
        if path.name == "sessionInfo.txt" and path.read_text().startswith("R version "):
            continue  # R's own package listing
        narratives.append(path)
    excluded = [(axis[:-1], key, reason) for axis in ("samples","donors")
                for key,reason in axes[axis]["excluded"].items()]
    disclosure = "## "+df.report(run)

    # A written donor exception counts that donor's cells, so check it against that donor alone.
    notes = df.read(run,df.Q+"/qc_decision.json").get("donor_justifications") if df.Q+"/qc_decision.json" in inputs else None
    if notes and donor_cells:
        cohort_cells, cohort_count = axes["cells"], counts["cells"]
        for donor, note in notes.items():
            members = set(donor_cells[donor])
            kept = [k for k in cohort_cells["retained"] if k in members]
            lost = {k: v for k,v in cohort_cells["excluded"].items() if k in members}
            axes["cells"], counts["cells"] = df.transition(sorted(members), kept, lost), len(kept)
            inspect(note, f"donor_justifications {donor}")
            # This exact projection has already been audited in its own donor scope.
            exact.append(re.compile(r"\s+".join(map(re.escape, f"{donor!r}: {note!r}".split()))))
        axes["cells"], counts["cells"] = cohort_cells, cohort_count

    # A sample ID in a verified intake statistic is not a disclosure of why
    # it was removed. It cannot satisfy a required exclusion mention either.
    intake_stat = None
    if "blacklist_audited" in summary:
        from epigenomics_report import intake_text
        flagged = intake_text(plan["assay"],df.read(run,df.Q+"/qc_empirical.json"))["flagged"]
        intake_stat = re.compile(r"\s+".join(map(re.escape,flagged.split())))
    empirical_path = df.Q+"/qc_empirical.json"
    if summary.get("modality") == "proteomics" and empirical_path in inputs:
        fractions = df.read(run,empirical_path).get("missing_by_sample")
        if fractions:
            worst = max(fractions,key=fractions.get)
            intake_stat = re.compile(rf"(?<!\w){re.escape(worst)}\s+had\s+the\s+largest\s+missing\s+fraction\.")

    # The recorded reason stands alone. A second cause after it is not in the ledger.
    reason_end = r"(?=\s*(?:$|[.,;:!?]))(?!\s*[,;:]\s*(?:due to|because|owing to|as|since|on account of)\b)"

    def narrative(text, name, required=True, fid="", source="", extra=(), loose=False):
        if not isinstance(text, str):
            errors.append(f"{name} malformed narrative")
            return
        supplied = disclosure in text
        text = text.replace(disclosure, "")
        if intake_stat:
            text = intake_stat.sub(" ",text)
        for axis,key,reason in excluded:
            # A report wraps a long disclosure across lines.
            whole = f"Excluded {axis} {key} ({reason})"
            text = re.sub(r"\s+".join(map(re.escape,whole.split())), lambda m: whole, text)
        for axis,key,reason in excluded:
            pattern = rf"(?<!\w){re.escape(key)}(?!\w)"
            mentions = [line for line in text.splitlines() if re.search(pattern,line)
                        and (len(key)>1 or re.search(r"exclu|sample|donor",line,re.I))]
            if required and not supplied and not mentions:
                errors.append(f"{name} omitted exclusion {key}")
            for line in mentions:
                valid = rf"\bexcluded\s+(?:{axis}\s+)?{pattern}\s*\({re.escape(reason)}\)"
                if re.search(pattern, re.sub(valid+reason_end, "", line, flags=re.I)):
                    errors.append(f"{name} missing exclusion reason for {key}")
        for match in re.finditer(r"\bexcluded\s+(sample|donor|feature|cell)\s+([^\s()]+)", text, re.I):
            axis, key = match[1].lower()+"s", match[2].rstrip(".,;")
            reason = axes.get(axis, {}).get("excluded", {}).get(key)
            if reason is None or not re.match(rf"\s*\({re.escape(reason)}\)"+reason_end,
                                              text[match.end():],re.M):
                errors.append(f"{name} missing or invalid exclusion reason for {key}")
        for match in re.finditer(r"\b(donor|sample|feature|cell)\s+(?!(?:was|is|were|has)\b)([^\s(),;:]+)\s+(?:(?:was|is|has been)\s+)?(?:excluded|removed|dropped|filtered)\b",text,re.I):
            axis, key = match[1].lower()+"s", match[2].rstrip(".,;")
            if key not in axes.get(axis, {}).get("excluded", {}):
                errors.append(f"{name} false exclusion of {key}")
        for axis,key,reason in excluded:
            text = text.replace(f"Excluded {axis} {key} ({reason})","")
        inspect(text, name, fid, source, extra, loose)

    for path in sorted(narratives):
        text = df.vg.safe_path(run, path.relative_to(run).as_posix()).read_text()
        if path.suffix.lower() in (".html",".htm"):
            from numeric_report import html_text
            text = html_text(text).replace(df.report(run),"")
        if integration and path.name == "integration_audit.md":
            from stats_diagnostics import markdown
            if text != markdown(integration):
                errors.append("integration_audit.md differs from locked diagnostic values")
            continue
        narrative(text, path.name, bool(re.search("proposal|interpretation|summary|rebuttal|narrative",path.name,re.I)))
    for label, prose in embedded:
        narrative(prose, label, False)
    def inspect_fields(obj, field=""):
        if isinstance(obj, dict):
            for key, value in obj.items():
                inspect_fields(value, key)
        elif isinstance(obj, list):
            for value in obj:
                inspect_fields(value, field)
        elif isinstance(obj, str) and field.lower() in ("summary", "narrative", "interpretation",
                                                        "conclusion", "claims", "statement", "prose"):
            narrative(obj, field)
    inspect_fields(summary)
    claim_column = re.compile(r"(?:^|[ _-])(text|claims?|comments?|descriptions?|findings?|results?|statements?|notes?|"
                              r"narrative|summary|interpretation|conclusions?|prose)$", re.I)
    metadata = [run/k for k in (df.D, df.Q, "02_harmonization", "03_confounders")]
    for root in (out, review, *handoff, *metadata):
        for path in sorted(root.rglob("*")):
            if path.suffix.lower() not in (".csv",".tsv") or path.is_dir():
                continue
            name = path.name
            prose = None
            if audit_output(path) or shown(path) in database["files"]:
                continue    # receipted database responses, and tables just rebuilt from them, are not our prose
            base = run if path.is_relative_to(run) else root
            safe = df.vg.safe_path(base, path.relative_to(base).as_posix())
            if root == run/df.D and path.parent == root:
                # Deposited annotations describe external populations too. Only exempt
                # recognized sample sheets bound to intake, never arbitrary notes.
                if name in ("samples.csv", "intake_samples.csv", "obs.csv") and df.D+"/"+name in inputs:
                    continue
                manifest_key = df.D+"/intake_manifest.json"
                if (path.stem == "original_samples" and manifest_key in inputs
                        and df.digest(run, manifest_key) == inputs[manifest_key]):
                    manifest = df.read(run, manifest_key)
                    if manifest.get(name) == df.digest(run, df.D+"/"+name):
                        continue
            if root not in (out,review):
                # Matrices and measurement tables have no prose column, so only their header is read.
                with safe.open(encoding="utf-8-sig", newline="") as stream:
                    header = next(csv.reader(stream, delimiter="\t" if path.suffix.lower() == ".tsv" else ","), [])
                prose = {k for k in header if claim_column.search(k)
                         or root in handoff and k in ("expected","observed","detail")}  # the text columns of an audit
                if not prose:
                    continue
            for row in df.rows(safe):
                fields = [k for k in claim_fields(row) if prose is None or k in prose]
                if not fields and path != out/"scientific_claims.csv":
                    continue
                source = row.get("source_table", "")
                fid = row.get("feature_id", "")
                if source and source not in result["artifacts"] and source != df.RECEIPT \
                        and source not in database["files"]:
                    errors.append(f"unhashed claim source {source}")
                    continue
                extra = []
                if name == "scientific_claims.csv":
                    if row.get("metric_key"):
                        key, metric = row["metric_key"], row.get("metric_value", "")
                        if source.endswith(".json"):
                            actual, _ = json_path(df.read(run, source), key)
                        elif source.endswith(".csv"):
                            actual, _, error = resolve_csv_metric(Table(run/source), key, fid)
                            if error:
                                errors.append(error)
                        else:
                            errors.append(f"unsupported metric source {source}")
                            continue
                        if not eq(fnum(actual), fnum(metric)) and str(actual) != str(metric):
                            errors.append(f"unsupported metric {key}")
                        extra.append(fnum(actual))
                    for field in ("effect_size", "fdr"):
                        if row.get(field):
                            if fnum(row[field]) is None or not math.isfinite(float(row[field])):
                                errors.append(f"{name} invalid {field}")
                            inspect(f"{field.replace('_', ' ')}={row[field]}", name, fid, source)
                for field in fields:
                    if row.get(field):
                        narrative(row[field], name, False, fid, source, extra, root in metadata)
    return errors


def check_interpretation(run, ctx, A):
    p = safe_path(run, REL["interp"])
    if not p.is_file():
        return
    text = p.read_text(encoding="utf-8", errors="replace")

    def add(check, exp, obs, st, detail=""):
        A.add(REL["interp"], "", "", "", check, exp, obs, st, detail)

    check_pmids(ctx, text, add)
    hits = [] if ctx["causal"]["terms"] else CAUSAL_FAIL.findall(plain_text(text))
    if hits:
        add("causal_language", "association wording", f"{len(hits)} phrases, first: {hits[0]}", "WARN",
            "possible causal wording in prose; only the structured claims are gated")


def compute_audit(run: Path, fixture=False, *, numeric=True):
    """Run every check on the files as they are now and write nothing except a ledger tamper marker.
    Returns (Audit, summary, context, Stage 4 rows). numeric=False leaves out the numeric gate, for that gate itself."""
    run = Path(run).resolve()
    _TABLES.clear()                                     # never judge a table cached from earlier bytes
    A = Audit()
    import data_forensics as df
    if numeric and any((run/k).exists() for k in (df.RECEIPT, df.LOCK, df.LEDGER)):
        try:
            df.check(run, fixture=fixture, claim_audit=False)
        except df.ERRORS as exc:
            A.add(df.RECEIPT, "", "", "", "numeric_integrity", "grounded", str(exc), "FAIL")
    ctx = load_context(run, fixture)
    for error in visual_gate.plan_fixture_errors(run, fixture):
        A.add(REL["plan"], "", "", "", "run_mode", "live run", "fixture", "FAIL", error)
    for lab, k in (("design_gate", "design"), ("samples", "samples"), ("analysis_summary", "summary")):
        ok = (run / REL[k]).is_file()
        A.add(REL[k], "", "", "", f"context_{lab}", "exists", "present" if ok else "missing", "PASS" if ok else "WARN")
    rdf = fnum(ctx["design"].get("residual_df"))
    A.add(REL["design"], "", "", "", "context_residual_df", "numeric residual_df", fmt(rdf), "PASS" if rdf is not None else "WARN")
    A.add("05_review/", "", "", "", "context_stage2_gate", "critic_gate_stage2_r*.json present",
          f"round {ctx['gate2'].get('round')} {ctx['gate2'].get('gate_status')}" if ctx["gate2"] else "absent",
          "PASS" if ctx["gate2"] else "WARN", "" if ctx["gate2"] else "no Stage 2 critic gate file yet")
    de = mc = idmap = None
    for k in ("de", "mc", "idmap"):
        pth = safe_path(run, REL[k])
        if pth.is_file():
            t = get_table(pth)
            if k == "de":
                de = t
            elif k == "mc":
                mc = t
            else:
                idmap = t
        else:
            A.add(REL[k], "", "", "", f"input_{k}_present", "exists", "missing",
                  "FAIL" if k == "de" and not ctx["integration"] else "WARN")
    check_provenance(run, ctx, A)
    load_study_design(run, ctx, A)
    n2 = check_stage2(run, ctx, A, de, mc, idmap)
    bib, confirmed = check_bib(run, ctx, A)
    rows4 = check_stage4(run, ctx, A, de, idmap, bib, confirmed)
    check_interpretation(run, ctx, A)
    inputs = {}
    for rel in sorted({*REL.values(), *ctx["used"]}):
        pth = run / rel
        if pth.is_file() and not pth.is_symlink():
            inputs[rel] = sha256_file(pth)
    for g in ctx["gates"]:
        inputs[g["_path"]] = sha256_file(run / g["_path"])
    cnt = A.counts()
    summary = OrderedDict([
        ("status", "FAIL" if cnt.get("FAIL") else "PASS"),
        ("checks_total", len(A.rows)), ("pass", cnt.get("PASS", 0)), ("warn", cnt.get("WARN", 0)), ("fail", cnt.get("FAIL", 0)),
        ("stage2_claims", n2), ("stage4_claims", len(rows4)),
        ("stage4_tiers", dict(Counter(r["evidence_tier"] for r in rows4))),
        ("integration_present", ctx["integration"]),
        ("fixture", fixture), ("study_design", ctx["causal"]["design"]), ("ledger", ctx["ledger"]),
        ("database_sources", ctx["sources"]),
        ("claim_ids", [r["claim_id"].strip() for r in rows4]),
        ("inputs_sha256", inputs),
    ])
    return A, summary, ctx, rows4


def audit_outputs(run: Path, A, summary, ctx, rows4) -> dict[str, bytes]:
    """The audit files, as a pure function of compute_audit's result (and summary["checked_at_utc"] once it is set).
    Release and the numeric gate regenerate them, so a file that says anything else is refused."""
    table = io.StringIO(newline="")
    w = csv.DictWriter(table, fieldnames=AUDIT_COLS)
    w.writeheader()
    w.writerows(A.rows)
    return {"claim_audit.csv": table.getvalue().encode(),
            "claim_audit_summary.json": (json.dumps(summary, indent=2) + "\n").encode(),
            "trace.md": trace_text(run, ctx, A, rows4).encode()}


def selector_subject(run: Path, ctx, rows4) -> dict | None:
    """What a selector review signs: derivations.json by hash, the selectors in it, the receipts behind every database
    file in use and every claim that cites one. None when no claim rests on a database file."""
    if not rows4 or not (ctx["sources"] or ctx["database_claims"]):
        return None
    path = visual_gate.safe_path(run, REL["derived"])
    tables = visual_gate.load_json_strict(path)["tables"] if path.is_file() else []
    return {"derivations_sha256": sha256_file(path) if path.is_file() else None,
            "tables": [{k: t[k] for k in ("table", "records", "columns")} for t in tables],
            "database_sources": ctx["sources"], "claims": ctx["database_claims"]}


def reviewed_subject(run: Path, fixture=False) -> dict:
    """selector_subject of a run whose audit passes; a failing one has nothing to review yet."""
    A, _, ctx, rows4 = compute_audit(run, fixture)
    if A.fails():
        raise ValueError(f"the claim audit fails first: {A.fails()[0]['check']}: {A.fails()[0]['detail']}")
    subject = selector_subject(run, ctx, rows4)
    if subject is None:
        raise ValueError("no claim rests on a database file: there is no selector to review")
    return subject


def attest_selectors(run: Path, digest: str, reviewer: str, verdict="PASS", fixture=False) -> dict:
    """Record that a reviewer read every selector shown by --selectors. digest names exactly what was shown."""
    run = Path(run).resolve()
    subject = reviewed_subject(run, fixture)
    if digest != visual_gate.canonical_sha256(subject):
        raise ValueError("the selectors changed since they were shown: run --selectors again")
    record = {"schema": gate_verify.SELECTOR_REVIEW_SCHEMA, "run_id": run.name, "fixture": fixture is True,
              "reviewer": reviewer, "verdict": verdict, "subject_sha256": digest, **subject,
              "reviewed_at_utc": datetime.now(timezone.utc).isoformat(timespec="seconds")}
    record["review_sha256"] = visual_gate.canonical_sha256(record)
    errors = gate_verify.selector_review_errors(run, subject, fixture=fixture, record=record)
    if errors and verdict == "PASS":
        raise ValueError(errors[0])
    path = visual_gate.safe_path(run, gate_verify.SELECTOR_REVIEW_REL)
    path.parent.mkdir(parents=True, exist_ok=True)
    visual_gate.write_json(path, record)
    return record


def audit_receipt(run: Path, fixture, summary, outputs, auditors) -> dict:
    receipt = {"schema": gate_verify.CLAIM_RECEIPT_SCHEMA, "run_id": run.name, "fixture": fixture is True,
               **{k: summary[k] for k in ("status", "checks_total", "warn", "fail", "study_design", "ledger", "claim_ids",
                                          "database_sources", "inputs_sha256", "checked_at_utc")},
               "auditor_sha256": auditors,
               "outputs_sha256": {n: hashlib.sha256(body).hexdigest() for n, body in outputs.items()}}
    return {**receipt, "receipt_sha256": visual_gate.canonical_sha256(receipt)}


def run_audit(run: Path, out_dir: Path | None = None, fixture=False):
    """compute_audit, then write the audit files and the receipt that release re-verifies."""
    run = Path(run).resolve()
    home = visual_gate.safe_path(run, gate_verify.CLAIM_AUDIT_DIR)
    out_dir = home if out_dir is None else Path(out_dir).resolve()
    sealed = run / "final_handoff"
    if (sealed / "HANDOFF.json").exists() and out_dir.is_relative_to(sealed):
        raise ValueError("final_handoff/ is already packaged: writing into it would break its seal")
    A, summary, ctx, rows4 = compute_audit(run, fixture)
    summary["checked_at_utc"] = datetime.now(timezone.utc).isoformat(timespec="seconds")
    outputs = audit_outputs(run, A, summary, ctx, rows4)
    for folder in dict.fromkeys((home, out_dir)):
        folder.mkdir(parents=True, exist_ok=True)
        for name, body in outputs.items():
            (folder / name).write_bytes(body)
    visual_gate.write_json(run / gate_verify.CLAIM_RECEIPT_REL,
                           audit_receipt(run, fixture, summary, outputs, gate_verify.auditor_sha256()))
    return A, summary


# ------------------------------------------------------------------- trace
def _md(s):
    return str(s).replace("|", "\\|").replace("\n", " ").strip()


def trace_text(run, ctx, A, rows4) -> str:
    L = []
    c = lambda rel: f" [`{rel}`]"  # noqa: E731
    man, summ, des, plan = ctx["manifest"], ctx["summary"], ctx["design"], ctx["plan"]
    L += ["# Trace (generated deterministically by scripts/audit_claims.py)", "",
          "Every value below is read from the run file cited next to it.", ""]
    L += ["## 1. Data handling & intake", ""]
    for lab, v, rel in [("Accession", man.get("accession"), REL["manifest"]),
                        ("NCBI taxon id", plan.get("ncbi_taxon_id"), REL["plan"]),
                        ("Source file", man.get("source_filename"), REL["manifest"]),
                        ("Archive bytes", man.get("archive_bytes"), REL["manifest"]),
                        ("Local SHA-256", man.get("local_sha256"), REL["manifest"]),
                        ("Verification", man.get("verification"), REL["manifest"]),
                        ("Official Content-Length", (man.get("size_evidence") or {}).get("official_content_length"), REL["manifest"]),
                        ("filelist.txt status", (man.get("size_evidence") or {}).get("filelist_status"), REL["manifest"]),
                        ("Source samples", summ.get("source_samples"), REL["summary"]),
                        ("Samples analysed", len(ctx["samples"]) if ctx["samples"] else None, REL["samples"]),
                        ("Samples per condition", json.dumps(ctx["cond_counts"], sort_keys=True) if ctx["cond_counts"] else None,
                         REL["samples"]),
                        ("Features in source", summ.get("features_source"), REL["summary"])]:
        L.append(f"- {lab}: {v if v is not None else 'not recorded'}{c(rel)}")
    L += ["", "## 2. Method selection", ""]
    thr = ctx["thr"]
    for lab, v, rel in [("Design", summ.get("design"), REL["summary"]),
                        ("Contrast (numerator vs denominator)", f"{des.get('numerator')} vs {des.get('denominator')}", REL["design"]),
                        ("Model rank", des.get("model_rank"), REL["design"]),
                        ("Primary engine", "PyDESeq2 (table: 04_results/differential_expression.csv)", REL["summary"]),
                        ("Sensitivity engine", "edgeR (04_results/edger_results.csv; comparison in method_comparison.csv)", REL["summary"]),
                        ("Filter min_count", thr.get("min_count"), REL["thr"]),
                        ("Filter min_samples", thr.get("min_samples"), REL["thr"]),
                        ("Threshold gate status", ctx["thrgate"].get("status"), REL["thrgate"]),
                        ("Features tested", summ.get("features_tested"), REL["summary"]),
                        ("Features FDR < 0.05 (PyDESeq2)", summ.get("features_fdr_lt_0_05"), REL["summary"])]:
        L.append(f"- {lab}: {v if v is not None else 'not recorded'}{c(rel)}")
    L += ["", "## 3. Statistical rigor & confounder control", ""]
    L.append(f"- Design gate status: {des.get('status')}; contrast estimable: {des.get('contrast_estimable')}{c(REL['design'])}")
    L.append(f"- Residual degrees of freedom: {des.get('residual_df')}{c(REL['design'])}")
    L.append(f"- Biological units per condition: {json.dumps(summ.get('biological_units_per_condition'), sort_keys=True)}{c(REL['summary'])}")
    L.append(f"- Batch / donor columns: {des.get('batch_col')} / {des.get('donor_col')}{c(REL['design'])}")
    if ctx["gates"]:
        for g in ctx["gates"]:
            L.append(f"- Critic gate {g.get('stage')} round {g.get('round')}: {g.get('gate_status')} "
                     f"(fixture={g.get('fixture')}, tier A blockers={g.get('tier_a_blocking_count')}, "
                     f"LLM blockers={g.get('llm_blocking_count')}){c(g['_path'])}")
    else:
        L.append(f"- Critic gate files: none found under 05_review/{c('05_review/')}")
    sens = ctx["sens"]
    if sens:
        for k in ("nonzero_direction_agreement", "lfc_spearman", "median_absolute_log2fc_difference", "pydeseq2_fdr_lt_0_05",
                  "edger_fdr_lt_0_05", "both_fdr_lt_0_05", "shared_opposite_direction"):
            L.append(f"- Sensitivity {k}: {sens.get(k)}{c(REL['sens'])}")
    rdf = des.get("residual_df")
    L.append(f"- Small-sample caveat: residual_df = {rdf}; biological units per condition = "
             f"{json.dumps(summ.get('biological_units_per_condition'), sort_keys=True)}; dispersion estimates are "
             f"low-power{c(REL['design'])}{c(REL['summary'])}")
    L += ["", "## 4. Biological interpretation", ""]
    if not rows4:
        L.append(f"- `{REL['claims4']}` is absent or empty: no Stage 4 claims were audited.")
    else:
        worst = {}
        order = {"PASS": 0, "WARN": 1, "FAIL": 2}
        for r in A.rows:
            if r["source_file"] == REL["claims4"] and r["claim_id"]:
                if order[r["status"]] >= order.get(worst.get(r["claim_id"], "PASS"), 0):
                    worst[r["claim_id"]] = r["status"]
        tiers = Counter(r["evidence_tier"] for r in rows4)
        L.append(f"- Claims per evidence tier: {json.dumps(dict(sorted(tiers.items())))}{c(REL['claims4'])}")
        L += ["", "| claim_id | tier | statement | audit status |", "|---|---|---|---|"]
        for r in rows4:
            L.append(f"| {_md(r['claim_id'])} | {_md(r['evidence_tier'])} | {_md(r['statement'])} | {worst.get(r['claim_id'].strip(), 'PASS')} |")
        L.append(f"\nAudit statuses from `claim_audit.csv`; claims table: `{REL['claims4']}`.")
    try:
        qlog = read_json(safe_path(run, REL["qlog"])) if (run / REL["qlog"]).is_file() else []
    except (ValueError, json.JSONDecodeError):
        qlog = []
    L.append("")
    if isinstance(qlog, list) and qlog:
        hosts = {}
        for q in qlog:
            h = re.sub(r"^https?://([^/]+).*$", r"\1", str(q.get("url", "")))
            d = str(q.get("utc_timestamp", ""))[:10]
            e = hosts.setdefault(h, {"n": 0, "dates": set()})
            e["n"] += 1
            e["dates"].add(d)
        L.append(f"Databases queried{c(REL['qlog'])}:")
        for h in sorted(hosts):
            L.append(f"- {h}: {hosts[h]['n']} queries on {', '.join(sorted(hosts[h]['dates']))}")
    else:
        L.append(f"- No database query log found at `{REL['qlog']}`.")
    L += ["", "## 5. Scientific reasoning & limitations", ""]
    if rows4:
        seen = OrderedDict()
        for r in rows4:
            cv = r["caveats"].strip()
            if cv:
                seen.setdefault(cv, []).append(r["claim_id"])
        for cv, ids in seen.items():
            L.append(f"- Caveat ({', '.join(ids)}): {_md(cv)}{c(REL['claims4'])}")
    else:
        L.append(f"- `{REL['claims4']}` absent: no Stage 4 caveats to list.")
    pp = run / REL["proposal"]
    if pp.is_file():
        txt = pp.read_text(encoding="utf-8", errors="replace").splitlines()
        heads = [i for i, ln in enumerate(txt) if re.match(r"^#+\s", ln)]
        for i in heads:
            if re.search(r"caveat|limitation", txt[i], re.I):
                L.append(f"- Stage 2 proposal heading: {txt[i].lstrip('# ').strip()}{c(REL['proposal'])}")
    else:
        L.append(f"- No Stage 2 proposal at `{REL['proposal']}`.")
    L.append(f"- Integration across studies: {'present' if ctx['integration'] else 'none (single study; replicated tiers not permitted)'}"
             f"{c(REL['harm'])}")
    return "\n".join(L) + "\n"


# --------------------------------------------------------------- self-test
def _w(p: Path, text: str):
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(text, encoding="utf-8")


def _write_csv(p: Path, cols, rows):
    p.parent.mkdir(parents=True, exist_ok=True)
    with open(p, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols)
        w.writeheader()
        w.writerows(rows)


ESUMMARY = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi"
EPMC = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"
# Synthetic answers behind the two lookup tables of the synthetic run: (tag, url, params, body).
LOOKUPS = (
    ("gene", ESUMMARY, {"db": "gene", "id": "100,200"}, {"result": {"uids": ["100", "200"], **{
        uid: {"uid": uid, "name": symbol, "description": name, "organism": {"taxid": 10090}}
        for uid, symbol, name in (("100", "Csn2", "casein beta"), ("200", "Wap", "whey acidic protein"))}}}),
    ("milk", EPMC, {"query": "milk"}, {"hitCount": 22, "resultList": {"result": [
        {"title": "Mammary biology"}, {"title": "Other"}, {"title": "Third"}]}}),
    ("other", EPMC, {"query": "other"}, {"hitCount": 7, "resultList": {"result": [{"title": "Elsewhere"}]}}))
LOOKUP_TABLES = (
    ("id_map.csv", ("gene",), "result.*", {
        "entrez_id": "uid", "symbol": "name", "name": "description", "taxid": "organism.taxid", "status": "mapped:name",
        "query_database": "receipt:database", "query_date_utc": "receipt:date_utc"}),
    ("hits.csv", ("milk", "other"), "resultList.result", {
        "query_key": "query:query", "hit_count": "$hitCount", "rank": "@rank", "pmid": "pmid", "title": "title"}))


def fixture_fetch(run: Path, tag, url, params, body):
    """Receipt one fixture answer (no network). Returns the query log record."""
    with tempfile.TemporaryDirectory() as tmp:
        fixtures = Path(tmp) / "fixtures.json"
        fixtures.write_text(json.dumps({"schema": db_proxy.FIXTURE_SCHEMA, "recorded_utc": "2026-12-11T01:00:00+00:00",
                                        "responses": [{"url": url, "params": params, "body": body}]}))
        return db_proxy.fetch(url, run / REL["dbdir"], params=params, tag=tag, mode="fixture", fixtures=fixtures)


def fetch_summary(run: Path, pmid: str, title: str):
    return fixture_fetch(run, "pubmed", ESUMMARY, {"db": "pubmed", "id": pmid},
                         {"result": {"uids": [pmid], pmid: {"uid": pmid, "title": title}}})


def build_lookups(run: Path, fetch=fixture_fetch):
    """Receipt the synthetic lookups and derive id_map.csv and hits.csv from them."""
    seq = {tag: fetch(run, tag, url, params, body)["receipt_seq"] for tag, url, params, body in LOOKUPS}
    for table, tags, records, columns in LOOKUP_TABLES:
        db_proxy.derive(run / REL["dbdir"], table, [seq[t] for t in tags], columns, records)


def build_synthetic(run: Path):
    d = run / "04_results"
    _write_csv(d / "differential_expression.csv", ["feature_id", "baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj"], [
        dict(feature_id="100", baseMean="5000.5", log2FoldChange="8.592868199162348", lfcSE="0.19467054778440213", stat="44.1",
             pvalue="0.0", padj="0.0"),
        dict(feature_id="200", baseMean="120.25", log2FoldChange="-3.14159", lfcSE="0.5", stat="-6.2", pvalue="1e-9", padj="1.2e-5"),
        dict(feature_id="300", baseMean="10", log2FoldChange="0.1", lfcSE="0.3", stat="0.3", pvalue="0.7", padj="0.9")])
    _write_csv(d / "method_comparison.csv", ["feature_id", "log2FoldChange_pydeseq2", "padj_pydeseq2", "log2FoldChange_edger",
                                             "padj_edger", "classification"], [
        dict(feature_id="100", log2FoldChange_pydeseq2="8.592868199162348", padj_pydeseq2="0.0", log2FoldChange_edger="8.6",
             padj_edger="0.0", classification="both"),
        dict(feature_id="200", log2FoldChange_pydeseq2="-3.14159", padj_pydeseq2="1.2e-5", log2FoldChange_edger="-3.1",
             padj_edger="2e-5", classification="both")])
    _write_csv(d / "claims_table.csv", ["feature_id", "log2FoldChange", "lfcSE", "padj"], [
        dict(feature_id="100", log2FoldChange="8.592868199162348", lfcSE="0.19467054778440213", padj="0.0"),
        dict(feature_id="200", log2FoldChange="-3.14159", lfcSE="0.5", padj="1.2e-5")])
    fetch_summary(run, "12345678", "Mammary biology")
    build_lookups(run)
    _w(d / "citation.bib", "@article{smith2015,\n title={Mammary biology},\n author={Smith, A},\n year={2015},\n pmid={12345678}\n}\n"
       "@misc{ncbigene,\n title={NCBI Gene},\n note={Accessed 2026-12-11},\n urldate={2026-12-11}\n}\n")
    _w(d / "analysis_summary.json", json.dumps({"features_tested": 14631, "edgeR_sensitivity": {"lfc_spearman": 0.9991804567976142,
                                                                                              "both": 6505}}))
    _w(run / "01_download" / "design_gate.json", json.dumps({"residual_df": 3, "numerator": "lactating", "denominator": "pregnant",
                                                             "status": "PASS"}))
    _write_csv(run / "01_download" / "samples.csv", ["sample_id", "geo_id", "condition", "unit"],
               [dict(sample_id=f"S{i}", geo_id=f"GSM{i}", condition=c, unit=f"u{i}") for i, c in
                enumerate(["virgin", "virgin", "pregnant", "pregnant", "lactating", "lactating"])])
    _w(run / "05_review" / "critic_gate_stage2_r1.json", json.dumps({"stage": "stage2", "round": 1, "gate_status": "PASS",
                                                                     "fixture": False}))
    cols = S4_COLS
    base = dict(loso_stable="", citation_keys="smith2015", caveats="n = 2 per group; residual_df is small", source_table="04_results/differential_expression.csv")
    claims = [
        dict(base, claim_id="C1", statement="Csn2 is higher in lactating than pregnant samples (log2 fold change 8.59, padj below numerical precision; n = 2 per condition).",
             evidence_tier="SINGLE_STUDY_ONLY", feature_id="100", symbol="Csn2", effect_column="log2FoldChange",
             effect_size="8.592868199162348", fdr_column="padj", fdr="0.0", metric_key="", metric_value=""),
        dict(base, claim_id="C2", statement="Wap log2 fold change -3.14 with padj 1.2e-5 (n = 2 per condition).",
             evidence_tier="SINGLE_STUDY_ONLY", feature_id="200", symbol="Wap", effect_column="log2FoldChange",
             effect_size="-3.14159", fdr_column="padj", fdr="1.2e-5", metric_key="", metric_value=""),
        dict(base, claim_id="C3", statement="The edgeR sensitivity analysis gives a log fold change Spearman correlation of 0.999 across 14,631 tested features.",
             evidence_tier="EXPLORATORY_HYPOTHESIS", source_table="04_results/analysis_summary.json", feature_id="", symbol="",
             effect_column="", effect_size="", fdr_column="", fdr="", metric_key="edgeR_sensitivity.lfc_spearman",
             metric_value="0.9991804567976142"),
        dict(base, claim_id="C4", statement="This Entrez ID maps to Csn2 in the saved gene query.", evidence_tier="EXPLORATORY_HYPOTHESIS",
             source_table="04_results/db_queries/id_map.csv", feature_id="100", symbol="Csn2", effect_column="", effect_size="",
             fdr_column="", fdr="", metric_key="symbol", metric_value="Csn2", citation_keys="ncbigene"),
        dict(base, claim_id="C5", statement="The literature query returned 22 records, including 'Mammary biology'; ranked hits agree.",
             evidence_tier="EXPLORATORY_HYPOTHESIS", source_table="04_results/db_queries/hits.csv", feature_id="", symbol="",
             effect_column="", effect_size="", fdr_column="", fdr="", metric_key="query_key=milk:hit_count", metric_value="22"),
        dict(base, claim_id="C6", statement="Two retrieved records rank at or above 2 for that query.",
             evidence_tier="EXPLORATORY_HYPOTHESIS", source_table="04_results/db_queries/hits.csv", feature_id="", symbol="",
             effect_column="", effect_size="", fdr_column="", fdr="", metric_key="@count[query_key=milk&rank<=2]", metric_value="2"),
    ]
    _write_csv(d / "scientific_claims.csv", cols, claims)


def _mutate_claims(run: Path, claim_id, **changes):
    p = run / "04_results" / "scientific_claims.csv"
    cols, rows = read_csv(p)
    for r in rows:
        if r["claim_id"] == claim_id:
            r.update(changes)
    _write_csv(p, cols, rows)


def self_test():
    with tempfile.TemporaryDirectory() as td:
        td = Path(td)
        base = td / "base"
        build_synthetic(base)

        def audit(run):
            return run_audit(run, fixture=True)[0]

        A = audit(base)
        assert not A.fails(), [(r["claim_id"], r["check"], r["detail"]) for r in A.fails()][:5]
        assert (base / "05_review" / "claim_audit" / "trace.md").is_file()
        assert (base / "05_review" / "claim_audit" / "claim_audit.csv").is_file()
        assert eq(float("0.0"), 0.0) and not eq(float("nan"), float("nan")) and not eq(1e-300, 0.0)

        def case(name, fn, check):
            run = td / name / "base"                    # the ledger names its run folder
            shutil.copytree(base, run)
            fn(run)
            Ax = audit(run)
            assert any(r["status"] == "FAIL" and r["check"] == check for r in Ax.fails()), \
                f"{name}: expected FAIL on {check}, got {[(r['check']) for r in Ax.fails()]}"

        case("effect", lambda r: _mutate_claims(r, "C1", effect_size="8.6"), "gene_effect_match")
        case("fdr_tiny", lambda r: _mutate_claims(r, "C1", fdr="1e-300"), "gene_fdr_match")
        case("nofeature", lambda r: _mutate_claims(r, "C2", feature_id="999"), "gene_feature_exists")
        case("symbol", lambda r: _mutate_claims(r, "C2", symbol="Xyz"), "symbol_match")
        case("bibkey", lambda r: _mutate_claims(r, "C1", citation_keys="smith2015;nokey"), "citation_keys_in_bib")
        case("pmid", lambda r: _w(next((r / REL["dbdir"]).glob("pubmed_*.json")), '{"x": 1}'), "bib_pmid_traceable")
        case("pmid_claim", lambda r: _w(next((r / REL["dbdir"]).glob("pubmed_*.json")), '{"x": 1}'), "citation_traceable")
        case("number", lambda r: _mutate_claims(r, "C1", statement="Csn2 is higher (log2 fold change 8.59) in 42 transcripts; n = 2."),
             "statement_numbers")
        case("causal", lambda r: _mutate_claims(r, "C1", statement="Csn2 drives lactation (log2 fold change 8.59)."), "causal_language")
        case("traversal", lambda r: _mutate_claims(r, "C2", source_table="../../etc/passwd"), "source_table_in_run")
        case("abspath", lambda r: _mutate_claims(r, "C2", source_table="/etc/passwd"), "source_table_in_run")
        case("tier", lambda r: _mutate_claims(r, "C1", evidence_tier="REPLICATED_CONSISTENT"), "tier_requires_integration")
        case("caveat", lambda r: _mutate_claims(r, "C1", caveats="none"), "small_sample_caveat")
        case("s2_value", lambda r: _write_csv(r / "04_results" / "claims_table.csv", ["feature_id", "log2FoldChange", "lfcSE", "padj"],
                                              [dict(feature_id="100", log2FoldChange="8.59", lfcSE="0.19467054778440213", padj="0.0")]),
             "s2_log2FoldChange_match")
        case("metric", lambda r: _mutate_claims(r, "C3", metric_value="0.5"), "metric_match")
        case("sel_value", lambda r: _mutate_claims(r, "C5", metric_value="23"), "metric_match")
        case("sel_none", lambda r: _mutate_claims(r, "C5", metric_key="query_key=nope:hit_count"), "metric_match")
        case("typed_table", lambda r: _w(r / REL["dbdir"] / "hits.csv", "query_key,hit_count\nmilk,22\n"), "db_source_receipted")
        case("request_as_result", lambda r: _mutate_claims(r, "C5", metric_key="query_key=milk:query_key", metric_value="milk"),
             "metric_match")
        case("pmid_count", lambda r: _mutate_claims(r, "C5", caveats="PMID 12345678 genes"), "inline_pmid_receipted")
        case("sel_disagree", lambda r: _mutate_claims(r, "C5", metric_key="rank>=1:hit_count"), "metric_match")
        case("count", lambda r: _mutate_claims(r, "C6", metric_value="3"), "metric_match")
        case("count_syntax", lambda r: _mutate_claims(r, "C6", metric_key="@count(query_key=milk)"), "metric_match")
        # a cited title is exempt from the causal check, but only when it is exactly a cited bib title
        case("causal_title", lambda r: _mutate_claims(r, "C5", statement="The query returned 22 records, including 'Mammary biology "
                                                     "results in milk'.", citation_keys="smith2015"), "causal_language")
        tt = td / "title_ok" / "base"
        shutil.copytree(base, tt)
        shutil.rmtree(tt / REL["dbdir"] / db_proxy.LEDGER)
        (tt / REL["qlog"]).unlink()
        fetch_summary(tt, "12345678", "Prolactin loss results in impaired lactation")
        build_lookups(tt)
        _w(tt / "04_results" / "citation.bib", (tt / "04_results" / "citation.bib").read_text()
           .replace("Mammary biology", "Prolactin loss results in impaired lactation"))
        _mutate_claims(tt, "C5", statement="The query returned 22 records, including 'Prolactin loss results in impaired lactation'.")
        assert not audit(tt).fails(), "cited title should be exempt"
        # symlink escape
        def symlink(r):
            outside = td / "outside.csv"
            outside.write_text("feature_id,padj\n100,0.0\n")
            os.symlink(outside, r / "04_results" / "link.csv")
            _mutate_claims(r, "C2", source_table="04_results/link.csv")
        case("symlink", symlink, "source_table_in_run")
        # number tokenizer sanity
        toks = extract_numbers("GSE60450 Csn2 (Smith 2015) PMID: 123, 1.2e-5, 1.2 × 10^-5, 6,603, 98%, -3.1, virgin-mouse-1",
                               pmids={"123"})
        assert sorted(t["text"] for t in toks) == sorted(["1.2e-5", "1.2 × 10^-5", "6,603", "98%", "-3.1"]), \
            [t["text"] for t in toks]
    print("Claim audit regression checks passed.")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter,
                                 allow_abbrev=False)
    ap.add_argument("--run-dir")
    ap.add_argument("--out-dir")
    ap.add_argument("--fixture", action="store_true", help="offline test run: accept fixture receipts and TEST_PASS gates")
    ap.add_argument("--self-test", action="store_true")
    ap.add_argument("--selectors", action="store_true", help="show the database selectors and their digest")
    ap.add_argument("--attest-selectors", metavar="DIGEST", help="sign the selectors that --selectors showed")
    ap.add_argument("--reviewer")
    ap.add_argument("--verdict", choices=("PASS", "FAIL"), default="PASS")
    a = ap.parse_args()
    if a.self_test:
        from test_anchors import isolated_anchors
        with isolated_anchors():
            self_test()
        return 0
    if not a.run_dir:
        ap.error("--run-dir required")
    run = Path(a.run_dir).resolve()
    if a.selectors or a.attest_selectors:
        try:
            if a.attest_selectors:
                record = attest_selectors(run, a.attest_selectors, a.reviewer or "", a.verdict, a.fixture)
                print(f"selector review {record['verdict']} by {record['reviewer']}, subject {record['subject_sha256']}")
            else:
                subject = reviewed_subject(run, a.fixture)
                print(json.dumps(subject, indent=2))
                print(f"digest {visual_gate.canonical_sha256(subject)}")
        except (OSError, ValueError, KeyError, TypeError) as exc:
            print(f"selector review REFUSED: {exc}", file=sys.stderr)
            return 2
        return 0
    out = Path(a.out_dir).resolve() if a.out_dir else run / gate_verify.CLAIM_AUDIT_DIR
    try:
        A, s = run_audit(run, out, a.fixture)
    except (OSError, ValueError) as exc:
        print(f"claim audit ERROR: {exc}", file=sys.stderr)
        return 2
    print(f"claim audit {s['status']}: {s['checks_total']} checks, {s['pass']} pass, {s['warn']} warn, {s['fail']} fail "
          f"(stage2 claims {s['stage2_claims']}, stage4 claims {s['stage4_claims']}); out: {out}")
    for r in A.fails()[:8]:
        print(f"FAIL {r['source_file']} {r['claim_id']} {r['check']}: {r['detail'] or r['observed']}")
    return 1 if s["fail"] else 0


if __name__ == "__main__":
    sys.exit(main())
