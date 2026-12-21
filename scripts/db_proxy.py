#!/usr/bin/env python3
"""Database provenance proxy: the only place that attaches credentials and the only writer of query receipts.

scripts/db_query.py sends every external database request through fetch(). Each request appends one receipt to an
append-only, hash-chained ledger next to the saved responses:

    <run>/04_results/db_queries/provenance/rec_000000.json   genesis: ledger_id, run_id, mode
    <run>/04_results/db_queries/provenance/rec_000001.json   one request: database, endpoint, redacted query,
                                                             HTTP status, response file, SHA-256, record_count
    <run>/04_results/db_queries/provenance/LEDGER_HEAD.json  checkpoint (count, head hash)
    <run>/04_results/db_queries/provenance/LEDGER_TAMPERED.json   permanent marker, written on chain corruption

(An out_dir outside 04_results/db_queries/ keeps its own ledger in <out_dir>/provenance/.) The chain, checkpoint,
marker, strict JSON and symlink rules are those of scripts/visual_gate.py, whose helpers are reused. A saved response
is never overwritten: a different answer to the same query gets its own file. The chain makes edits evident; it is not
a signature, so a process that can rewrite the whole run folder could still forge a complete ledger.

Modes (argument, else DB_PROXY_MODE, else live). One ledger holds one mode:
    live      network request; receipts marked "live"
    fixture   answers come from a db_fixture/1 JSON file (DB_PROXY_FIXTURES) or an injected opener; no network;
              receipts marked "fixture", which can never support a live claim
    replay    re-serves the recorded response of an identical earlier query after verifying it; no network, no receipt

Credentials are read from the environment at request time (secret()) and attached in memory only. Callers may not
pass credentials in URLs, parameters, bodies or headers, and every stored string is redacted.

Lookup tables. A CSV built from saved responses is evidence only when derive() wrote it: 04_results/db_queries/
derivations.json then names the receipts, the record path and one selector per column, and derived_tables() rebuilds
the table from the receipted bytes and requires identical bytes. No row can be dropped and no value typed in. Fields
in which a response repeats its request (is_echo) describe the question, so only query_* columns may hold them.

    python3 scripts/db_proxy.py derive --run-dir runs/<run> --table hits.csv --receipts 2,3 \\
        --records resultList.result --column query_term=query:query --column hit_count='$hitCount' --column title=title
    python3 scripts/db_proxy.py verify --run-dir runs/<run>
    python3 scripts/db_proxy.py --self-test
"""
from __future__ import annotations

import argparse
import base64
import contextlib
import csv
import fcntl
import hashlib
import io
import json
import os
import re
import sys
import tempfile
import time
import unicodedata
import urllib.error
import urllib.parse
import urllib.request
import uuid
import xml.etree.ElementTree as ET
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from visual_gate import (HEX64, canonical_sha256, load_json_strict, load_receipt_file, now_utc,  # noqa: E402
                         parse_utc, safe_path, sha256_file, write_json, write_new_json)

USER_AGENT = "bioinfo-agent-stage4/1.0 (research pipeline; generic client)"
DEFAULT_MIN_INTERVAL = 0.4  # seconds between calls to the same host
_LAST_CALL: dict[str, float] = {}

RECEIPT_SCHEMA = "db_receipt/1"
HEAD_SCHEMA = "db_ledger_head/1"
FIXTURE_SCHEMA = "db_fixture/1"
DB_REL = "04_results/db_queries"
LEDGER = "provenance"
HEAD_NAME = "LEDGER_HEAD.json"
TAMPER_MARKER = "LEDGER_TAMPERED.json"
DERIVATION_SCHEMA = "db_derivations/1"
DERIVATIONS = "derivations.json"
REC_NAME = re.compile(r"rec_(\d{6})\.json")
MODES = ("live", "fixture", "replay")

# ------------------------------------------------------------------------------------------------ credentials
NCBI_HOSTS = ("ncbi.nlm.nih.gov", "eutils.ncbi.nlm.nih.gov")
# Environment variables that hold secrets here. .claude/hooks/pretool_guard.py keeps the same list and pattern
# (scripts/test_hooks.py checks they agree).
SECRET_ENV = ("NCBI_API_KEY", "GEMINI_API_KEY", "GOOGLE_API_KEY", "OPENAI_API_KEY", "ANTHROPIC_API_KEY")
SECRET_NAME = re.compile(r"[A-Z][A-Z0-9_]*(?:API_KEY|ACCESS_KEY|SECRET_KEY|PRIVATE_KEY|_TOKEN|_SECRET|_PASSWORD|_PAT)")
CREDENTIAL_FIELD = re.compile(r"(?:x[-_])?(?:goog[-_])?api[-_]?key|access[-_]?(?:key|token)|(?:auth|bearer|refresh)[-_]?"
                              r"token|client[-_]?secret|secret|passw(?:or)?d|(?:proxy-)?authorization|cookie", re.I)
MASKED_FIELD = re.compile(r"key|token|email", re.I)     # legitimate parameter names whose values are not stored
REDACTED = "[REDACTED]"
MIN_SECRET = 8


# env variable -> (hosts that may receive it, query parameter that carries it)
CREDENTIALS = {"NCBI_API_KEY": (NCBI_HOSTS, "api_key")}


def secret(name: str) -> str | None:
    """The value of a registered secret, read from the environment now and never cached."""
    if name not in SECRET_ENV:
        raise ValueError(f"{name} is not a registered credential")
    value = os.environ.get(name)
    if value and len(value) < MIN_SECRET:
        raise ValueError(f"{name} is shorter than {MIN_SECRET} characters: not a usable credential")
    return value or None


def _secret_values() -> list[str]:
    values = {v for k, v in os.environ.items()
              if len(v) >= MIN_SECRET and (k in SECRET_ENV or SECRET_NAME.fullmatch(k))}
    forms = set()
    for v in values:
        forms |= {v, urllib.parse.quote(v, safe=""), urllib.parse.quote_plus(v), json.dumps(v)[1:-1],
                  base64.b64encode(v.encode()).decode()}
    return sorted(forms, key=len, reverse=True)


def redact(text: str) -> str:
    """text without the value of any secret environment variable (plain, URL-encoded, JSON-escaped or base64)."""
    for value in _secret_values():
        text = text.replace(value, REDACTED)
    return text


def scrubbed_env() -> dict:
    """Environment for a child process that has no business with the database credentials."""
    return {k: v for k, v in os.environ.items() if k not in CREDENTIALS}


def _credentials_for(parsed) -> dict[str, str]:
    """{query parameter: value} for this endpoint. Sent over TLS only (or to loopback, for tests)."""
    host = (parsed.hostname or "").lower()
    if parsed.scheme != "https" and host not in ("127.0.0.1", "localhost", "::1"):
        return {}
    out = {}
    for name, (hosts, param) in CREDENTIALS.items():
        if any(host == h or host.endswith("." + h) for h in hosts):
            value = secret(name)
            if value:
                out[param] = value
    return out


def _names(obj):
    if isinstance(obj, dict):
        for k, v in obj.items():
            yield str(k)
            yield from _names(v)
    elif isinstance(obj, (list, tuple)):
        for v in obj:
            yield from _names(v)


def _refuse_credentials(url, query_pairs, params, json_body, form, text_body, headers) -> None:
    """Callers never handle credentials. The message names the field, never its value."""
    parsed = urllib.parse.urlsplit(url)
    if parsed.username is not None or parsed.password is not None:
        raise ValueError("credentials in the URL are refused: db_proxy reads them from the environment")
    for name in [k for k, _ in query_pairs] + list(_names([params, json_body, form, headers])):
        if CREDENTIAL_FIELD.fullmatch(name.strip()):
            raise ValueError(f"credential field {name!r} is refused: set it in the environment, db_proxy attaches it")
    blob = "\n".join([url, json.dumps([params, json_body, form, headers], default=str), text_body or ""])
    if redact(blob) != blob:
        raise ValueError("the request carries the value of a secret environment variable: refused")


# ------------------------------------------------------------------------------------------------ queries
_DATABASES = (("eutils.ncbi.nlm.nih.gov", "/", "NCBI E-utilities"), ("www.ebi.ac.uk", "/europepmc/", "Europe PMC"),
              ("rest.ensembl.org", "/", "Ensembl"), ("string-db.org", "/", "STRING"), ("reactome.org", "/", "Reactome"),
              ("biit.cs.ut.ee", "/gprofiler", "g:Profiler"), ("mygene.info", "/", "MyGene.info"),
              ("rest.uniprot.org", "/", "UniProt"), ("rest.kegg.jp", "/", "KEGG"))


def database_name(endpoint: str, params) -> str:
    parsed = urllib.parse.urlsplit(endpoint)
    host = (parsed.hostname or "").lower()
    for known, prefix, name in _DATABASES:
        if host == known and parsed.path.startswith(prefix):
            db = dict(map(tuple, params)).get("db") if name == "NCBI E-utilities" else None
            return f"{name}:{db}" if db else name
    return host


def _mask(name, value) -> str:
    """Masked values keep a short digest, so two queries that differ only there never share a query hash."""
    if MASKED_FIELD.fullmatch(str(name)):
        return f"{REDACTED} sha256:{hashlib.sha256(str(value).encode()).hexdigest()[:12]}"
    return redact(str(value))


def canonical_query(method, url, params=None, json_body=None, form=None, text_body=None) -> dict:
    """The redacted, order-independent description of a request that receipts store and hash."""
    parsed = urllib.parse.urlsplit(url)
    if parsed.scheme not in ("http", "https") or not parsed.hostname:
        raise ValueError("only http(s) URLs with a host can be queried")
    pairs = urllib.parse.parse_qsl(parsed.query, keep_blank_values=True) + [(k, v) for k, v in (params or {}).items()]
    body = None
    if json_body is not None:
        body = {"kind": "json", "value": json.loads(redact(json.dumps(json_body, default=str)))}
    elif text_body is not None:
        body = {"kind": "text", "value": redact(text_body)}
    elif form is not None:
        body = {"kind": "form", "value": sorted([str(k), _mask(k, v)] for k, v in form.items())}
    if body is not None:
        body["sha256"] = canonical_sha256(body["value"])
        if len(json.dumps(body["value"])) > 20_000:
            body["value"] = "[omitted: over 20000 characters, see sha256]"
    endpoint = redact(urllib.parse.urlunsplit((parsed.scheme, parsed.netloc.lower(), parsed.path, "", "")))
    query = {"method": method.upper(), "endpoint": endpoint,
             "params": sorted([str(k), _mask(k, v)] for k, v in pairs), "body": body}
    return {"database": database_name(endpoint, query["params"]), **query}


def _xml_root(body: bytes):
    if b"<!ENTITY" in body:
        return None                                     # untrusted: no entity expansion
    try:
        return ET.fromstring(body)
    except ET.ParseError:
        return None


def count_records(body: bytes, ok: bool = True) -> int | None:
    """Canonical number of records in a response, recomputable from the saved bytes (None when unknown)."""
    text = body.strip()
    if not ok or not text:
        return 0
    if text[:1] in (b"{", b"["):
        try:
            data = json.loads(text)
        except ValueError:
            return None
        if isinstance(data, list):
            return len(data)
        search, result = data.get("esearchresult"), data.get("result")
        if isinstance(search, dict):
            return len(search.get("idlist") or [])
        if isinstance(result, dict) and isinstance(result.get("uids"), list):
            return sum(isinstance(result.get(str(u)), dict) and "error" not in result[str(u)] for u in result["uids"])
        for holder in (data.get("resultList"), data.get("hits"), data):
            for key in ("result", "results", "data", "hits", "docs", "items", "records", "entries"):
                if isinstance(holder, dict) and isinstance(holder.get(key), list):
                    return len(holder[key])
        return 1 if data else 0
    if text[:1] == b"<":
        root = _xml_root(text)
        if root is None:
            return None
        if root.tag == "eSearchResult":
            return len(root.findall("IdList/Id"))
        return len(list(root))
    return sum(1 for line in text.splitlines() if line.strip())


def request_params(query: dict) -> dict[str, str]:
    """The stored (redacted) URL and form parameters of a receipted request."""
    params, body = dict(map(tuple, query["params"])), query.get("body") or {}
    if body.get("kind") == "form" and isinstance(body.get("value"), list):
        params.update(map(tuple, body["value"]))
    return params


def literature_records(receipt: dict, body: bytes) -> dict[str, dict]:
    """{pmid: {"title", "doi"}} for real bibliographic records in a receipted PubMed or Europe PMC response
    (key "doi:<doi>" for a record without a PMID, such as a preprint).

    Only a record with a title counts. NCBI echoes unknown IDs back with an error, other NCBI databases number their
    own records, and search hits are bare IDs: none of these shows that a paper exists."""
    query = receipt["query"]
    parsed = urllib.parse.urlsplit(query["endpoint"])
    host, params = (parsed.hostname or "").lower(), request_params(query)
    ncbi = host == "eutils.ncbi.nlm.nih.gov" and params.get("db") == "pubmed"
    epmc = host == "www.ebi.ac.uk" and parsed.path.startswith("/europepmc/")
    if parsed.scheme != "https" or not (ncbi or epmc) or not receipt.get("ok"):
        return {}
    out, text = {}, body.strip()

    def add(pmid, title, doi):
        doi = str(doi or "").strip().lower()
        key = str(int(pmid)) if str(pmid or "").isdigit() else f"doi:{doi}" if doi else None
        if key and isinstance(title, str) and title.strip():
            out[key] = {"title": title.strip(), "doi": doi}

    if text[:1] == b"{":
        try:
            data = json.loads(text)
        except ValueError:
            return {}
        if ncbi:
            result = data.get("result")
            for uid, rec in (result.items() if isinstance(result, dict) else ()):
                if isinstance(rec, dict) and "error" not in rec and str(rec.get("uid", uid)) == uid:
                    ids = rec.get("articleids") if isinstance(rec.get("articleids"), list) else []
                    add(uid, rec.get("title"), next((i.get("value") for i in ids if i.get("idtype") == "doi"), ""))
        else:
            results = (data.get("resultList") or {}).get("result")
            single = data.get("result")
            for rec in [*(results if isinstance(results, list) else []), *([single] if isinstance(single, dict) else [])]:
                if isinstance(rec, dict):
                    add(rec.get("pmid"), rec.get("title"), rec.get("doi"))
    elif text[:1] == b"<" and ncbi:
        root = _xml_root(text)
        for art in (root.iter("PubmedArticle") if root is not None else ()):
            title = art.find("MedlineCitation/Article/ArticleTitle")
            doi = next((i.text for i in art.findall("PubmedData/ArticleIdList/ArticleId")
                        if i.get("IdType") == "doi"), "")
            add(art.findtext("MedlineCitation/PMID"), "".join(title.itertext()) if title is not None else "", doi)
    return out


# ------------------------------------------------------------------------------------------------ ledger
class LedgerError(ValueError):
    """The receipt ledger cannot be trusted or extended."""


def ledger_home(out_dir) -> tuple[Path, Path, str]:
    """(root, folder that holds provenance/, run_id). Every path below root is checked for symlinks."""
    out = Path(os.path.abspath(out_dir))
    for folder in (out, *out.parents):
        if folder.name == "db_queries" and folder.parent.name == "04_results":
            root = folder.parent.parent
            return root, folder, root.resolve().name
    return out, out, out.resolve().name


def _safe_below(root: Path, path: Path) -> Path:
    """path, refusing a symlink at any level below root."""
    rel = path.relative_to(root).as_posix()
    return root.resolve() if rel == "." else safe_path(root, rel)


@contextlib.contextmanager
def _ledger_lock(home: Path):
    fd = os.open(home / f"{LEDGER}.lock", os.O_RDWR | os.O_CREAT | os.O_NOFOLLOW, 0o644)
    try:
        fcntl.flock(fd, fcntl.LOCK_EX)
        yield
    finally:
        fcntl.flock(fd, fcntl.LOCK_UN)
        os.close(fd)


def _close(folder: Path, reasons: list[str]) -> None:
    """Persist corruption: restoring the bytes later does not reopen this ledger."""
    with contextlib.suppress(FileExistsError):
        write_new_json(folder / TAMPER_MARKER, {"detected_utc": now_utc(), "reasons": reasons})


def _seal(body: dict) -> dict:
    return {**body, "receipt_sha256": canonical_sha256(body)}


def _sealed(rec) -> bool:
    return isinstance(rec, dict) and rec.get("schema") == RECEIPT_SCHEMA and \
        canonical_sha256({k: v for k, v in rec.items() if k != "receipt_sha256"}) == rec.get("receipt_sha256")


def _head(folder: Path) -> dict:
    head = load_receipt_file(folder / HEAD_NAME)
    if not isinstance(head, dict) or head.get("schema") != HEAD_SCHEMA or type(head.get("count")) is not int or \
            head["count"] < 1 or not HEX64.fullmatch(str(head.get("head_sha256"))):
        raise ValueError(f"{HEAD_NAME}: malformed checkpoint")
    return head


def _tail(folder: Path, mode: str) -> dict:
    """The last receipt, after the cheap checks made before every append. Caller holds the lock."""
    if (folder / TAMPER_MARKER).exists():
        raise LedgerError("receipt ledger was tampered with earlier and is closed: archive this db_queries folder and "
                          "repeat the queries")
    try:
        head = _head(folder)
        names = sorted(p.name for p in folder.iterdir())
        if names != [HEAD_NAME, *(f"rec_{i:06d}.json" for i in range(head["count"]))]:
            raise ValueError(f"the ledger files do not match the checkpoint of {head['count']} receipts")
        last = load_receipt_file(folder / names[-1])
        if not _sealed(last) or last["receipt_sha256"] != head["head_sha256"] or last["seq"] != head["count"] - 1:
            raise ValueError("the last receipt diverges from the checkpoint")
    except (OSError, ValueError) as exc:
        _close(folder, [str(exc)])
        raise LedgerError(f"receipt ledger is corrupt: {exc}") from exc
    if last["mode"] != mode:
        raise LedgerError(f"this ledger holds {last['mode']} receipts; a {mode} receipt may not be added")
    return last


def _open_ledger(root: Path, home: Path, mode: str) -> None:
    """Fail before any request is sent when the ledger cannot take its receipt."""
    _safe_below(root, home)
    if not (home / LEDGER).exists() and not (home / LEDGER).is_symlink():
        return
    folder = _safe_below(root, home / LEDGER)
    with _ledger_lock(home):
        _tail(folder, mode)


def _write(folder: Path, rec: dict) -> dict:
    rec = _seal(rec)
    write_new_json(folder / f"rec_{rec['seq']:06d}.json", rec)
    write_json(folder / HEAD_NAME, {"schema": HEAD_SCHEMA, "ledger_id": rec["ledger_id"], "count": rec["seq"] + 1,
                                    "head_sha256": rec["receipt_sha256"]})
    return rec


def _append(root: Path, home: Path, run_id: str, mode: str, stamp: str | None, body: dict) -> dict:
    """Append one receipt. Caller holds the lock. stamp fixes the time of fixture receipts (byte-identical reruns)."""
    folder = home / LEDGER
    if not folder.exists() and not folder.is_symlink():
        folder.mkdir()
        ledger_id = uuid.uuid4().hex if mode == "live" else hashlib.sha256(f"fixture:{run_id}".encode()).hexdigest()[:32]
        _write(folder, {"schema": RECEIPT_SCHEMA, "kind": "genesis", "seq": 0, "previous_receipt_sha256": None,
                        "ledger_id": ledger_id, "run_id": run_id, "mode": mode, "recorded_utc": stamp or now_utc()})
    last = _tail(_safe_below(root, folder), mode)
    when = stamp or now_utc()
    if parse_utc(when) < parse_utc(last["recorded_utc"]):
        when = last["recorded_utc"]                     # a clock step must not look like tampering
    return _write(folder, {"schema": RECEIPT_SCHEMA, "kind": "query", "seq": last["seq"] + 1,
                           "previous_receipt_sha256": last["receipt_sha256"], "ledger_id": last["ledger_id"],
                           "run_id": run_id, "mode": mode, "recorded_utc": when, **body})


QUERY_KEYS = frozenset({"schema", "kind", "seq", "previous_receipt_sha256", "ledger_id", "run_id", "mode", "recorded_utc",
                        "query", "query_sha256", "http_status", "ok", "error", "credentials_used", "response_file",
                        "response_sha256", "response_bytes", "response_redacted", "record_count", "receipt_sha256"})


def _walk(folder: Path, run_id: str) -> tuple[list[dict], list[str]]:
    names = sorted(p.name for p in folder.iterdir())
    if TAMPER_MARKER in names:
        return [], ["receipt ledger was tampered with earlier and is closed"]
    receipts, previous, genesis, last_time = [], None, None, None
    try:
        head = _head(folder)
        expected = [f"rec_{i:06d}.json" for i in range(head["count"])]
        if names != [HEAD_NAME, *expected]:
            raise ValueError(f"receipts are missing, added or renamed: the checkpoint records {head['count']}, found "
                             f"{[n for n in names if n != HEAD_NAME][-3:]} at the end")
        for seq, name in enumerate(expected):
            rec = load_receipt_file(folder / name)
            if not _sealed(rec):
                raise ValueError(f"{name} fails its hash check")
            genesis = genesis or rec
            if rec.get("seq") != seq or rec.get("previous_receipt_sha256") != previous:
                raise ValueError(f"{name} breaks the hash chain")
            if rec.get("kind") != ("query" if seq else "genesis") or (seq and set(rec) != QUERY_KEYS):
                raise ValueError(f"{name} is not a valid receipt")
            if rec.get("mode") not in ("live", "fixture") or \
                    any(rec.get(k) != genesis.get(k) for k in ("ledger_id", "run_id", "mode")):
                raise ValueError(f"{name} belongs to a different ledger")
            when = parse_utc(rec.get("recorded_utc"))
            if when is None or (last_time and when < last_time):
                raise ValueError(f"{name} has a missing or non-monotonic recorded_utc")
            previous, last_time = rec["receipt_sha256"], when
            receipts.append(rec)
        if previous != head["head_sha256"] or head.get("ledger_id") != genesis["ledger_id"]:
            raise ValueError("the last receipt diverges from the checkpoint")
    except (OSError, ValueError, KeyError, TypeError) as exc:
        _close(folder, [str(exc)])
        return [], [f"receipt ledger is corrupt: {exc}"]
    if genesis["run_id"] != run_id:
        return [], [f"the ledger belongs to run {genesis['run_id']!r}, not {run_id!r}"]
    return receipts, []


def response_errors(home: Path, rec: dict) -> list[str]:
    """The saved response must still be the receipted bytes, reached without a symlink."""
    name = f"receipt {rec['seq']}"
    try:
        path = safe_path(home, rec["response_file"])
        if not path.is_file():
            return [f"{name}: response file {rec['response_file']} is missing"]
        body = path.read_bytes()
    except (OSError, ValueError) as exc:
        return [f"{name}: {exc}"]
    if hashlib.sha256(body).hexdigest() != rec["response_sha256"]:
        return [f"{name}: response file {rec['response_file']} changed since it was receipted"]
    if count_records(body, rec["ok"]) != rec["record_count"]:
        return [f"{name}: record_count does not match the saved response"]
    return []


def verify_ledger(out_dir) -> dict:
    """Re-derive the whole ledger: {"present", "mode", "ledger_id", "head_sha256", "receipts" (queries), "errors"}.
    Any error means no receipt may be relied on."""
    root, home, run_id = ledger_home(out_dir)
    state = {"present": False, "mode": None, "ledger_id": None, "head_sha256": None, "receipts": [], "errors": []}
    if not (home / LEDGER).exists() and not (home / LEDGER).is_symlink():
        return state
    state["present"] = True
    try:
        folder = _safe_below(root, home / LEDGER)
        if not folder.is_dir():
            raise ValueError(f"{LEDGER} is not a folder")
        with _ledger_lock(home):
            receipts, errors = _walk(folder, run_id)
    except (OSError, ValueError) as exc:
        receipts, errors = [], [str(exc)]
    if receipts:
        state.update(mode=receipts[0]["mode"], ledger_id=receipts[0]["ledger_id"],
                     head_sha256=receipts[-1]["receipt_sha256"])
    queries = receipts[1:]
    state["errors"] = errors + [e for rec in queries for e in response_errors(home, rec)]
    state["receipts"] = [] if state["errors"] else queries
    return state


# ------------------------------------------------------------------------------------------------ derived tables
# Request settings. Their values (page=1) say nothing about the search, so an equal result is no echo; the names are.
SETTINGS = frozenset({"retmax", "retstart", "pagesize", "perpage", "page", "pagenumber", "limit", "offset", "cursormark"})
ECHO = re.compile(r"(?:original|input|user|search|raw|effective|parsed|submitted|normali[sz]ed|echoed)?"
                  r"(?:quer(?:y|ies)|requests?)(?:strings?|str|texts?|terms?|translations?|param(?:eter)?s?|args|arguments|"
                  r"variables|url|uri|key|id|item|index|value|input|body|header|echo|details?|info|type)?|"
                  r"search(?:terms?|text|strings?|param(?:eter)?s?|url)|translation(?:set|stack)|param(?:eter)?s?|args|q")


def _plain(name) -> str:
    return "".join(c for c in unicodedata.normalize("NFKC", str(name)).casefold() if c.isalnum())


def is_echo(path: str) -> bool:
    """True when a dotted path runs through a field where databases repeat the request (request.queryString,
    esearchresult.querytranslation, responseHeader.params.q). Case and punctuation are ignored."""
    return any(ECHO.fullmatch(part) or part in SETTINGS for part in map(_plain, path.split(".")))


def request_values(query: dict) -> set[str]:
    """Every value the stored request sent, whole and split at list separators, except the SETTINGS."""
    found = set(query["endpoint"].split("/")[3:])

    def walk(value, name=""):
        if isinstance(value, dict):
            for k, v in value.items():
                walk(v, k)
        elif isinstance(value, list):
            for v in value:
                walk(v, name)
        elif _plain(name) not in SETTINGS:
            found.update((str(value), *re.split(r"[,;|\n]", str(value))))
    walk(request_params(query))
    body = query.get("body") or {}
    if body.get("kind") != "form":
        walk(body.get("value", ""))
    return {v.strip(" \t\r\n\"'") for v in found} - {""}


COLUMN_NAME = re.compile(r"[A-Za-z][A-Za-z0-9_]*")
SPEC_KEYS = frozenset({"table", "table_sha256", "receipts", "records", "columns"})


def _dig(obj, path: str):
    """The value at a dotted path of keys and list positions, or None."""
    for part in path.split(".") if path else ():
        if isinstance(obj, dict):
            obj = obj.get(part)
        elif isinstance(obj, list) and part.isdigit() and int(part) < len(obj):
            obj = obj[int(part)]
        else:
            return None
    return obj


def _response_records(body: bytes, where: str) -> tuple[object, list[tuple[str, object]]]:
    """(document, [(key, record)]) of one response. Numbers keep the digits the database sent.

    where: a dotted path to a JSON list or object ("" is the root). "path.*" lists the objects held by the object at
    path. Delimited text has one record per line: "" reads a header line, "lines" numbers the columns from 0."""
    text = body.decode("utf-8")
    if text.lstrip()[:1] in ("{", "["):
        doc = json.loads(text, parse_int=str, parse_float=str, parse_constant=str)
        spread = where == "*" or where.endswith(".*")
        found = _dig(doc, where[:-1].rstrip(".") if spread else where)
        if spread and isinstance(found, dict):
            return doc, [(k, v) for k, v in found.items() if isinstance(v, dict)]
        if isinstance(found, list) and not spread:
            return doc, [(str(i), v) for i, v in enumerate(found)]
        if isinstance(found, dict) and not spread:
            return doc, [("", found)]
        raise ValueError(f"no records at {where!r}")
    if text.lstrip()[:1] == "<" or where not in ("", "lines"):
        raise ValueError(f"no records at {where!r}: only JSON and delimited text can be read (request JSON)")
    if re.search(r"\r(?!\n)", text):
        raise ValueError("the response has a bare carriage return, so its rows are ambiguous")
    how = {"delimiter": "\t", "quoting": csv.QUOTE_NONE} if "\t" in text.split("\n", 1)[0] else {}
    rows = [r for r in csv.reader(io.StringIO(text, newline=""), **how) if r]
    header = [str(i) for i in range(max(map(len, rows), default=0))] if where else rows.pop(0) if rows else []
    if len(set(header)) != len(header) or any(len(r) > len(header) for r in rows):
        raise ValueError("the response is not a table with one name per column")
    return {}, [(str(i), dict(zip(header, r))) for i, r in enumerate(rows)]


def _cell(selector: str, column: str, receipt: dict, doc, where: str, key: str, position: int, record) -> str:
    """One value. query_* columns describe the request, also where the response repeats it (is_echo), and every other
    column comes from the response. An echo under an unknown name is left to the audit (request_values) and to the
    reviewer who signs the selectors in derivations.json."""
    source, _, name = selector.partition(":")
    asks = source in ("query", "receipt")
    if not asks:
        field = name if source == "mapped" else selector
        asks = is_echo(field[1:] if field.startswith("$") else f"{where}.{key}" + ("" if field.startswith("@") else f".{field}"))
    if asks != column.startswith("query_"):
        raise ValueError(f"column {column!r}: query_* columns, and only they, take query:<parameter>, receipt:<field> or a "
                         f"field that repeats the request ({selector!r})")
    if source == "query":
        value = request_params(receipt["query"]).get(name)
    elif source == "receipt":
        value = {"database": receipt["query"]["database"], "date_utc": receipt["recorded_utc"][:10]}.get(name)
    elif source == "mapped":
        return "mapped" if _dig(record, name) not in (None, "", [], {}) else "unmapped"
    elif selector in ("@key", "@rank", "@"):
        value = {"@key": key, "@rank": str(position), "@": record}[selector]
    else:
        value = _dig(doc, selector[1:]) if selector.startswith("$") else _dig(record, selector)
    if isinstance(value, (dict, list)):
        raise ValueError(f"column {column!r}: {selector!r} is not a single value")
    return "" if value is None else str(value).lower() if isinstance(value, bool) else str(value)


def _derive(home: Path, spec: dict, receipts: dict[str, dict]) -> tuple[bytes, list[dict]]:
    """(table bytes, receipts used). A pure function of the receipted responses and the selectors."""
    if not isinstance(spec, dict) or set(spec) != SPEC_KEYS or not isinstance(spec["records"], str):
        raise ValueError("malformed derivation")
    columns, used = spec["columns"], []
    if not isinstance(columns, dict) or not columns or \
            not all(COLUMN_NAME.fullmatch(c) and isinstance(v, str) and v for c, v in columns.items()):
        raise ValueError("columns must map plain names to selectors")
    if not isinstance(spec["receipts"], list) or not spec["receipts"]:
        raise ValueError("no receipt is named")
    table = [list(columns)]
    for link in spec["receipts"]:
        rec = receipts.get(link.get("receipt_sha256")) if isinstance(link, dict) else None
        if rec is None or link != {k: rec[k] for k in ("receipt_sha256", "response_sha256")}:
            raise ValueError("a named receipt is not in the verified ledger")
        if not rec["ok"]:
            raise ValueError(f"receipt {rec['seq']} records a failed query")
        if any(rec["query_sha256"] == r["query_sha256"] for r in used):
            raise ValueError(f"receipt {rec['seq']} repeats a query: its records would be counted twice")
        used.append(rec)
        body = safe_path(home, rec["response_file"]).read_bytes()
        if hashlib.sha256(body).hexdigest() != rec["response_sha256"]:
            raise ValueError(f"receipt {rec['seq']}: the response changed")
        doc, records = _response_records(body, spec["records"])
        for position, (key, record) in enumerate(records, 1):
            table.append([_cell(sel, col, rec, doc, spec["records"], key, position, record) for col, sel in columns.items()])
    # The CRLF terminator makes the writer quote both CR and LF inside a value ("\n" alone leaves a bare CR unquoted, which
    # readers take for a new row). Reading the text back must give exactly these rows and cells.
    out = io.StringIO(newline="")
    csv.writer(out, lineterminator="\r\n").writerows(table)
    if list(csv.reader(io.StringIO(out.getvalue(), newline=""), strict=True)) != table:
        raise ValueError("a value does not survive as one CSV cell")
    return out.getvalue().encode(), used


def _read_derivations(home: Path) -> list[dict]:
    path = safe_path(home, DERIVATIONS)
    if not path.exists():
        return []
    doc = load_receipt_file(path)
    if not isinstance(doc, dict) or set(doc) != {"schema", "tables"} or doc["schema"] != DERIVATION_SCHEMA or \
            not isinstance(doc["tables"], list):
        raise ValueError(f"{DERIVATIONS} is malformed")
    return doc["tables"]


def _table_path(home: Path, table) -> Path:
    path = safe_path(home, table)
    if path.suffix != ".csv" or path.relative_to(home.resolve()).as_posix() != table or LEDGER in Path(table).parts:
        raise ValueError(f"{table!r} is not a plain .csv path inside the query folder")
    return path


def derived_tables(out_dir, receipts: list[dict]) -> tuple[dict[str, list[dict]], list[str]]:
    """({table: receipts it was rebuilt from}, errors). receipts: the usable ones of verify_ledger(). A registered table
    counts only while its saved bytes equal the rebuilt ones."""
    home = ledger_home(out_dir)[1]
    by_sha, tables, errors = {r["receipt_sha256"]: r for r in receipts}, {}, []
    try:
        specs = _read_derivations(home)
    except (OSError, ValueError) as exc:
        return {}, [str(exc)]
    names = [s.get("table") if isinstance(s, dict) else None for s in specs]
    for name, spec in zip(names, specs):
        try:
            if names.count(name) != 1:
                raise ValueError("registered twice")
            path = _table_path(home, name)
            body, used = _derive(home, spec, by_sha)
            if spec["table_sha256"] != hashlib.sha256(body).hexdigest() or not path.is_file() or path.read_bytes() != body:
                raise ValueError("the table differs from its receipted responses")
            tables[name] = used
        except (OSError, ValueError, KeyError, TypeError, AttributeError, csv.Error) as exc:
            errors.append(f"{name}: {exc}")
    return tables, errors


def derive(out_dir, table: str, receipts: list[int], columns: dict[str, str], records: str = "") -> dict:
    """Build a lookup table from receipted responses (by receipt number) and register how. Returns the registration."""
    root, home, _ = ledger_home(out_dir)
    state = verify_ledger(home)
    if state["errors"] or not state["present"]:
        raise LedgerError(f"cannot derive a table: {(state['errors'] or ['no receipt ledger'])[0]}")
    by_seq = {r["seq"]: r for r in state["receipts"]}
    missing = [n for n in receipts if n not in by_seq]
    if missing:
        raise ValueError(f"no receipt {missing[0]} in the ledger")
    path = _table_path(home, table)
    if any(r["response_file"] == table for r in state["receipts"]):
        raise ValueError(f"{table} is a saved response")
    spec = {"table": table, "table_sha256": "", "records": records, "columns": dict(columns),
            "receipts": [{k: by_seq[n][k] for k in ("receipt_sha256", "response_sha256")} for n in receipts]}
    body, _ = _derive(home, spec, {r["receipt_sha256"]: r for r in state["receipts"]})
    spec["table_sha256"] = hashlib.sha256(body).hexdigest()
    with _ledger_lock(_safe_below(root, home)):
        others = [s for s in _read_derivations(home) if s.get("table") != table]
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(body)
        write_json(home / DERIVATIONS, {"schema": DERIVATION_SCHEMA, "tables": [*others, spec]})
    return spec


# ------------------------------------------------------------------------------------------------ transport
def _ssl_context():
    """Verified TLS context. Prefer certifi, then common OS bundles; never disables verification."""
    import ssl
    try:
        import certifi
        return ssl.create_default_context(cafile=certifi.where())
    except Exception:
        pass
    for cand in ("/etc/ssl/cert.pem", "/etc/ssl/certs/ca-certificates.crt"):
        if os.path.exists(cand):
            return ssl.create_default_context(cafile=cand)
    return ssl.create_default_context()


def _open_live(req, timeout=None):
    return urllib.request.urlopen(req, timeout=timeout, context=_ssl_context())


def _send(open_fn, url, data, headers, method, host, min_interval, retries, backoff, timeout):
    """(status, body, content type, error) with rate limiting and bounded retries."""
    status, body, ctype, err = None, b"", "", None
    for attempt in range(retries + 1):
        wait = min_interval - (time.monotonic() - _LAST_CALL.get(host, 0.0))
        if wait > 0:
            time.sleep(wait)
        _LAST_CALL[host] = time.monotonic()
        req = urllib.request.Request(url, data=data, headers=headers, method=method)
        try:
            with open_fn(req, timeout=timeout) as resp:
                status = getattr(resp, "status", None) or resp.getcode()
                body = resp.read()
                ctype = resp.headers.get("Content-Type", "")
            err = None
            break
        except urllib.error.HTTPError as e:
            status, err = e.code, f"HTTPError {e.code}"
            body = e.read() if hasattr(e, "read") else b""
            ctype = e.headers.get("Content-Type", "") if e.headers else ""
            ra = e.headers.get("Retry-After") if e.headers else None
            e.close()
            if e.code not in (429, 500, 502, 503, 504):
                break
            delay = float(ra) if ra and ra.isdigit() else backoff ** (attempt + 1)
        except (urllib.error.URLError, TimeoutError, ConnectionError, OSError) as e:
            status, body, err = None, b"", redact(f"{type(e).__name__}: {e}")
            if "CERTIFICATE_VERIFY_FAILED" in str(e):
                break  # deterministic TLS failure; do not retry
            delay = backoff ** (attempt + 1)
        if attempt < retries:
            time.sleep(delay)
    return status, body, ctype, err


def _fixture_answer(fixtures, query_sha256: str, label: str):
    """(status, body, content type, error, stamp) for a query recorded in a db_fixture/1 file."""
    path = fixtures or os.environ.get("DB_PROXY_FIXTURES")
    if not path:
        raise ValueError("fixture mode needs a fixture file (DB_PROXY_FIXTURES or fixtures=): the network is never used")
    doc = load_json_strict(Path(path))
    if not isinstance(doc, dict) or doc.get("schema") != FIXTURE_SCHEMA or parse_utc(doc.get("recorded_utc")) is None:
        raise ValueError(f"{Path(path).name} is not a {FIXTURE_SCHEMA} file with a recorded_utc")
    for item in doc.get("responses") or []:
        q = canonical_query(item.get("method", "GET"), item["url"], item.get("params"), item.get("json_body"),
                            item.get("form"), item.get("text_body"))
        if canonical_sha256(q) == query_sha256:
            body, status = item.get("body", ""), item.get("status", 200)
            raw = body.encode() if isinstance(body, str) else json.dumps(body).encode()
            return status, raw, item.get("content_type", "application/json"), \
                None if 200 <= status < 300 else f"HTTPError {status}", doc["recorded_utc"]
    raise ValueError(f"no fixture response for {label}: the network is never used in fixture mode")


def _digest(method: str, url: str, params, body, form) -> str:
    payload = json.dumps({"m": method, "u": url, "p": params, "j": body, "f": form}, sort_keys=True,
                         separators=(",", ":"), default=str)
    return hashlib.sha256(payload.encode()).hexdigest()


def _ext_for(content_type: str, body: bytes) -> str:
    ct = (content_type or "").lower()
    if "json" in ct or body[:1] in (b"{", b"["):
        return "json"
    if "xml" in ct:
        return "xml"
    if "tab-separated" in ct or "tsv" in ct:
        return "tsv"
    return "txt"


def _store(folder: Path, stem: str, ext: str, body: bytes) -> str:
    """Save a response without ever replacing an earlier, different one (its receipt still names those bytes)."""
    sha = hashlib.sha256(body).hexdigest()
    for name in (f"{stem}.{ext}", f"{stem}_{sha[:12]}.{ext}"):
        path = folder / name
        if path.is_symlink():
            raise ValueError(f"symlink in place of response file {name}")
        if not path.exists():
            with open(path, "xb") as fh:
                fh.write(body)
            return name
        if path.is_file() and sha256_file(path) == sha:
            return name
    raise ValueError(f"response file {stem}.{ext} cannot be stored")


def _read_log(path: Path) -> list:
    if path.is_symlink():
        raise ValueError("query_log.json is a symlink")
    if not path.exists():
        return []
    entries = load_json_strict(path)
    if not isinstance(entries, list):
        raise ValueError("query_log.json is not a list")
    return entries


def fetch(url: str, out_dir, *, method: str = "GET", params: dict | None = None, json_body=None,
          form: dict | None = None, text_body: str | None = None, tag: str = "q",
          min_interval: float = DEFAULT_MIN_INTERVAL, retries: int = 4, backoff: float = 1.5, timeout: float = 120.0,
          headers: dict | None = None, opener=None, mode: str | None = None, fixtures=None) -> dict:
    """One receipted request. Returns the query_log.json record plus "ok" and "path".

    Network and HTTP failures are receipted and returned with ok=False. A refused credential, an untrustworthy
    ledger or a missing fixture raises ValueError before anything is sent."""
    method = method.upper()
    mode = mode or ("fixture" if opener is not None else os.environ.get("DB_PROXY_MODE") or "live")
    if mode not in MODES:
        raise ValueError(f"unknown mode {mode!r}: expected one of {MODES}")
    if opener is not None and mode != "fixture":
        raise ValueError("an injected opener can only produce fixture receipts")
    parsed = urllib.parse.urlsplit(url)
    _refuse_credentials(url, urllib.parse.parse_qsl(parsed.query, keep_blank_values=True), params, json_body, form,
                        text_body, headers)
    query = canonical_query(method, url, params, json_body, form, text_body)
    query_sha = canonical_sha256(query)
    out_dir = Path(os.path.abspath(out_dir))
    root, home, run_id = ledger_home(out_dir)
    if LEDGER in out_dir.relative_to(home).parts:
        raise ValueError(f"{LEDGER}/ holds receipts only")
    if mode == "replay":
        return _replay(home, query_sha, f"{method} {query['endpoint']}")
    root.mkdir(parents=True, exist_ok=True)
    _safe_below(root, out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    _open_ledger(root, home, mode)
    _read_log(out_dir / "query_log.json")

    digest = _digest(method, url, params, json_body,
                     form if text_body is None else {"text_sha256": hashlib.sha256(text_body.encode()).hexdigest()})
    safe_tag = "".join(c if c.isalnum() or c in "-_" else "_" for c in tag)
    used, stamp = [], None
    if mode == "fixture" and opener is None:
        status, body, ctype, err, stamp = _fixture_answer(fixtures, query_sha, f"{method} {query['endpoint']}")
    else:
        creds = _credentials_for(parsed) if opener is None else {}
        used = sorted(name for name, (_, param) in CREDENTIALS.items() if param in creds)
        send = {**(params or {}), **creds}             # in memory only
        full_url = url + (("&" if "?" in url else "?") + urllib.parse.urlencode(send) if send else "")
        data, hdrs = None, {"User-Agent": USER_AGENT, "Accept": "application/json, */*;q=0.5"}
        if json_body is not None:
            data, hdrs["Content-Type"] = json.dumps(json_body).encode(), "application/json"
        elif text_body is not None:
            data, hdrs["Content-Type"] = text_body.encode(), "text/plain"
        elif form is not None:
            data, hdrs["Content-Type"] = urllib.parse.urlencode(form).encode(), "application/x-www-form-urlencoded"
        if method == "POST" and data is None:
            data = b""
        hdrs.update(headers or {})
        status, body, ctype, err = _send(_open_live if opener is None else opener.open, full_url, data, hdrs, method,
                                         parsed.netloc.lower(), min_interval, retries, backoff, timeout)
    clean = body
    for value in _secret_values():                      # a server may echo the request URL
        clean = clean.replace(value.encode(), REDACTED.encode())
    ok = err is None and status is not None and 200 <= status < 300
    count = count_records(clean, ok)
    with _ledger_lock(home):
        fname = _store(out_dir, f"{safe_tag}_{digest[:12]}{'' if ok else '_FAILED'}", _ext_for(ctype, clean), clean)
        sha = hashlib.sha256(clean).hexdigest()
        receipt = _append(root, home, run_id, mode, stamp, {
            "query": query, "query_sha256": query_sha, "http_status": status, "ok": ok, "error": err,
            "credentials_used": used, "response_file": (out_dir / fname).relative_to(home).as_posix(),
            "response_sha256": sha, "response_bytes": len(clean), "response_redacted": clean != body,
            "record_count": count})
        rec = {"url": redact(url), "method": method, "params_digest": digest,
               "params_keys": sorted([*(params or {}), *(form or {}),
                                      *(json_body if isinstance(json_body, dict) else [])]),
               "status": status, "utc_timestamp": receipt["recorded_utc"][:19] + "Z", "response_file": fname,
               "response_sha256": sha, "bytes": len(clean), "database": query["database"], "record_count": count,
               "mode": mode, "receipt_seq": receipt["seq"], "receipt_sha256": receipt["receipt_sha256"]}
        if err:
            rec["error"] = err
        write_json(out_dir / "query_log.json", [*_read_log(out_dir / "query_log.json"), rec])
    return dict(rec, ok=ok, path=str(out_dir / fname))


def _replay(home: Path, query_sha: str, label: str) -> dict:
    state = verify_ledger(home)
    if state["errors"]:
        raise LedgerError(f"cannot replay: {state['errors'][0]}")
    hit = next((r for r in reversed(state["receipts"]) if r["query_sha256"] == query_sha and r["ok"]), None)
    if hit is None:
        raise ValueError(f"no receipted response to replay for {label}")
    return {"url": hit["query"]["endpoint"], "method": hit["query"]["method"], "status": hit["http_status"],
            "utc_timestamp": hit["recorded_utc"][:19] + "Z", "response_file": hit["response_file"],
            "response_sha256": hit["response_sha256"], "bytes": hit["response_bytes"],
            "database": hit["query"]["database"], "record_count": hit["record_count"], "mode": hit["mode"],
            "receipt_seq": hit["seq"], "receipt_sha256": hit["receipt_sha256"], "replayed": True, "ok": True,
            "path": str(home / hit["response_file"])}


# ------------------------------------------------------------------------------------------------ self-test
def self_test() -> int:
    """Offline smoke test; the full regressions are in scripts/test_db_provenance.py."""
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi"
        doc = {"schema": FIXTURE_SCHEMA, "recorded_utc": "2026-01-01T00:00:00+00:00", "responses": [
            {"url": url, "params": {"db": "pubmed", "id": "1"},
             "body": {"result": {"uids": ["1"], "1": {"uid": "1", "title": "T"}}}}]}
        (tmp / "fx.json").write_text(json.dumps(doc))
        out = tmp / "2026-01-01_X" / DB_REL
        rec = fetch(url, out, params={"db": "pubmed", "id": "1"}, mode="fixture", fixtures=tmp / "fx.json")
        state = verify_ledger(out)
        assert rec["ok"] and rec["record_count"] == 1 and not state["errors"] and state["mode"] == "fixture", state
        assert literature_records(state["receipts"][0], Path(rec["path"]).read_bytes()) == {"1": {"title": "T", "doi": ""}}
        assert fetch(url, out, params={"db": "pubmed", "id": "1"}, mode="replay")["replayed"]
        derive(out, "papers.csv", [1], {"query_id": "query:id", "pmid": "@key", "title": "title"}, "result.*")
        assert (out / "papers.csv").read_text() == "query_id,pmid,title\n1,1,T\n"  # universal newlines
        assert list(derived_tables(out, state["receipts"])[0]) == ["papers.csv"]
        (out / "papers.csv").write_text("query_id,pmid,title\n1,1,Other\n")
        assert derived_tables(out, state["receipts"]) == ({}, ["papers.csv: the table differs from its receipted responses"])
        path = out / LEDGER / "rec_000001.json"
        path.write_text(path.read_text().replace('"http_status": 200', '"http_status": 201'))
        assert verify_ledger(out)["errors"] and (out / LEDGER / TAMPER_MARKER).is_file()
    print("db_proxy self-test passed")
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("command", nargs="?", choices=["verify", "derive"])
    ap.add_argument("--run-dir")
    ap.add_argument("--table", help="derive: CSV to write, relative to 04_results/db_queries/")
    ap.add_argument("--receipts", help="derive: comma-separated receipt numbers (receipt_seq in query_log.json)")
    ap.add_argument("--records", default="", help="derive: path of the records in each response, e.g. result.*")
    ap.add_argument("--column", action="append", default=[], metavar="NAME=SELECTOR",
                    help="derive: field path in the record, $path from the root, @key, @rank, @ (the record itself), "
                         "mapped:<path>, or for query_* columns query:<parameter>, receipt:database, receipt:date_utc")
    ap.add_argument("--self-test", action="store_true")
    a = ap.parse_args(argv)
    if a.self_test:
        return self_test()
    if not a.command or not a.run_dir:
        ap.error("use: verify --run-dir <run>, derive --run-dir <run> ..., or --self-test")
    if a.command == "derive":
        if not a.table or not a.receipts or not a.column or not all("=" in c for c in a.column):
            ap.error("derive needs --table, --receipts and at least one --column NAME=SELECTOR")
        try:
            spec = derive(Path(a.run_dir) / DB_REL, a.table, [int(n) for n in a.receipts.split(",")],
                          dict(c.split("=", 1) for c in a.column), a.records)
        except (OSError, ValueError, csv.Error) as exc:
            print(f"REFUSED: {exc}", file=sys.stderr)
            return 2
        print(f"derived {a.table} from {len(spec['receipts'])} receipts, sha256 {spec['table_sha256']}")
        return 0
    state = verify_ledger(Path(a.run_dir) / DB_REL)
    state["errors"] += derived_tables(Path(a.run_dir) / DB_REL, state["receipts"])[1]
    for error in state["errors"][:8]:
        print(f"FAIL {error}")
    if not state["present"]:
        print("no receipt ledger")
        return 1
    print(f"ledger {'FAIL' if state['errors'] else 'PASS'}: mode {state['mode']}, {len(state['receipts'])} receipts")
    return 1 if state["errors"] else 0


if __name__ == "__main__":
    sys.exit(main())
