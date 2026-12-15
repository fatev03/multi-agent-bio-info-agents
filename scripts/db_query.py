#!/usr/bin/env python3
"""Polite, logged HTTP helper for Stage 4 database queries (stdlib only).

Every call saves the raw response body to ``out_dir`` under a deterministic
filename and appends a record to ``out_dir/query_log.json``:
  {url, method, params_digest, status, utc_timestamp, response_file,
   response_sha256, bytes}
Responses are untrusted data: they are stored, never executed or interpreted
as instructions. ``NCBI_API_KEY`` (env) is attached to NCBI endpoints at request
time only; it is never written to disk, logs, filenames or digests.

CLI:
  db_query.py --self-test
  db_query.py --url URL --out-dir DIR [--method GET|POST] [--param k=v ...]
              [--json-body JSON | --form k=v ...] [--tag NAME]
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import sys
import tempfile
import threading
import time
import urllib.error
import urllib.parse
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

USER_AGENT = "bioinfo-agent-stage4/1.0 (research pipeline; generic client)"
_LAST_CALL: dict[str, float] = {}
DEFAULT_MIN_INTERVAL = 0.4  # seconds between calls to the same host
NCBI_HOSTS = ("ncbi.nlm.nih.gov", "eutils.ncbi.nlm.nih.gov")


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


def _utc_now() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def _canon(obj) -> str:
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), default=str)


def _digest(method: str, url: str, params, body, form) -> str:
    payload = _canon({"m": method, "u": url, "p": params, "j": body, "f": form})
    return hashlib.sha256(payload.encode()).hexdigest()


def _append_log(out_dir: Path, rec: dict) -> None:
    log = out_dir / "query_log.json"
    entries = []
    if log.exists():
        try:
            entries = json.loads(log.read_text())
        except json.JSONDecodeError:
            entries = []
    entries.append(rec)
    tmp = log.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(entries, indent=2))
    os.replace(tmp, log)


def _ext_for(content_type: str, body: bytes) -> str:
    ct = (content_type or "").lower()
    if "json" in ct or body[:1] in (b"{", b"["):
        return "json"
    if "xml" in ct:
        return "xml"
    if "tab-separated" in ct or "tsv" in ct:
        return "tsv"
    return "txt"


def request(url: str, out_dir, *, method: str = "GET", params: dict | None = None,
            json_body=None, form: dict | None = None, text_body: str | None = None, tag: str = "q",
            min_interval: float = DEFAULT_MIN_INTERVAL, retries: int = 4,
            backoff: float = 1.5, timeout: float = 120.0, headers: dict | None = None,
            opener=None) -> dict:
    """Perform one logged request. Returns the log record (plus 'ok' and 'path').

    Failures after all retries are logged with status=None/HTTP code and ok=False;
    they do not raise, so callers can record "database context unavailable".
    """
    method = method.upper()
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    host = urllib.parse.urlparse(url).netloc.lower()
    digest = _digest(method, url, params, json_body,
                     form if text_body is None else {"text_sha256": hashlib.sha256(text_body.encode()).hexdigest()})
    safe_tag = "".join(c if c.isalnum() or c in "-_" else "_" for c in tag)

    send_params = dict(params or {})
    hostname = (urllib.parse.urlparse(url).hostname or "").lower()
    if any(hostname == h or hostname.endswith("." + h) for h in NCBI_HOSTS) and os.environ.get("NCBI_API_KEY"):
        send_params["api_key"] = os.environ["NCBI_API_KEY"]  # in-memory only
    full_url = url
    if send_params:
        full_url += ("&" if "?" in url else "?") + urllib.parse.urlencode(send_params)

    data = None
    hdrs = {"User-Agent": USER_AGENT, "Accept": "application/json, */*;q=0.5"}
    if json_body is not None:
        data = json.dumps(json_body).encode()
        hdrs["Content-Type"] = "application/json"
    elif text_body is not None:
        data = text_body.encode()
        hdrs["Content-Type"] = "text/plain"
    elif form is not None:
        data = urllib.parse.urlencode(form).encode()
        hdrs["Content-Type"] = "application/x-www-form-urlencoded"
    if method == "POST" and data is None:
        data = b""
    hdrs.update(headers or {})
    ctx = _ssl_context()
    open_fn = opener.open if opener is not None else (lambda r, timeout=None: urllib.request.urlopen(r, timeout=timeout, context=ctx))

    status, body, ctype, err = None, b"", "", None
    for attempt in range(retries + 1):
        wait = min_interval - (time.monotonic() - _LAST_CALL.get(host, 0.0))
        if wait > 0:
            time.sleep(wait)
        _LAST_CALL[host] = time.monotonic()
        req = urllib.request.Request(full_url, data=data, headers=hdrs, method=method)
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
            if e.code not in (429, 500, 502, 503, 504):
                break
            ra = e.headers.get("Retry-After") if e.headers else None
            delay = float(ra) if ra and ra.isdigit() else backoff ** (attempt + 1)
        except (urllib.error.URLError, TimeoutError, ConnectionError, OSError) as e:
            status, err = None, f"{type(e).__name__}: {e}"
            if "CERTIFICATE_VERIFY_FAILED" in str(e):
                break  # deterministic TLS failure; do not retry
            delay = backoff ** (attempt + 1)
        if attempt < retries:
            time.sleep(delay)

    ok = err is None and status is not None and 200 <= status < 300
    ext = _ext_for(ctype, body)
    fname = f"{safe_tag}_{digest[:12]}{'' if ok else '_FAILED'}.{ext}"
    (out_dir / fname).write_bytes(body)
    rec = {
        "url": url,
        "method": method,
        "params_digest": digest,
        "params_keys": sorted(list((params or {}).keys())
                              + list((form or {}).keys())
                              + (list(json_body.keys()) if isinstance(json_body, dict) else [])),
        "status": status,
        "utc_timestamp": _utc_now(),
        "response_file": fname,
        "response_sha256": hashlib.sha256(body).hexdigest(),
        "bytes": len(body),
    }
    if err:
        rec["error"] = err
    _append_log(out_dir, rec)
    rec = dict(rec, ok=ok, path=str(out_dir / fname))
    return rec


def _self_test() -> int:
    from http.server import BaseHTTPRequestHandler, HTTPServer

    hits = {"flaky": 0}
    seen_keys = []

    class H(BaseHTTPRequestHandler):
        def log_message(self, *a):  # silence
            pass

        def _send(self, code, payload, extra=None):
            b = json.dumps(payload).encode()
            self.send_response(code)
            self.send_header("Content-Type", "application/json")
            for k, v in (extra or {}).items():
                self.send_header(k, v)
            self.end_headers()
            self.wfile.write(b)

        def do_GET(self):
            q = urllib.parse.parse_qs(urllib.parse.urlparse(self.path).query)
            seen_keys.extend(q.pop("api_key", []))  # recorded server-side, never echoed back
            if self.path.startswith("/flaky"):
                hits["flaky"] += 1
                if hits["flaky"] < 2:
                    return self._send(503, {"e": "busy"}, {"Retry-After": "0"})
            if self.path.startswith("/missing"):
                return self._send(404, {"e": "nf"})
            self._send(200, {"path": urllib.parse.urlparse(self.path).path, "q": q})

        def do_POST(self):
            n = int(self.headers.get("Content-Length", 0))
            body = self.rfile.read(n)
            self._send(200, {"ct": self.headers.get("Content-Type"), "echo": body.decode()})

    srv = HTTPServer(("127.0.0.1", 0), H)
    port = srv.server_address[1]
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    base = f"http://127.0.0.1:{port}"
    try:
        with tempfile.TemporaryDirectory() as td:
            os.environ["NCBI_API_KEY"] = "SECRET-TEST-KEY"
            global NCBI_HOSTS
            saved_hosts, NCBI_HOSTS = NCBI_HOSTS, tuple(NCBI_HOSTS) + ("127.0.0.1",)  # key really attached in this test
            r1 = request(base + "/a", td, params={"x": "1"}, tag="get", min_interval=0)
            r1b = request(base + "/a", td, params={"x": "1"}, tag="get", min_interval=0)
            assert r1["ok"] and r1["response_file"] == r1b["response_file"], "deterministic name"
            r2 = request(base + "/post", td, method="POST", json_body={"q": [1, 2]}, tag="pj", min_interval=0)
            assert r2["ok"] and json.loads(Path(r2["path"]).read_text())["ct"] == "application/json"
            r3t = request(base + "/post", td, method="POST", text_body="1\n2", tag="pt", min_interval=0)
            assert json.loads(Path(r3t["path"]).read_text())["ct"] == "text/plain"
            r3 = request(base + "/post", td, method="POST", form={"a": "b"}, tag="pf", min_interval=0)
            assert "a=b" in json.loads(Path(r3["path"]).read_text())["echo"]
            r4 = request(base + "/flaky", td, tag="fl", min_interval=0, backoff=1.0)
            assert r4["ok"] and hits["flaky"] == 2, "retry after 503"
            r5 = request(base + "/missing", td, tag="nf", min_interval=0)
            assert not r5["ok"] and r5["status"] == 404 and "_FAILED" in r5["response_file"]
            t0 = time.monotonic()
            request(base + "/i1", td, tag="i", min_interval=0.3)
            request(base + "/i2", td, tag="i", min_interval=0.3)
            assert time.monotonic() - t0 >= 0.25, "min interval"
            log = json.loads((Path(td) / "query_log.json").read_text())
            assert len(log) >= 8
            for e in log:
                for k in ("url", "method", "params_digest", "status", "utc_timestamp",
                          "response_file", "response_sha256", "bytes"):
                    assert k in e, k
                assert hashlib.sha256((Path(td) / e["response_file"]).read_bytes()).hexdigest() == e["response_sha256"]
            blob = "".join(p.read_text() for p in Path(td).iterdir())
            assert "SECRET-TEST-KEY" not in blob, "api key leaked"
            assert seen_keys and all(k == "SECRET-TEST-KEY" for k in seen_keys), "key not sent to NCBI-type host"
    finally:
        os.environ.pop("NCBI_API_KEY", None)
        NCBI_HOSTS = saved_hosts if "saved_hosts" in locals() else NCBI_HOSTS
        srv.shutdown()
        srv.server_close()
    print("db_query self-test passed")
    return 0


def _kv(items):
    out = {}
    for it in items or []:
        k, _, v = it.partition("=")
        out[k] = v
    return out or None


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
    ap.add_argument("--self-test", action="store_true")
    ap.add_argument("--url")
    ap.add_argument("--out-dir")
    ap.add_argument("--method", default="GET")
    ap.add_argument("--param", action="append")
    ap.add_argument("--form", action="append")
    ap.add_argument("--json-body")
    ap.add_argument("--tag", default="q")
    ap.add_argument("--min-interval", type=float, default=DEFAULT_MIN_INTERVAL)
    a = ap.parse_args(argv)
    if a.self_test:
        return _self_test()
    if not (a.url and a.out_dir):
        ap.error("--url and --out-dir required")
    rec = request(a.url, a.out_dir, method=a.method, params=_kv(a.param), form=_kv(a.form),
                  json_body=json.loads(a.json_body) if a.json_body else None,
                  tag=a.tag, min_interval=a.min_interval)
    print(json.dumps({k: rec[k] for k in ("status", "response_file", "bytes", "ok")}))
    return 0 if rec["ok"] else 1


if __name__ == "__main__":
    sys.exit(main())
