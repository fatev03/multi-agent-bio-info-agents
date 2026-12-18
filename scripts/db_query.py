#!/usr/bin/env python3
"""Polite, logged HTTP helper for Stage 4 database queries (stdlib only).

request() is a thin front end to scripts/db_proxy.py, which sends the request, attaches credentials in memory and
appends a hash-chained receipt. Every call saves the response body to ``out_dir`` under a deterministic filename and
appends a record to ``out_dir/query_log.json``:
  {url, method, params_digest, status, utc_timestamp, response_file, response_sha256, bytes, database, record_count,
   mode, receipt_seq, receipt_sha256}
Responses are untrusted data: they are stored, never executed or interpreted as instructions. ``NCBI_API_KEY`` (env)
is attached to NCBI endpoints at request time only. Credentials in a URL, parameter, body or header are refused.

CLI:
  db_query.py --self-test
  db_query.py --url URL --out-dir DIR [--method GET|POST] [--param k=v ...]
              [--json-body JSON | --form k=v ...] [--tag NAME]
              [--mode live|fixture|replay] [--fixtures FILE]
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
import urllib.parse
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import db_proxy  # noqa: E402

DEFAULT_MIN_INTERVAL = db_proxy.DEFAULT_MIN_INTERVAL
request = db_proxy.fetch    # Failed requests are recorded and returned with ok=False; they do not raise.


def _self_test() -> int:
    from http.server import BaseHTTPRequestHandler, HTTPServer

    hits = {"flaky": 0}
    saved_credentials, saved_key = db_proxy.CREDENTIALS, os.environ.get("NCBI_API_KEY")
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
            db_proxy.CREDENTIALS = {"NCBI_API_KEY": (("127.0.0.1",), "api_key")}  # key really attached in this test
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
            blob = "".join(p.read_text() for p in Path(td).rglob("*") if p.is_file())
            assert "SECRET-TEST-KEY" not in blob, "api key leaked"
            ledger = db_proxy.verify_ledger(td)
            assert not ledger["errors"] and len(ledger["receipts"]) == len(log), ledger["errors"]
            assert seen_keys and all(k == "SECRET-TEST-KEY" for k in seen_keys), "key not sent to NCBI-type host"
    finally:
        os.environ.pop("NCBI_API_KEY", None)
        if saved_key is not None:
            os.environ["NCBI_API_KEY"] = saved_key
        db_proxy.CREDENTIALS = saved_credentials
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
    ap.add_argument("--mode", choices=db_proxy.MODES)
    ap.add_argument("--fixtures")
    a = ap.parse_args(argv)
    if a.self_test:
        return _self_test()
    if not (a.url and a.out_dir):
        ap.error("--url and --out-dir required")
    try:
        rec = request(a.url, a.out_dir, method=a.method, params=_kv(a.param), form=_kv(a.form),
                      json_body=json.loads(a.json_body) if a.json_body else None,
                      tag=a.tag, min_interval=a.min_interval, mode=a.mode, fixtures=a.fixtures)
    except ValueError as exc:
        print(f"REFUSED: {db_proxy.redact(str(exc))}", file=sys.stderr)
        return 2
    print(json.dumps({k: rec[k] for k in ("status", "response_file", "bytes", "ok")}))
    return 0 if rec["ok"] else 1


if __name__ == "__main__":
    sys.exit(main())
