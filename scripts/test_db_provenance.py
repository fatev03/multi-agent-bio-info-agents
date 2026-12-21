#!/usr/bin/env python3
"""Offline regressions for database provenance, credential isolation and design-aware claim integrity.

No test opens a network connection: sockets are disabled for the whole module, "live" answers come from a patched
transport (db_proxy._open_live) and everything else from fixture files. Every value is synthetic.

    python3 -W error -B scripts/test_db_provenance.py [Ledger] [Credentials] [Claims] [Design] [Release] [Blockers] [Selectors]
"""
from __future__ import annotations

import concurrent.futures
import io
import json
import os
import shutil
import socket
import subprocess
import sys
import tempfile
import time
import unittest
import urllib.error
from pathlib import Path
from unittest import mock

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import audit_claims as ac  # noqa: E402
import count_claims  # noqa: E402
import data_forensics as df  # noqa: E402
import db_proxy as dp  # noqa: E402
import gate_verify as gv  # noqa: E402
import visual_gate as vg  # noqa: E402

KEY = "s3cr3t/ncbi+key=1234567890"
ESUMMARY = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi"
EPMC = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"
OBSERVATIONAL = {"schema": "study_design/1", "design_class": "observational",
                 "rationale": "Tissue states were sampled as found, nothing was assigned."}
INTERVENTION = {"schema": "study_design/1", "design_class": "interventional", "assignment": "randomized",
                "control": "vehicle", "rationale": "Animals were randomised to prolactin or vehicle.",
                "interventions": [{"name": "Prolactin", "aliases": ["PRL"], "condition_level": "lactating"}]}


def no_network(*_args, **_kwargs):
    raise AssertionError("a test tried to open a network connection")


def setUpModule():
    for name in ("connect", "connect_ex"):
        patcher = mock.patch.object(socket.socket, name, no_network)
        patcher.start()
        unittest.addModuleCleanup(patcher.stop)
    patcher = mock.patch.dict(os.environ)
    patcher.start()
    unittest.addModuleCleanup(patcher.stop)
    for name in [n for n in os.environ if dp.SECRET_NAME.fullmatch(n) or n.startswith("DB_PROXY_")]:
        del os.environ[name]
    anchors = tempfile.TemporaryDirectory(prefix="dbprov_anchors_")     # numeric commitments never reach ~/.local/state
    unittest.addModuleCleanup(anchors.cleanup)
    os.environ["BIOINFO_ANCHORS"] = str(Path(anchors.name).resolve() / "commitments")


class Answer(io.BytesIO):
    """What urlopen returns."""
    status = 200

    def __init__(self, body, ctype="application/json"):
        super().__init__(body if isinstance(body, bytes) else json.dumps(body).encode())
        self.headers = {"Content-Type": ctype}


def live(body, seen=None):
    """Patch the live transport so every request gets this body (or the result of calling it)."""
    def send(req, timeout=None):
        if seen is not None:
            seen.append(req)
        answer = body(req) if callable(body) else body
        if isinstance(answer, Exception):
            raise answer
        return Answer(answer)
    return mock.patch.object(dp, "_open_live", send)


def summary(pmid="12345678", title="Mammary biology", **extra):
    return {"result": {"uids": [pmid], pmid: {"uid": pmid, "title": title, **extra}}}


def get(out, pmid="12345678", url=ESUMMARY, body=None, db="pubmed", **kw):
    with live(summary(pmid) if body is None else body):
        return dp.fetch(url, out, params={"db": db, "id": pmid}, tag="pubmed", min_interval=0, retries=0, **kw)


def live_fetch(run, tag, url, params, body):
    with live(body):
        return dp.fetch(url, run / dp.DB_REL, params=params, tag=tag, min_interval=0, retries=0)


def live_lookups(run):
    """Give this run its own live ledger: receipt 1 is the cited paper, then the lookups behind id_map.csv and hits.csv."""
    shutil.rmtree(run / dp.DB_REL)
    get(run / dp.DB_REL)
    ac.build_lookups(run, live_fetch)


def audited(run, fixture=False):
    """Audit the claims, then sign their database selectors as an independent reviewer would."""
    result = ac.run_audit(run, fixture=fixture)[1]
    ac.attest_selectors(run, vg.canonical_sha256(ac.reviewed_subject(run, fixture)), "codex", fixture=fixture)
    return result


def edit_json(path: Path, **changes):
    path.write_text(json.dumps({**json.loads(path.read_text()), **changes}))


class Base(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory(prefix="dbprov_")
        self.addCleanup(tmp.cleanup)
        self.tmp = Path(tmp.name).resolve()
        self.run_dir = self.tmp / "runs" / "2026-01-01_DEMO"
        self.out = self.run_dir / dp.DB_REL
        self.ledger = self.out / dp.LEDGER

    def copy(self, tag):
        dest = self.tmp / tag / "runs" / self.run_dir.name
        shutil.copytree(self.run_dir, dest, symlinks=True)
        return dest


class Ledger(Base):
    def three(self):
        for pmid in ("1", "2", "3"):
            get(self.out, pmid)

    def test_receipt_fields(self):
        rec = get(self.out)
        state = dp.verify_ledger(self.run_dir / dp.DB_REL)
        self.assertEqual(state["errors"], [])
        r = state["receipts"][0]
        self.assertEqual((r["mode"], r["http_status"], r["record_count"], r["query"]["database"]),
                         ("live", 200, 1, "NCBI E-utilities:pubmed"))
        self.assertEqual(r["query"]["params"], [["db", "pubmed"], ["id", "12345678"]])
        self.assertEqual(r["response_sha256"], vg.sha256_file(Path(rec["path"])))
        self.assertTrue(vg.parse_utc(r["recorded_utc"]))
        log = json.loads((self.out / "query_log.json").read_text())
        self.assertEqual(log[0]["receipt_sha256"], r["receipt_sha256"])

    def test_tampering_is_permanent(self):
        self.three()

        def forge(folder):
            """Edit a receipt and recompute its own hash: the chain still breaks."""
            path = folder / "rec_000002.json"
            body = {k: v for k, v in json.loads(path.read_text()).items() if k != "receipt_sha256"}
            path.write_text(json.dumps(dp._seal({**body, "http_status": 201})))

        def relink(folder):
            target = folder.parent / "moved.json"
            (folder / "rec_000002.json").rename(target)
            (folder / "rec_000002.json").symlink_to(target)

        attacks = {"edited": lambda f: edit_json(f / "rec_000002.json", record_count=99), "rehashed": forge,
                   "missing_middle": lambda f: (f / "rec_000002.json").unlink(),
                   "missing_last": lambda f: (f / "rec_000003.json").unlink(),
                   "missing_head": lambda f: (f / dp.HEAD_NAME).unlink(),
                   "edited_head": lambda f: edit_json(f / dp.HEAD_NAME, count=3),
                   "added": lambda f: shutil.copy(f / "rec_000003.json", f / "rec_000004.json"),
                   "malformed": lambda f: (f / "rec_000001.json").write_text("{"),
                   "symlinked_receipt": relink}
        for name, attack in attacks.items():
            with self.subTest(name):
                folder = self.copy(name) / dp.DB_REL / dp.LEDGER
                before = {p.name: p.read_bytes() for p in folder.iterdir()}
                attack(folder)
                state = dp.verify_ledger(folder.parent)
                self.assertTrue(state["errors"])
                self.assertEqual(state["receipts"], [])
                self.assertTrue((folder / dp.TAMPER_MARKER).is_file())
                for p in folder.iterdir():              # restoring the bytes does not reopen the ledger
                    if p.name != dp.TAMPER_MARKER:
                        p.unlink()
                for n, data in before.items():
                    (folder / n).write_bytes(data)
                self.assertTrue(dp.verify_ledger(folder.parent)["errors"])
                with self.assertRaisesRegex(dp.LedgerError, "closed"):
                    get(folder.parent, "9")

    def test_symlinks_and_changed_responses(self):
        rec = get(self.out)
        run = self.copy("response_symlink")
        path = run / dp.DB_REL / rec["response_file"]
        path.rename(run / "elsewhere.json")
        path.symlink_to(run / "elsewhere.json")
        self.assertIn("symlink", dp.verify_ledger(run / dp.DB_REL)["errors"][0])
        run = self.copy("ledger_symlink")
        (run / dp.DB_REL / dp.LEDGER).rename(run / "ledger")
        (run / dp.DB_REL / dp.LEDGER).symlink_to(run / "ledger")
        self.assertIn("symlink", dp.verify_ledger(run / dp.DB_REL)["errors"][0])
        with self.assertRaisesRegex(ValueError, "symlink"):
            get(run / dp.DB_REL, "2")
        for change, needle in ((lambda p: p.write_text("{}"), "changed"), (lambda p: p.unlink(), "missing")):
            run = self.copy(needle)
            change(run / dp.DB_REL / rec["response_file"])
            self.assertIn(needle, dp.verify_ledger(run / dp.DB_REL)["errors"][0])
        self.assertEqual(dp.verify_ledger(self.out)["errors"], [])

    def test_ledger_is_bound_to_its_run(self):
        get(self.out)
        other = self.run_dir.parent / "2026-01-02_OTHER"
        shutil.copytree(self.run_dir, other)
        self.assertIn("belongs to run", dp.verify_ledger(other / dp.DB_REL)["errors"][0])

    def test_changed_answer_keeps_both_files(self):
        a, b, c = get(self.out), get(self.out, body=summary(title="Renamed")), get(self.out)
        self.assertNotEqual(a["response_file"], b["response_file"])
        self.assertEqual(a["response_file"], c["response_file"])
        self.assertEqual(dp.verify_ledger(self.out)["errors"], [])

    def test_failures_are_receipted(self):
        gone = urllib.error.HTTPError(ESUMMARY, 404, "nf", {}, io.BytesIO(b'{"e": 1}'))
        self.assertFalse(get(self.out, body=lambda _r: gone)["ok"])
        self.assertIsNone(get(self.out, "2", body=lambda _r: urllib.error.URLError("down"))["status"])
        receipts = dp.verify_ledger(self.out)["receipts"]
        self.assertEqual([(r["ok"], r["http_status"], r["record_count"]) for r in receipts],
                         [(False, 404, 0), (False, None, 0)])

    def test_corrupt_log_stops_the_request(self):
        get(self.out)
        (self.out / "query_log.json").write_text("[{")
        with self.assertRaises(ValueError):
            get(self.out, "2", body=lambda _r: self.fail("a request was sent"))

    def test_database_subfolders_share_one_ledger(self):
        get(self.out / "raw/europepmc")
        get(self.out / "raw/string", "2")
        state = dp.verify_ledger(self.out)
        self.assertEqual((state["errors"], len(state["receipts"])), ([], 2))
        self.assertFalse((self.out / "raw/string" / dp.LEDGER).exists())

    def test_parallel_appends(self):
        with live(summary()), concurrent.futures.ThreadPoolExecutor(8) as pool:
            list(pool.map(lambda i: dp.fetch(ESUMMARY, self.out, params={"id": i}, min_interval=0), range(16)))
        state = dp.verify_ledger(self.out)
        self.assertEqual((state["errors"], len(state["receipts"])), ([], 16))
        self.assertEqual(len(json.loads((self.out / "query_log.json").read_text())), 16)

    def fixtures(self):
        path = self.tmp / "fixtures.json"
        path.write_text(json.dumps({"schema": dp.FIXTURE_SCHEMA, "recorded_utc": "2026-01-01T00:00:00+00:00", "responses": [
            {"url": ESUMMARY, "params": {"db": "pubmed", "id": "1"}, "body": summary("1")},
            {"url": "https://string-db.org/api/tsv/network", "method": "POST", "form": {"species": "10090"},
             "content_type": "text/tab-separated-values", "body": "a\tb\n1\t2\n"}]}))
        return path

    def test_fixture_mode_is_deterministic(self):
        trees = []
        for tag in ("a", "b"):
            out = self.tmp / tag / self.run_dir.name / dp.DB_REL
            kw = {"mode": "fixture", "fixtures": self.fixtures()}
            dp.fetch(ESUMMARY + "?id=1", out, params={"db": "pubmed"}, **kw)        # parameter placement is irrelevant
            dp.fetch("https://string-db.org/api/tsv/network", out, method="post", form={"species": 10090}, **kw)
            with self.assertRaisesRegex(ValueError, "no fixture response"):
                dp.fetch(ESUMMARY, out, params={"db": "pubmed", "id": "2"}, **kw)
            self.assertEqual(dp.verify_ledger(out)["mode"], "fixture")
            trees.append({p.relative_to(out).as_posix(): p.read_bytes() for p in out.rglob("*") if p.is_file()})
        self.assertEqual(*trees)

    def test_modes_never_mix(self):
        get(self.out)
        with self.assertRaisesRegex(dp.LedgerError, "live receipts"):
            dp.fetch(ESUMMARY, self.out, params={"db": "pubmed", "id": "1"}, mode="fixture", fixtures=self.fixtures())
        opener = mock.Mock(open=lambda req, timeout=None: Answer({}))
        with self.assertRaisesRegex(ValueError, "injected opener"):
            dp.fetch(ESUMMARY, self.tmp / "x", opener=opener, mode="live")
        self.assertEqual(dp.fetch(ESUMMARY, self.tmp / "x", opener=opener)["mode"], "fixture")
        with mock.patch.dict(os.environ, DB_PROXY_MODE="fixture"), self.assertRaisesRegex(ValueError, "needs a fixture"):
            dp.fetch(ESUMMARY, self.tmp / "y")

    def test_replay(self):
        first = get(self.out)
        with live(lambda _r: self.fail("replay used the transport")):
            again = dp.fetch(ESUMMARY, self.out, params={"id": "12345678", "db": "pubmed"}, mode="replay")
            with self.assertRaisesRegex(ValueError, "no receipted response"):
                dp.fetch(ESUMMARY, self.out, params={"db": "pubmed", "id": "2"}, mode="replay")
        self.assertEqual(again["response_sha256"], first["response_sha256"])
        self.assertEqual(len(dp.verify_ledger(self.out)["receipts"]), 1)
        (self.out / first["response_file"]).write_text("{}")
        with self.assertRaisesRegex(dp.LedgerError, "changed"):
            dp.fetch(ESUMMARY, self.out, params={"db": "pubmed", "id": "12345678"}, mode="replay")

    def test_record_counts(self):
        for body, want in ((b"[1, 2]", 2), (b"", 0), (b'{"esearchresult": {"idlist": ["1", "2", "3"]}}', 3),
                           (b'{"result": {"uids": ["1", "2"], "1": {"uid": "1"}, "2": {"error": "x"}}}', 1),
                           (b'{"resultList": {"result": [{}, {}]}}', 2), (b'{"a": 1}', 1), (b"a\nb\n\n", 2),
                           (b"<S><PubmedArticle/><PubmedArticle/></S>", 2), (b"<p>not xml", None), (b"{bad", None),
                           (b'<!DOCTYPE x [<!ENTITY a "b">]><x>&a;</x>', None)):
            self.assertEqual(dp.count_records(body), want, body)
        self.assertEqual(dp.count_records(b"[1]", ok=False), 0)


class Credentials(Base):
    def setUp(self):
        super().setUp()
        patcher = mock.patch.dict(os.environ, NCBI_API_KEY=KEY)
        patcher.start()
        self.addCleanup(patcher.stop)

    def blob(self):
        return b"".join(p.read_bytes() for p in self.run_dir.rglob("*") if p.is_file())

    def assert_clean(self):
        blob = self.blob()
        for value in (KEY, "s3cr3t", dp.urllib.parse.quote(KEY, safe=""), dp.base64.b64encode(KEY.encode()).decode()):
            self.assertNotIn(value.encode(), blob)

    def test_key_is_sent_but_never_stored(self):
        seen = []
        with live(lambda req: {"echo": req.full_url, "key": KEY}, seen):      # a server that echoes the request
            rec = dp.fetch(ESUMMARY, self.out, params={"db": "pubmed", "id": "1"}, min_interval=0)
        self.assertIn(dp.urllib.parse.quote_plus(KEY), seen[0].full_url)
        self.assert_clean()
        self.assertNotIn("s3cr3t", json.dumps(rec))
        receipt = dp.verify_ledger(self.out)["receipts"][0]
        self.assertEqual((receipt["credentials_used"], receipt["response_redacted"]), (["NCBI_API_KEY"], True))

    def test_transport_errors_are_redacted(self):
        with live(lambda req: urllib.error.URLError(f"cannot reach {req.full_url}")):
            rec = dp.fetch(ESUMMARY, self.out, min_interval=0, retries=0)
        self.assertIn(dp.REDACTED, rec["error"])
        self.assert_clean()

    def test_key_goes_only_to_its_host_over_tls(self):
        for url in (EPMC, "http://eutils.ncbi.nlm.nih.gov/x", "https://eutils.ncbi.nlm.nih.gov.evil.example/x"):
            seen = []
            with live({}, seen):
                dp.fetch(url, self.out, min_interval=0)
            self.assertNotIn("api_key", seen[0].full_url)

    def test_caller_credentials_are_refused(self):
        cases = [(ESUMMARY + "?api_key=abc", {}), ("https://user:pw@eutils.ncbi.nlm.nih.gov/x", {}),
                 (ESUMMARY, {"params": {"api_key": "abc"}}), (ESUMMARY, {"headers": {"Authorization": "Bearer abc"}}),
                 (ESUMMARY, {"method": "POST", "form": {"password": "abc"}}), (ESUMMARY, {"params": {"term": KEY}}),
                 (ESUMMARY, {"method": "POST", "json_body": {"auth": {"access_token": "abc"}}}),
                 (ESUMMARY, {"method": "POST", "text_body": f"x {KEY}"})]
        with live(lambda _r: self.fail("a request was sent")):
            for url, kw in cases:
                with self.subTest(url=url, kw=list(kw)), self.assertRaisesRegex(ValueError, "refused") as caught:
                    dp.fetch(url, self.out, **kw)
                self.assertNotIn(KEY, str(caught.exception))
        self.assertFalse(self.run_dir.exists())

    def test_masked_parameters_do_not_collide(self):
        a, b = (dp.canonical_query("GET", EPMC, {"email": v}) for v in ("me@x.org", "you@x.org"))
        self.assertNotIn("me@x.org", json.dumps(a))
        self.assertNotEqual(dp.canonical_sha256(a), dp.canonical_sha256(b))

    def test_cli(self):
        fixtures = Ledger.fixtures(self)
        base = [sys.executable, "-W", "error", "-B", str(ROOT / "scripts/db_query.py"), "--url", ESUMMARY, "--out-dir",
                str(self.out), "--mode", "fixture", "--fixtures", str(fixtures), "--param", "db=pubmed", "--param"]
        ok = subprocess.run([*base, "id=1"], capture_output=True, text=True)
        self.assertEqual(ok.returncode, 0, ok.stderr)
        bad = subprocess.run([*base, "api_key=abcdef99"], capture_output=True, text=True)
        self.assertEqual(bad.returncode, 2, bad.stderr)
        self.assertNotIn("abcdef99", bad.stdout + bad.stderr)
        self.assert_clean()

    def test_child_processes_do_not_inherit_the_key(self):
        self.assertNotIn("NCBI_API_KEY", dp.scrubbed_env())
        with self.assertRaises(ValueError):
            dp.secret("HOME")
        with mock.patch.dict(os.environ, NCBI_API_KEY="short"), self.assertRaisesRegex(ValueError, "shorter"):
            dp.secret("NCBI_API_KEY")


# ------------------------------------------------------------------------------------------------ claims
def clone_run(src: Path, dst: Path) -> None:
    """Copy a run together with its Data Forensics commitments, which are keyed by the run's own path."""
    shutil.copytree(src, dst)
    shutil.copytree(df.anchor(src), df.anchor(dst), dirs_exist_ok=True)


def approve(run: Path, design: dict | None = None, fixture=False) -> dict:
    """A Gate A approval that genuinely verifies, over the synthetic run's real files."""
    (run / "01_download/counts.csv").write_text("feature_id,S0\n100,1\n")
    (run / "02_qc_and_prep").mkdir(exist_ok=True)
    (run / "02_qc_and_prep/qc_thresholds.json").write_text('{"min_count": 10}\n')
    vg.tier_a_report(run, "01_download/design_gate.json", "design",
                     {"counts": "01_download/counts.csv", "metadata": "01_download/samples.csv"}, contrast_estimable=True,
                     residual_df=3, numerator="lactating", denominator="pregnant")
    vg.tier_a_report(run, "02_qc_and_prep/threshold_gate.json", "thresholds",
                     {"thresholds": "02_qc_and_prep/qc_thresholds.json"})
    (run / "05_review/stage2_proposal.md").write_text("# Proposal\n")
    table = run / ac.REL["de"]                              # features_tested must equal the rows of the primary table
    summary = json.loads((run / ac.REL["summary"]).read_text())
    if "biological_units_per_condition" not in summary:     # first approval only: a later one must not unlock the numbers
        summary["biological_units_per_condition"] = {"lactating": 2, "pregnant": 2, "virgin": 2}
        (run / ac.REL["summary"]).write_text(json.dumps(summary))
        have = len(table.read_text().splitlines()) - 1
        with table.open("a") as fh:
            fh.writelines(f"F{i:05d},10,0.0,0.3,0.0,0.9,0.95\n" for i in range(summary["features_tested"] - have))
    rels = ["01_download/design_gate.json", "01_download/samples.csv", "04_results/differential_expression.csv"]
    if design is not None:
        (run / ac.REL["study"]).write_text(json.dumps(design))
        rels.append(ac.REL["study"])
    files = [{"path": f"run/{r}", "sha256": vg.sha256_file(run / r), "bytes": 1, "copied": True} for r in rels]
    from test_numeric_support import freeze_numeric        # the Data Forensics record every live gate now binds
    plan = run / "execution_plan.json"                      # a mock review of a live run keeps the run's own numeric mode
    recorded = json.loads(plan.read_text()).get("fixture", fixture) if plan.exists() else fixture
    numeric = freeze_numeric(run, files, recorded is True)
    vg.write_json(run / "05_review/evidence_manifest_stage2_r1.json", {"files": files})
    gate = {"numeric_integrity": numeric, "stage": "stage2", "round": 1, "fixture": fixture, "gate_status": "TEST_PASS" if fixture else "PASS",
            "bundle_sha256": vg.canonical_sha256(files),
            "reviewers": {n: {"adapter": "mock" if fixture else "codex", "effective_status": "PASS"}
                          for n in ("gemini", "codex")}}
    vg.write_json(run / "05_review/critic_gate_stage2_r1.json", gate)
    return gate


class ClaimBase(Base):
    @classmethod
    def setUpClass(cls):
        tmp = tempfile.TemporaryDirectory(prefix="dbprov_base_")
        cls.addClassCleanup(tmp.cleanup)
        cls.template = Path(tmp.name).resolve() / "runs" / "2026-01-01_DEMO"
        ac.build_synthetic(cls.template)                # receipts come from fixtures
        cls.live_template = cls.template.parent.parent / "live" / cls.template.name
        shutil.copytree(cls.template, cls.live_template)
        live_lookups(cls.live_template)
        for run in (cls.template, cls.live_template):
            approve(run, fixture=run is cls.template)

    def setUp(self):
        super().setUp()
        clone_run(self.live_template, self.run_dir)

    def fails(self, run=None, fixture=False):
        return {(r["check"], r["claim_id"]) for r in ac.compute_audit(run or self.run_dir, fixture)[0].fails()}

    def checks(self, **kw):
        return {check for check, _ in self.fails(**kw)}

    def bib(self, text):
        path = self.run_dir / ac.REL["bib"]
        path.write_text(path.read_text() + text)

    def claim(self, cid="C1", **changes):
        ac._mutate_claims(self.run_dir, cid, **changes)


class Claims(ClaimBase):
    def test_clean_live_run_passes(self):
        self.assertEqual(self.fails(), set())

    def test_fixture_receipts_only_support_fixture_runs(self):
        run = self.tmp / "fx" / self.run_dir.name
        clone_run(self.template, run)
        self.assertEqual(self.fails(run=run, fixture=True), set())
        self.assertLessEqual({"db_receipt_mode", "bib_pmid_traceable", "citation_traceable", "db_lookup_receipted"},
                             self.checks(run=run))

    def test_fixture_plan_cannot_be_audited_as_live(self):
        (self.run_dir / "execution_plan.json").write_text('{"fixture": true}')
        self.assertIn("run_mode", self.checks())

    def test_fabricated_pmid(self):
        self.bib("@article{ghost,\n title={Invented},\n year={2020},\n pmid={99999999}\n}\n")
        self.claim(citation_keys="ghost")
        self.assertLessEqual({("bib_pmid_traceable", ""), ("citation_traceable", "C1")}, self.fails())

    def test_pmid_echoes_are_not_evidence(self):
        """The digits 99999999 reach saved responses in many ways that do not show the paper exists."""
        self.bib("@article{ghost,\n title={Invented},\n year={2020},\n pmid={99999999}\n}\n")
        db = self.run_dir / dp.DB_REL
        pm = "99999999"
        get(db, pm, body={"result": {"uids": [pm], pm: {"uid": pm, "error": "cannot get document summary"}}})
        get(db, pm, db="gds", body=summary(pm, "Invented"))
        get(db, pm, url="https://echo.example.org/get", body=summary(pm, "Invented"))
        get(db, pm, url=ESUMMARY.replace("https", "http"), body=summary(pm, "Invented"))
        get(db, pm, url=ESUMMARY.replace("esummary", "esearch"), body={"esearchresult": {"idlist": [pm]}})
        (db / "notes.json").write_text(json.dumps(summary(pm, "Invented")))         # saved by hand, no receipt
        self.assertIn("bib_pmid_traceable", self.checks())
        get(db, pm, body=summary(pm, "Invented"))
        self.assertEqual(self.checks(), set())

    def test_other_literature_shapes(self):
        db = self.run_dir / dp.DB_REL
        self.bib("@article{epmc,\n title={A {Title} of <i>Csn2</i>.},\n year={2020},\n doi={10.1/ABC}, pmid={7}\n}\n"
                 "@article{pre,\n title={Preprint},\n year={2020},\n doi={https://doi.org/10.1/pre}\n}\n"
                 "@article{xml,\n title={XML paper},\n year={2020},\n pmid={8}\n}\n")
        self.assertIn("bib_pmid_traceable", self.checks())
        get(db, "q", url=EPMC, body={"resultList": {"result": [{"pmid": "7", "title": "A Title of Csn2", "doi": "10.1/abc"},
                                                               {"title": "Preprint", "doi": "10.1/PRE"}]}})
        get(db, "8", url=ESUMMARY.replace("esummary", "efetch"), body=b"<PubmedArticleSet><PubmedArticle><MedlineCitation><PMID>"
            b"8</PMID><Article><ArticleTitle>XML <i>paper</i></ArticleTitle></Article></MedlineCitation></PubmedArticle>"
            b"</PubmedArticleSet>")
        self.assertEqual(self.checks(), set())

    def test_bib_must_match_the_record(self):
        path = self.run_dir / ac.REL["bib"]
        path.write_text(path.read_text().replace("Mammary biology", "A different paper"))
        self.assertLessEqual({"bib_matches_record", "citation_traceable"}, self.checks())

    def test_paper_without_identifier(self):
        self.bib("@article{anon,\n title={No identifier},\n year={2020}\n}\n")
        self.assertIn("bib_pmid_traceable", self.checks())

    def test_inline_pmids(self):
        self.claim(caveats="n = 2 per group; see PMID: 55555555")
        self.assertIn(("inline_pmid_receipted", "C1"), self.fails())
        self.claim(caveats="n = 2 per group; see PMID 12345678")
        self.assertEqual(self.checks(), set())
        (self.run_dir / ac.REL["interp"]).write_text("As shown (https://pubmed.ncbi.nlm.nih.gov/55555555/).\n")
        self.assertIn("inline_pmid_receipted", self.checks())

    def test_unreceipted_or_truncated_lookups(self):
        log = self.run_dir / ac.REL["qlog"]
        entries = json.loads(log.read_text())
        log.write_text(json.dumps([*entries, {"url": "https://string-db.org/x", "status": 200}]))
        self.assertIn("db_lookup_receipted", self.checks())
        # Dropping the newest receipt and rebuilding the checkpoint still leaves its log entry without a receipt.
        log.write_text(json.dumps(entries))
        last = get(self.run_dir / dp.DB_REL, "2")["receipt_seq"]
        ledger = self.run_dir / dp.DB_REL / dp.LEDGER
        (ledger / f"rec_{last:06d}.json").unlink()
        edit_json(ledger / dp.HEAD_NAME, count=last,
                  head_sha256=json.loads((ledger / f"rec_{last - 1:06d}.json").read_text())["receipt_sha256"])
        self.assertEqual(dp.verify_ledger(ledger.parent)["errors"], [])
        self.assertIn("db_lookup_receipted", self.checks())

    def test_missing_or_tampered_ledger(self):
        shutil.rmtree(self.run_dir / dp.DB_REL / dp.LEDGER)
        self.assertLessEqual({"db_lookup_receipted", "bib_pmid_traceable", "db_source_receipted"}, self.checks())
        shutil.copytree(self.live_template / dp.DB_REL / dp.LEDGER, self.run_dir / dp.DB_REL / dp.LEDGER)
        self.assertEqual(self.checks(), set())
        edit_json(self.run_dir / dp.DB_REL / dp.LEDGER / "rec_000001.json", http_status=500)
        self.assertLessEqual({"db_receipt_ledger", "bib_pmid_traceable", "db_source_receipted"}, self.checks())

    def test_contradictory_direction(self):
        text = "Csn2 is {} (log2 fold change 8.59; n = 2)."
        for phrase, agrees in (("higher in lactating than pregnant samples", True), ("lower in lactating than pregnant", False),
                               ("lower in pregnant than lactating samples", True), ("higher in pregnant samples", None),
                               ("increased relative to pregnant samples", None), ("decreased", False), ("increased", True)):
            with self.subTest(phrase):
                self.claim(statement=text.format(phrase))
                rows = [r for r in ac.compute_audit(self.run_dir)[0].rows
                        if (r["claim_id"], r["check"]) == ("C1", "direction_consistent")]
                want = {True: {"PASS"}, False: {"FAIL"}, None: {"PASS", "WARN"}}[agrees]
                self.assertIn(rows[0]["status"], want)

    def test_non_bulk_tables_are_not_row_checked(self):
        path = self.run_dir / "04_results/claims_table.csv"
        path.write_text("cell_type,feature_id,logFC\nB,100,1\nT,100,2\n")
        self.assertIn("stage2_required_columns", self.checks())
        (self.run_dir / ac.REL["registry"]).write_text('{"modality": "scrna"}')
        # The rewritten table is locked evidence, so the numeric gate (correctly) objects; only row checks are at issue.
        self.assertEqual(self.checks() - {"numeric_integrity"}, set())


class Design(ClaimBase):
    def causal(self, statement, design=None, fixture=False, **changes):
        if design is not None:
            approve(self.run_dir, design)
        self.claim(statement=statement, **changes)
        return ("causal_language", "C1") in self.fails(fixture=fixture)

    def test_observational_designs_cannot_assert_causes(self):
        approve(self.run_dir, OBSERVATIONAL)
        self.assertEqual(self.fails(), set())
        for text in ("Prolactin induces Csn2.", "Csn2 caused lactation.", "Prolactin led to higher Csn2.",
                     "Csn2 is induced by Prolactin.", "Csn2 is a driver of lactation.", "Csn2 has a causal role in lactation.",
                     "Csn2 is required for lactation.", "Prolactin represses Csn2.", "Prolactin in\u200bduces Csn2.",
                     "Prolactin \uff49nduces Csn2."):
            for design in (None, OBSERVATIONAL, {**OBSERVATIONAL, "design_class": "single_cohort"},
                           {**OBSERVATIONAL, "design_class": "correlational"}):
                with self.subTest(text=text, design=design and design["design_class"]):
                    self.assertTrue(self.causal(text, design))

    def test_reviewed_intervention_supports_its_own_effect(self):
        for text in ("Prolactin induces Csn2.", "Csn2 is induced by prolactin.", "In this contrast, PRL treatment induces Csn2."):
            self.assertFalse(self.causal(text, INTERVENTION), text)
        self.assertEqual(self.fails(), set())
        for text in ("Csn2 drives lactation.", "Csn2 in prolactin samples drives lactation.", "Prolactin induces lactation.",
                     "Prolactin induces Csn2 and Csn2 drives lactation.", "Prolactin-like signalling induces Csn2."):
            self.assertTrue(self.causal(text, INTERVENTION), text)

    def test_contradicted_causal_claim(self):
        self.assertFalse(self.causal("Prolactin represses Csn2.", INTERVENTION))
        self.assertIn(("direction_consistent", "C1"), self.fails())
        # When the treated level is the denominator, a positive fold change means the treatment lowers expression.
        item = {**INTERVENTION["interventions"][0], "condition_level": "pregnant"}
        approve(self.run_dir, {**INTERVENTION, "interventions": [item]})
        self.assertEqual(self.fails(), set())

    def test_weak_result_cannot_be_causal(self):
        approve(self.run_dir, INTERVENTION)
        path = self.run_dir / ac.REL["claims4"]
        cols, rows = ac.read_csv(path)
        rows.append({**rows[0], "claim_id": "C9", "feature_id": "300", "symbol": "Xyz", "effect_size": "0.1", "fdr": "0.9",
                     "statement": "Prolactin induces Xyz."})
        ac._write_csv(path, cols, rows)
        self.assertIn(("causal_language", "C9"), self.fails())

    def test_design_must_be_reviewed_and_unchanged(self):
        text = "Prolactin induces Csn2."
        approve(self.run_dir, OBSERVATIONAL)
        (self.run_dir / ac.REL["study"]).write_text(json.dumps(INTERVENTION))       # upgraded after Gate A
        self.assertTrue(self.causal(text))
        approve(self.run_dir, INTERVENTION, fixture=True)                           # only a mock review
        self.assertTrue(self.causal(text))
        approve(self.run_dir, {**INTERVENTION, "assignment": "none"})               # invalid record
        self.assertTrue(self.causal(text))
        approve(self.run_dir, INTERVENTION)
        self.assertFalse(self.causal(text))
        edit_json(self.run_dir / "05_review/evidence_manifest_stage2_r1.json", files=[])
        self.assertTrue(self.causal(text))

    def test_integration_needs_every_parent(self):
        parents = []
        for i, design in enumerate((INTERVENTION, INTERVENTION)):
            parent = self.run_dir.parent / f"2026-01-0{i + 2}_P{i}"
            clone_run(self.run_dir, parent)
            live_lookups(parent)                        # a ledger is bound to its run
            approve(parent, design)
            parents.append(parent)
        (self.run_dir / ac.REL["harm"]).write_text(json.dumps({"upstream_runs": [{"run_dir": str(p)} for p in parents]}))
        self.assertFalse(self.causal("Prolactin induces Csn2."))
        approve(parents[1], OBSERVATIONAL)
        self.assertTrue(self.causal("Prolactin induces Csn2."))

    def test_cited_title_exemption_needs_a_receipt(self):
        path = self.run_dir / ac.REL["bib"]
        path.write_text(path.read_text().replace("Mammary biology", "Csn2 drives lactation"))
        self.assertTrue(self.causal("We retrieved 'Csn2 drives lactation'."))       # invented title


# ------------------------------------------------------------------------------------------------ release
class ReleaseBase(ClaimBase):
    def package(self, run, fixture=False):
        """A sealed, hashed package over the run's real gate, claims and audit (see visual_gate.make_demo_package)."""
        def gate_and_claims(target, *, fixture=False, stage="stage2"):
            gate = json.loads((target / "05_review/critic_gate_stage2_r1.json").read_text())
            (target / "final_handoff").mkdir()
            gv.freeze_claims(target, target / "final_handoff", fixture=fixture)
            return gate
        with mock.patch.object(vg, "demo_gate", gate_and_claims):
            vg.make_demo_package(run, fixture=fixture)
        vg.add_inspections(run, [vg.vision_pass(run)])
        return vg.apply(run)

    def blocked(self, run, *needles):
        """Release must stop, and every needle must be among the reasons."""
        state = vg.evaluate(run)
        self.assertNotIn(state["release_status"], vg.RELEASED)
        reasons = " ".join(state["visual_receipt"]["reasons"])
        for needle in needles:
            self.assertIn(needle, reasons)


class Release(ReleaseBase):
    def test_audited_claims_release_and_every_change_blocks(self):
        run = self.run_dir
        audited(run)
        self.assertEqual(self.package(run)["release_status"], vg.APPROVED)
        edit_json(run / "final_handoff/HANDOFF.json", approved_scientific_claims=["C1", {"claim_id": "C2"}])
        self.assertEqual(vg.evaluate(run)["release_status"], vg.APPROVED)

        def receipt(r):
            return r / gv.CLAIM_RECEIPT_REL

        def reaudit(r):
            ac._mutate_claims(r, "C2", caveats="n = 2 per group; reworded")
            ac.run_audit(r)

        def relink(r):
            receipt(r).rename(r / "moved.json")
            receipt(r).symlink_to(r / "moved.json")

        def ledger(r):
            edit_json(r / dp.DB_REL / dp.LEDGER / "rec_000001.json", record_count=7)

        attacks = {
            "claim_edited": (lambda r: ac._mutate_claims(r, "C1", effect_size="9"), "claim audit: C1"),
            "claim_reworded": (lambda r: ac._mutate_claims(r, "C1", caveats="n = 2; x"), "stale"),
            "claims_deleted": (lambda r: (r / gv.CLAIMS_REL).unlink(), "is missing"),
            "receipt_deleted": (lambda r: receipt(r).unlink(), "no audit receipt"),
            "receipt_edited": (lambda r: edit_json(receipt(r), claim_ids=[]), "edited"),
            "receipt_symlinked": (relink, "symlink"),
            "audit_table_edited": (lambda r: (r / gv.CLAIM_AUDIT_DIR / "claim_audit.csv").write_text("x"), "changed since"),
            "db_receipt_tampered": (ledger, "db_receipt_ledger"),
            "db_ledger_missing": (lambda r: shutil.rmtree(r / dp.DB_REL / dp.LEDGER), "unreceipted lookup"),
            "source_changed": (lambda r: (r / dp.DB_REL / "hits.csv").write_text("query_key\n"), "claim audit: 04_results/db_queries"),
            "reaudited_not_repackaged": (reaudit, "re-package"),
            "unknown_approved_claim": (lambda r: edit_json(r / "final_handoff/HANDOFF.json",
                                                           approved_scientific_claims=["C99"]), "C99"),
        }
        for name, (attack, needle) in attacks.items():
            with self.subTest(name):
                clone = vg.clone_run(run, self.tmp, name)
                attack(clone)
                self.blocked(clone, needle)
        self.assertEqual(vg.evaluate(run)["release_status"], vg.APPROVED)

    def test_claims_added_after_packaging(self):
        claims = self.run_dir / gv.CLAIMS_REL
        saved = claims.read_bytes()
        claims.unlink()
        self.assertEqual(gv.verify_claims(self.run_dir), [])
        self.assertEqual(self.package(self.run_dir)["release_status"], vg.APPROVED)     # no Stage 4: unaffected
        claims.write_bytes(saved)
        self.blocked(self.run_dir, "no audit receipt")
        audited(self.run_dir)
        self.blocked(self.run_dir, "re-package")

    def test_failing_or_fixture_audits_cannot_be_packaged(self):
        with self.assertRaisesRegex(ValueError, "no audit receipt"):
            self.package(self.copy("unaudited"))
        run = self.copy("failed")
        ac._mutate_claims(run, "C1", statement="Csn2 drives lactation.")
        ac.run_audit(run)
        with self.assertRaisesRegex(ValueError, "unsupported causal assertion"):
            self.package(run)
        run = self.copy("fixture_audit")
        ac.run_audit(run, fixture=True)
        with self.assertRaisesRegex(ValueError, "fixture claim audit cannot support a live release"):
            self.package(run)

    def test_fixture_run_stays_fixture_only(self):
        run = self.tmp / "fx" / "runs" / self.run_dir.name
        clone_run(self.template, run)
        audited(run, fixture=True)
        self.assertEqual(self.package(run, fixture=True)["release_status"], vg.FIXTURE_ONLY)
        # The same receipts relabelled as a live audit are refused.
        ac.run_audit(run)
        self.assertIn("db_receipt_mode", " ".join(gv.verify_claims(run)))

    def test_seal_handoff_refuses_unverified_claims(self):
        folder = self.run_dir / "building"
        folder.mkdir()
        import numeric_report
        from reportlab.pdfgen.canvas import Canvas
        canvas = Canvas(str(folder / "r.pdf"))                      # a report that carries the numeric disclosure
        numeric_report.canvas_pages(canvas, numeric_report.report(self.run_dir))
        canvas.save()
        gate = json.loads((self.run_dir / "05_review/critic_gate_stage2_r1.json").read_text())
        with mock.patch.object(vg, "freeze_instructions", lambda *a, **k: {"CLAUDE.md": "0" * 64}), \
                self.assertRaisesRegex(ValueError, "Interpreted claims do not verify"):
            vg.seal_handoff(self.run_dir, folder, gate=gate, figures=[{"figure_id": "f"}], handoff_fields={},
                            reports=[{"report_id": "r", "file": "r.pdf", "media_type": "pdf"}])
        self.assertFalse((self.run_dir / "final_handoff").exists())

    def test_verify_approved_cli(self):
        cmd = [sys.executable, "-W", "error", "-B", str(ROOT / "scripts/run_critic.py"), "--run-dir", str(self.run_dir),
               "--stage", "stage2", "--verify-approved"]
        before = subprocess.run(cmd, cwd=ROOT, capture_output=True, text=True)
        self.assertEqual(before.returncode, 2, before.stdout)
        self.assertIn("no audit receipt", before.stderr)
        audit = subprocess.run([sys.executable, "-W", "error", "-B", str(ROOT / "scripts/audit_claims.py"), "--run-dir",
                                str(self.run_dir)], capture_output=True, text=True)
        self.assertEqual(audit.returncode, 0, audit.stdout + audit.stderr)
        sign = [sys.executable, "-W", "error", "-B", str(ROOT / "scripts/audit_claims.py"), "--run-dir", str(self.run_dir)]
        shown = subprocess.run([*sign, "--selectors"], capture_output=True, text=True)
        self.assertEqual(shown.returncode, 0, shown.stderr)
        digest = shown.stdout.split()[-1]
        for reviewer, value, code in (("bio-interpreter", digest, 2), ("codex", "0" * 64, 2), ("codex", digest, 0)):
            signed = subprocess.run([*sign, "--attest-selectors", value, "--reviewer", reviewer], capture_output=True, text=True)
            self.assertEqual(signed.returncode, code, signed.stderr)
        after = subprocess.run(cmd, cwd=ROOT, capture_output=True, text=True)
        self.assertEqual(after.returncode, 0, after.stderr)

    def test_audit_never_breaks_a_seal(self):
        audited(self.run_dir)
        self.package(self.run_dir)
        with self.assertRaisesRegex(ValueError, "break its seal"):
            ac.run_audit(self.run_dir, self.run_dir / "final_handoff")
        self.assertEqual(vg.evaluate(self.run_dir)["release_status"], vg.APPROVED)


# ------------------------------------------------------------------------------------------------ merge blockers
PROSE = "note\n99 donors\nDonor u0 was excluded\n"         # an unsupported count and an unsupported exclusion


class CounterBase(ReleaseBase):
    """For counterexamples that once reached APPROVED. Packaging is not allowed to refuse, so release alone decides."""
    def released(self, run):
        with mock.patch.object(gv, "verify_claims", lambda *a, **k: []):
            self.package(run)
        state = vg.evaluate(run)
        return state["release_status"], " ".join((state["visual_receipt"] or {}).get("reasons", []))

    def clone(self, tag):
        return vg.clone_run(self.run_dir, self.tmp, tag)

    def refused(self, run, needle):
        """verify_claims() and the release evaluation both refuse, for this reason."""
        self.assertIn(needle, " ".join(gv.verify_claims(run)))
        status, reasons = self.released(run)
        self.assertNotIn(status, vg.RELEASED)
        self.assertIn(needle, reasons)

    def reseal(self, run, **changes):
        path = run / gv.CLAIM_RECEIPT_REL
        receipt = json.loads(path.read_text())
        receipt.pop("receipt_sha256")
        for key, value in changes.items():
            receipt[key] = value(receipt[key]) if callable(value) else value
        vg.write_json(path, {**receipt, "receipt_sha256": vg.canonical_sha256(receipt)})


class Blockers(CounterBase):
    # P0-1
    def test_one_receipt_does_not_authorise_another_table(self):
        run = self.run_dir
        (run / dp.DB_REL / "unrelated.csv").write_text("query_key,hit_count,comment\nmilk,777,99 donors\n")
        self.claim("C5", source_table=f"{dp.DB_REL}/unrelated.csv", metric_key="query_key=milk:hit_count",
                   metric_value="777", statement="The literature query returned 777 records.")
        audit, result = ac.run_audit(run)
        self.assertEqual(result["status"], "FAIL")
        self.assertIn(("db_source_receipted", "C5"), {(r["check"], r["claim_id"]) for r in audit.fails()})
        self.refused(run, "C5 db_source_receipted")

    def test_source_is_bound_to_its_response_hashes(self):
        run = self.run_dir
        ac.run_audit(run)
        bound = json.loads((run / gv.CLAIM_RECEIPT_REL).read_text())["database_sources"][f"{dp.DB_REL}/hits.csv"]
        receipts = dp.verify_ledger(run / dp.DB_REL)["receipts"]
        self.assertEqual(bound, [{k: r[k] for k in ("receipt_sha256", "response_sha256")} for r in receipts[-2:]])

    def test_derivations_cannot_be_forged(self):
        home = self.run_dir / dp.DB_REL
        spec = home / dp.DERIVATIONS

        def tables(edit):
            doc = json.loads(saved)
            edit(next(t for t in doc["tables"] if t["table"] == "hits.csv"), doc)
            spec.write_text(json.dumps(doc))
            return dp.derived_tables(home, dp.verify_ledger(home)["receipts"])[0]
        saved = spec.read_text()
        self.assertIn("hits.csv", tables(lambda t, d: None))
        typed = "query_key,hit_count\nmilk,777\n"
        forged = {
            "receipt dropped": lambda t, d: t["receipts"].pop(),
            "receipt repeated": lambda t, d: t["receipts"].append(t["receipts"][0]),
            "unknown receipt": lambda t, d: t["receipts"][0].update(receipt_sha256="0" * 64),
            "response relabelled": lambda t, d: t["receipts"][0].update(response_sha256="0" * 64),
            "search term as result": lambda t, d: t["columns"].update(title="query:query"),
            "constant": lambda t, d: t["columns"].update(title="'777'"),
            "registered twice": lambda t, d: d["tables"].append(t),
            "outside the folder": lambda t, d: t.update(table="../hits.csv"),
            "table hash only": lambda t, d: ((home / "hits.csv").write_text(typed),
                                             t.update(table_sha256=vg.sha256_file(home / "hits.csv"))),
        }
        for name, edit in forged.items():
            with self.subTest(name):
                self.assertNotIn("hits.csv", tables(edit))

    # P0-2
    def test_only_exact_verified_paths_escape_the_numeric_scan(self):
        for i, rel in enumerate((
                "04_results/db_queries/notes.csv", "04_results/db_queries/notes.tsv", "04_results/other/db_queries/x.csv",
                "05_review/claim_audit/notes.md", "04_results/claim_audit.csv", "05_review/custom/claim_audit.csv")):
            with self.subTest(rel):
                run = self.clone(f"scan{i}")
                (run / rel).parent.mkdir(parents=True, exist_ok=True)
                (run / rel).write_text(PROSE)
                self.assertEqual(ac.run_audit(run)[1]["status"], "FAIL")
                self.refused(run, "numeric_integrity")

    def test_staged_claim_audit_is_scanned(self):
        ac.run_audit(self.run_dir)
        for i, header in enumerate(("note", "detail")):
            with self.subTest(header):
                run, text = self.clone(f"stage{i}"), PROSE.replace("note", header, 1)
                staging = run / "building"
                staging.mkdir()
                (staging / "claim_audit.csv").write_text(text)
                errors = " ".join(ac.numeric_errors(run, staging=staging))
                self.assertIn("claim_audit.csv unsupported count 99", errors)
                shutil.rmtree(staging)
                build = vg.build_package

                def plant(target, out, **kw):
                    (out / "claim_audit.csv").write_text(text)
                    return build(target, out, **kw)
                with mock.patch.object(vg, "build_package", plant):
                    status, reasons = self.released(run)
                self.assertNotIn(status, vg.RELEASED)
                self.assertIn("claim_audit.csv", reasons)

    # P0-3
    def test_resealed_audit_receipts_are_refused(self):
        audited(self.run_dir)

        def forge(name):
            def attack(run):
                path = run / gv.CLAIM_AUDIT_DIR / name
                path.write_text(path.read_text().replace("C1", "C1x", 1) + "\n")
                self.reseal(run, outputs_sha256=lambda o: {**o, name: vg.sha256_file(path)})
            return attack

        def without(key, name):
            return lambda run: self.reseal(run, **{key: lambda o: {k: v for k, v in o.items() if k != name}})
        attacks = {
            **{f"forged {name}": (forge(name), f"{name} differs from the regenerated audit") for name in gv.CLAIM_OUTPUTS},
            **{f"empty {key}": (lambda run, key=key: self.reseal(run, **{key: {}}), f"must record {key}")
               for key in ("outputs_sha256", "auditor_sha256")},
            **{f"no {name}": (without("outputs_sha256", name), "must record outputs_sha256") for name in gv.CLAIM_OUTPUTS},
            **{f"no {name}": (without("auditor_sha256", name), "must record auditor_sha256") for name in gv.AUDITOR_SCRIPTS},
            **{f"zeroed {name}": (lambda run, name=name: self.reseal(run, auditor_sha256=lambda a: {**a, name: "0" * 64}),
                                  f"not made by the repository's {name}") for name in gv.AUDITOR_SCRIPTS},
            "forged counts": (lambda run: self.reseal(run, checks_total=1), "stale (checks_total changed)"),
        }
        for i, (name, (attack, needle)) in enumerate(attacks.items()):
            with self.subTest(name):
                run = self.clone(f"receipt{i}")
                self.assertEqual(gv.verify_claims(run), [])
                attack(run)
                self.refused(run, needle)

    def test_auditors_are_frozen_with_the_run(self):
        import run_critic
        self.assertIn("db_proxy.py", gv.AUDITOR_SCRIPTS)
        hashes = run_critic.build_frozen_bundle(ROOT, self.run_dir, "stage2", 1, self.tmp / "snapshot")["script_hashes"]
        for name in gv.AUDITOR_SCRIPTS:
            self.assertEqual(hashes[f"run/04_results/scripts/{name}"], vg.sha256_file(ROOT / "scripts" / name))

    # P1-1
    def test_a_count_cannot_pass_as_a_citation(self):
        counts = ("PMID20 genes reached significance.", "PMID 20 genes reached significance.",
                  "https://pubmed.ncbi.nlm.nih.gov/20 genes reached significance.", "As reported (PMID: 55555555).")
        papers = ("As reported (PMID: 12345678).", "As reported (https://pubmed.ncbi.nlm.nih.gov/12345678/).")
        plain, receipted = self.run_dir, self.clone("receipted")
        get(receipted / dp.DB_REL, "20")
        for run in (plain, receipted):
            staging = run / "building"
            staging.mkdir()
            for text in counts + papers:
                with self.subTest(text, receipt_20=run is receipted):
                    ac._mutate_claims(run, "C1", caveats="n = 2 per group; residual_df is small; " + text)
                    (staging / "notes.md").write_text(text + "\n")
                    self.assertEqual("inline_pmid_receipted" in self.checks(run=run), text in counts)
                    self.assertEqual(bool(ac.numeric_errors(run, staging=staging)), text in counts)
                    (staging / "notes.md").unlink()

    def test_citation_recogniser(self):
        for text in ("PMID 20\ngenes", "PMID 20" + "\n" * 900 + "genes", "PMID **20** genes", "PMID 20 significant genes",
                     "PMID 20-gene panel", "PMID 20% of genes", "PMID 20,000 genes", "PMID 20 (genes)", "PMID=20 cells",
                     "PMID20genes", "PMC20 genes", "PMID 20 and 30 genes", "PMID 20 – 30 genes", "/pubmed/20 samples",
                     "https://pubmed.ncbi.nlm.nih.gov/20/ donors"):
            with self.subTest(text[:40]):
                kept, cited, found = count_claims.citations(text, {"20"})
                self.assertEqual((cited, found), ([], ["20"]))
                self.assertRegex(kept, r"(?<![\w.])\**20")
        for text in ("(PMID: 12345678)", "PMID 12345678, genes were", "PMID 12345678\nMammary gland", "PMID 12345678 and others",
                     "PMID 12345678 reports genes", "**PMID: 12345678**; more", "PMID 12345678 (Smith 2015)"):
            with self.subTest(text):
                kept, cited, found = count_claims.citations(text, {"12345678"})
                self.assertEqual((cited, found), (["12345678"], []))
                self.assertNotIn("12345678", kept)

    def test_citation_recogniser_is_linear(self):
        for text in ("PMID" + " " * 50000, "PMID " * 10000, "PMID1 " * 8333, "PMID " + "9" * 50000, "PMID" + ":#" * 25000,
                     "PMID 20 " + "very " * 10000, "PMID 20" + "\n" * 50000, "/pubmed/1 " * 5000, "PMID1 genes " * 4166):
            with self.subTest(text[:16]):
                took = []
                for _ in range(3):                      # the fastest of three, so a busy machine cannot fail it
                    start = time.perf_counter()
                    count_claims.citations(text, {"1"})
                    took.append(time.perf_counter() - start)
                self.assertLess(min(took), 0.1)

    # P1-2
    def test_neither_gate_masks_the_other(self):
        ac.run_audit(self.run_dir)
        self.package(self.run_dir)
        faults = {"deleted": (lambda r: (r / gv.CLAIM_RECEIPT_REL).unlink(), "no audit receipt"),
                  "edited": (lambda r: edit_json(r / gv.CLAIM_RECEIPT_REL, claim_ids=[]), "malformed or was edited")}
        for name, (hurt, needle) in faults.items():
            with self.subTest(name):
                run = self.clone(name)
                (run / "05_review/notes.csv").write_text("note\n99 donors\n")
                hurt(run)
                with mock.patch.object(gv, "release_claim_errors", wraps=gv.release_claim_errors) as claims, \
                        mock.patch.object(df, "check", wraps=df.check) as numeric:
                    self.blocked(run, "Numeric gate blocked", "unsupported count 99", needle)
                claims.assert_called()
                numeric.assert_called()


class Selectors(CounterBase):
    """What a derived table may say about a response, who reviewed it, and which auditor scripts count."""
    def lookup(self, params, body, columns=None, records="", run=None):
        """Receipt one answer; returns the source path of the response, or of attack.csv derived from it."""
        run = run or self.run_dir
        rec = live_fetch(run, "epmc", EPMC, params, body)
        if columns is None:
            return f"{dp.DB_REL}/{Path(rec['path']).name}"
        dp.derive(run / dp.DB_REL, "attack.csv", [rec["receipt_seq"]], columns, records)
        return f"{dp.DB_REL}/attack.csv"

    def count_claim(self, source, key, value):
        self.claim("C5", source_table=source, metric_key=key, metric_value=value,
                   statement=f"The literature query returned {value} records.")

    def assert_blocked(self, check, needle):
        """The audit fails on this check of C5, and packaging anyway does not get the claim released."""
        audit, result = ac.run_audit(self.run_dir)
        self.assertEqual(result["status"], "FAIL")
        self.assertIn((check, "C5"), {(r["check"], r["claim_id"]) for r in audit.fails()})
        with self.assertRaisesRegex(ValueError, "claim audit fails first"):
            ac.reviewed_subject(self.run_dir)
        self.refused(self.run_dir, needle)

    def assert_released(self, run=None):
        run = run or self.run_dir
        self.assertEqual(gv.verify_claims(run), [])
        self.assertEqual(self.released(run)[0], vg.APPROVED)

    # P0: row injection
    def test_line_breaks_cannot_forge_a_row(self):
        source = self.lookup({"query": "milk", "q": "other\r777"}, {"hitCount": 22},
                             {"hit_count": "$hitCount", "query_key": "query:q", "query_term": "query:query"})
        self.assertEqual(ac.read_csv(self.run_dir / source)[1], [{"hit_count": "22", "query_key": "other\r777", "query_term": "milk"}])
        self.count_claim(source, "query_key=milk:hit_count", "777")
        self.assert_blocked("metric_match", "C5 metric_match: no row matches")

    def test_every_value_stays_in_its_cell(self):
        for i, text in enumerate(("a\rb", "a\nb", "a\r\nb", "\r", "\n", "a\r", '"\r"', 'a,"b"\r777,milk', "a\u2028b", "a\x85b",
                                  "a\x0bb\x0cc\x1cd", " a ", "")):
            with self.subTest(repr(text)):
                source = self.lookup({"query": f"cell{i}"}, {"list": [{"a": text, "b": "1"}, {"a": "x", "b": text}]},
                                     {"a": "a", "b": "b"}, "list")
                self.assertEqual(ac.read_csv(self.run_dir / source)[1], [{"a": text, "b": "1"}, {"a": "x", "b": text}])
                self.assertEqual(self.checks(), set())

    def test_ragged_rows_are_refused(self):
        for text in ("a,b\n1\n", "a,b\n1,2,3\n", "a,b\n1,2\r3\n"):
            with self.subTest(text):
                path = self.tmp / "t.csv"
                path.write_bytes(text.encode())
                with self.assertRaisesRegex(ValueError, "cells under 2 columns"):
                    ac.read_csv(path)
        for text in ("a\tb\n1\t2\r3\t4\n", "a,b\n1,2\r3,4\n"):
            with self.subTest(text), self.assertRaisesRegex(ValueError, "bare carriage return"):
                self.lookup({"query": text}, text.encode(), {"a": "a"})

    # P1: the question is not an answer
    def test_echoed_requests_are_not_evidence(self):
        body = {"hitCount": 22, "request": {"queryString": "777", "string": "777", "terms": ["777"]}, "meta": {"sought": "777"},
                "esearchresult": {"count": "22", "querytranslation": "777"}, "responseHeader": {"params": {"q": "777"}}}
        named = ("request.queryString", "request.string", "request.terms.0", "esearchresult.querytranslation",
                 "responseHeader.params.q")
        raw = self.lookup({"query": "777"}, body)
        for key in named + ("meta.sought",):
            with self.subTest(raw=key):
                self.count_claim(raw, key, "777")
                self.assertIn(("metric_match", "C5"), self.fails())
        # A claim about the real count may not quote the echoed number either.
        self.claim("C5", metric_key="esearchresult.count", metric_value="22", statement="The query returned 777 records.")
        self.assertIn(("statement_numbers", "C5"), self.fails())
        for path in named:
            for selector, records in ((f"${path}", ""), (path, ""), (f"mapped:{path}", ""),
                                      (path.rpartition(".")[2], path.rpartition(".")[0] if "terms" not in path else "request")):
                with self.subTest(derived=selector, records=records), self.assertRaisesRegex(ValueError, "repeats the request"):
                    self.lookup({"query": "777"}, body, {"hit_count": selector}, records)
        self.lookup({"query": "777"}, body, {"query_text": "$request.queryString", "hit_count": "$hitCount"})   # honest name
        source = self.lookup({"query": "777"}, body, {"rank": "@rank", "hit_count": "$meta.sought"})            # unknown echo
        self.count_claim(source, "rank=1:hit_count", "777")
        self.assertIn(("metric_match", "C5"), self.fails())
        self.claim("C5", feature_id="1", effect_column="hit_count", effect_size="777", metric_key="", metric_value="")
        self.assertIn(("gene_effect_match", "C5"), self.fails())

    def test_derived_query_echo_is_not_released(self):
        body = {"hitCount": 22, "request": {"queryString": "777"}}
        source = self.lookup({"query": "777"}, body, {"rank": "@rank", "hit_count": "$hitCount"})
        # The registration is edited as a process outside the tools could: rebuilt bytes and hash agree with it.
        path, spec = self.run_dir / source, self.run_dir / dp.DB_REL / dp.DERIVATIONS
        path.write_bytes(path.read_bytes().replace(b"22", b"777"))
        doc = json.loads(spec.read_text())
        table = next(t for t in doc["tables"] if t["table"] == "attack.csv")
        table["columns"]["hit_count"], table["table_sha256"] = "$request.queryString", vg.sha256_file(path)
        spec.write_text(json.dumps(doc))
        self.count_claim(source, "rank=1:hit_count", "777")
        self.assert_blocked("db_source_receipted", "repeats the request")

    def test_raw_query_echo_is_not_released(self):
        self.count_claim(self.lookup({"query": "777"}, {"hitCount": 22, "request": {"queryString": "777"}}),
                         "request.queryString", "777")
        self.assert_blocked("metric_match", "request.queryString repeats the request")

    def test_answers_are_still_evidence(self):
        for path in ("hitCount", "resultList.result.0.title", "esearchresult.count", "result.100.name", "report.results.search.hits",
                     "queryCoverage", "requester", "parametric"):
            self.assertFalse(dp.is_echo(path), path)
        body = {"hitCount": 22, "request": {"queryString": "777", "pageSize": 22}}
        source = self.lookup({"query": "777", "pageSize": "22"}, body)      # an equal page size is a coincidence
        self.count_claim(source, "hitCount", "22")
        self.assertEqual(audited(self.run_dir)["status"], "PASS")
        self.assert_released()

    # P1: the selectors are reviewed
    def test_database_claims_need_a_selector_review(self):
        run = self.run_dir
        ac.run_audit(run)
        self.refused(self.clone("unreviewed"), "selectors nobody reviewed")
        audited(run)
        self.assertEqual(self.package(run)["release_status"], vg.APPROVED)
        packaged = run / "final_handoff" / gv.PACKAGED_CLAIMS
        sealed = json.loads((run / "final_handoff/HANDOFF.json").read_text())["package"]["artifact_sha256"]
        for rel in (gv.DERIVATIONS_REL, gv.SELECTOR_REVIEW_REL):
            name = Path(rel).name
            self.assertEqual((packaged / name).read_bytes(), (run / rel).read_bytes())
            self.assertIn(vg.sha256_file(run / rel), sealed.values())
        review = json.loads((run / gv.SELECTOR_REVIEW_REL).read_text())
        self.assertEqual(review["derivations_sha256"], vg.sha256_file(run / gv.DERIVATIONS_REL))

        def rewrite(**changes):
            def attack(r):
                doc = {**json.loads((r / gv.SELECTOR_REVIEW_REL).read_text()), **changes}
                doc.pop("review_sha256")
                vg.write_json(r / gv.SELECTOR_REVIEW_REL, {**doc, "review_sha256": vg.canonical_sha256(doc)})
            return attack

        def reselect(r):
            home = r / dp.DB_REL
            spec = next(t for t in json.loads((home / dp.DERIVATIONS).read_text())["tables"] if t["table"] == "hits.csv")
            seqs = [rec["seq"] for link in spec["receipts"] for rec in dp.verify_ledger(home)["receipts"]
                    if rec["receipt_sha256"] == link["receipt_sha256"]]
            dp.derive(home, "hits.csv", seqs, {**spec["columns"], "pmid": "title"}, spec["records"])
            ac.run_audit(r)

        def reword(r):
            ac._mutate_claims(r, "C5", statement="The disease query returned 22 records.")
            ac.run_audit(r)
        attacks = {
            "review deleted": (lambda r: (r / gv.SELECTOR_REVIEW_REL).unlink(), "selectors nobody reviewed"),
            "derivations deleted": (lambda r: (r / gv.DERIVATIONS_REL).unlink(), "claim audit"),
            "review edited": (lambda r: edit_json(r / gv.SELECTOR_REVIEW_REL, reviewer="x"), "malformed or was edited"),
            "selector changed": (reselect, "selector review is stale"),
            "claim reworded": (reword, "selector review is stale"),
            "other derivations": (rewrite(derivations_sha256="0" * 64), "selector review is stale"),
            "author review": (rewrite(reviewer="Bio-Interpreter"), "reviewer other than"),
            "nameless review": (rewrite(reviewer=" "), "named reviewer"),
            "failed review": (rewrite(verdict="FAIL"), "did not pass"),
            "fixture review": (rewrite(fixture=True), "another run or mode"),
            "other run": (rewrite(run_id="X"), "another run or mode"),
        }
        for i, (name, (attack, needle)) in enumerate(attacks.items()):
            with self.subTest(name):
                clone = self.clone(f"review{i}")
                attack(clone)
                self.assertIn(needle, " ".join(gv.verify_claims(clone)))
                self.blocked(clone, needle)
        for name in (Path(gv.DERIVATIONS_REL).name, Path(gv.SELECTOR_REVIEW_REL).name):
            with self.subTest(unpackaged=name):
                clone = self.clone(f"no_{name}")
                (clone / "final_handoff" / gv.PACKAGED_CLAIMS / name).unlink()
                self.blocked(clone, "must hold exactly")

    def test_claims_without_a_database_need_no_review(self):
        path = self.run_dir / gv.CLAIMS_REL
        cols, rows = ac.read_csv(path)
        ac._write_csv(path, cols, [r for r in rows if r["claim_id"] == "C3"])
        (self.run_dir / ac.REL["idmap"]).unlink()
        edit_json(self.run_dir / gv.DERIVATIONS_REL, tables=[])
        self.assertEqual(ac.run_audit(self.run_dir)[1]["status"], "PASS")
        self.assert_released()

    # P1: whose auditor hash counts
    def gate(self, run, stage, files, **changes):
        vg.write_json(run / f"05_review/evidence_manifest_{stage}_r1.json", {"files": files})
        record = {**json.loads((run / "05_review/critic_gate_stage2_r1.json").read_text()), "stage": stage,
                  "bundle_sha256": vg.canonical_sha256(files), **changes}
        vg.write_json(run / f"05_review/critic_gate_{stage}_r1.json", {k: v for k, v in record.items() if v is not None})

    def frozen(self, run):
        """Evidence entries for the auditor copies frozen with this run, as run_critic freezes them."""
        return [{"path": f"run/04_results/scripts/{n}", "sha256": vg.sha256_file(run / "04_results/scripts" / n), "bytes": 1,
                 "copied": True} for n in gv.AUDITOR_SCRIPTS]

    def test_forged_stage3_cannot_vouch_for_an_auditor(self):
        zero = [{"path": "run/04_results/scripts/db_proxy.py", "sha256": "0" * 64, "bytes": 1, "copied": True}]
        bare = dict(numeric_integrity=None, reviewers=None)

        def integration(run):
            (run / gv.HARMONIZATION_REL).write_text("{}")
            vg.tier_a_report(run, "04_results/integration_gate.json", "integration", {"harmonization": gv.HARMONIZATION_REL})
        reviewed = json.loads((self.run_dir / "05_review/evidence_manifest_stage2_r1.json").read_text())["files"]
        for i, (name, files, changes, prepare) in enumerate((
                ("exact counterexample", zero, bare, None), ("with reviewers", reviewed + zero, {}, None),
                ("with an integration", reviewed + zero, {}, integration))):
            with self.subTest(name):
                run = self.clone(f"forged{i}")
                if prepare:
                    prepare(run)
                self.gate(run, "stage3", files, **changes)
                audited(run)
                self.gate(run, "stage3", files, **changes)
                self.assertEqual(gv.verify_claims(run), [])
                self.reseal(run, auditor_sha256=lambda a: {**a, "db_proxy.py": "0" * 64})
                self.refused(run, "not made by the repository's db_proxy.py")

    def test_verified_approvals_vouch_for_their_frozen_auditors(self):
        """After a repository update the recorded hashes are historical: a verified Gate A or B that froze them is enough."""
        run = self.run_dir
        reviewed = json.loads((run / "05_review/evidence_manifest_stage2_r1.json").read_text())["files"]
        updated = {n: "f" * 64 for n in gv.AUDITOR_SCRIPTS}
        runs = {"none": self.clone("none"), "stage2": self.clone("stage2"), "stage3": self.clone("stage3")}
        self.gate(runs["stage2"], "stage2", reviewed + self.frozen(run))
        both = runs["stage3"]
        (both / gv.HARMONIZATION_REL).write_text("{}")
        vg.tier_a_report(both, "04_results/integration_gate.json", "integration", {"harmonization": gv.HARMONIZATION_REL})
        self.gate(both, "stage3", reviewed + self.frozen(run))
        for name, r in runs.items():
            with self.subTest(name):
                audited(r)
                self.assertEqual(gv.verify_claims(r), [])
                with mock.patch.object(gv, "auditor_sha256", lambda: updated):
                    self.assertEqual("not made by" in " ".join(gv.verify_claims(r)), name == "none")
                    if name == "none":
                        continue
                    self.assert_released(r)
                    script = r / "04_results/scripts/db_proxy.py"
                    script.write_bytes(script.read_bytes() + b"#")        # the frozen bytes no longer match their digest
                    self.assertIn("not made by the repository's db_proxy.py", " ".join(gv.verify_claims(r)))


if __name__ == "__main__":
    unittest.main()
