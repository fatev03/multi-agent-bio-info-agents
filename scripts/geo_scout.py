#!/usr/bin/env python3
"""List a GEO study's metadata and files using the pinned ClawBio adapter."""
import argparse
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile
from urllib.parse import parse_qs, urlparse


def accession_from(study):
    query = urlparse(study)
    if query.scheme:
        if query.scheme != "https" or query.hostname != "www.ncbi.nlm.nih.gov":
            raise ValueError("Provide a GEO series accession or an HTTPS NCBI GEO URL.")
        study = parse_qs(query.query).get("acc", [""])[0]
    if not re.fullmatch(r"GSE[0-9]+", study, re.IGNORECASE):
        raise ValueError("Expected a GEO series accession such as GSE52778.")
    return study.upper()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--study")
    parser.add_argument("--out", type=Path, required=True, help="Artifact directory for this preflight.")
    parser.add_argument("--demo", action="store_true", help="Run the vendored offline test fixture.")
    args = parser.parse_args()
    if args.demo == bool(args.study):
        parser.error("Provide exactly one of --study or --demo.")
    tool = Path(__file__).resolve().parents[1] / "third_party/clawbio/skills/geo-fetch/geo_fetch.py"
    if args.demo:
        subprocess.run([sys.executable, "-B", str(tool), "--demo", "--output", str(args.out)], check=True)
        return
    study = accession_from(args.study)
    with tempfile.TemporaryDirectory(prefix="geo-scout-") as work:
        env = os.environ.copy()
        if sys.platform == "darwin" and not env.get("SSL_CERT_FILE"):
            bundle = Path(work) / "macos-trust.pem"
            with bundle.open("wb") as stream:
                subprocess.run(["/usr/bin/security", "find-certificate", "-a", "-p",
                                "/System/Library/Keychains/SystemRootCertificates.keychain",
                                "/Library/Keychains/System.keychain"], stdout=stream, check=True, timeout=30)
            env["SSL_CERT_FILE"] = str(bundle)
        reports = list_study(tool, study, args.out, env)
    (args.out / "scout_index.json").write_text(json.dumps({
        "accession": study, "status": "METADATA_ONLY", "source": "ClawBio GEO fetch", "artifacts": reports,
    }, indent=2) + "\n")


def list_study(tool, study, out, env):
    reports = {}
    for command in ("metadata", "samples", "files"):
        dest = out / command
        completed = subprocess.run([sys.executable, "-B", str(tool), "--command", command,
                                    "--accession", study, "--output", str(dest)], check=False, timeout=90, env=env)
        result = dest / "result.json"
        if completed.returncode or not result.is_file() or json.loads(result.read_text()).get("ok") is not True:
            raise SystemExit(f"ClawBio {command} failed for {study}. Inspect {dest}.")
        reports[command] = result.relative_to(out).as_posix()
    return reports


if __name__ == "__main__":
    main()
