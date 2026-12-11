#!/usr/bin/env python3
"""Install the isolated GEO QC dependencies for macOS arm64 and R 4.3.2."""

import csv
import hashlib
import os
from pathlib import Path
import platform
import subprocess
import sys
import tempfile


ROOT = Path(__file__).resolve().parents[1]


def main():
    if sys.platform != "darwin" or platform.machine() != "arm64":
        raise SystemExit("The checked R binary lock requires macOS arm64")
    r_version = subprocess.check_output(
        ["Rscript", "--vanilla", "-e", "cat(as.character(getRversion()))"], text=True
    )
    if r_version != "4.3.2":
        raise SystemExit(f"Requires pinned R 4.3.2, found {r_version}")
    lock = ROOT / "env/geo-qc"
    destination = ROOT / ".geo-qc"
    with tempfile.TemporaryDirectory(prefix=".geo-qc-install-", dir=ROOT) as temp:
        work = Path(temp)
        library = work / "R-library"
        library.mkdir()
        env = dict(os.environ, R_LIBS_USER=str(library))
        with (lock / "R-packages.tsv").open() as stream:
            packages = list(csv.DictReader(stream, delimiter="\t"))
        for item in packages:
            archive = work / item["archive"]
            subprocess.run(["curl", "-fLsS", "--proto", "=https", "--proto-redir", "=https",
                            "--retry", "2", "--max-time", "90", item["url"], "-o", str(archive)], check=True)
            with archive.open("rb") as stream:
                if hashlib.file_digest(stream, "sha256").hexdigest() != item["sha256"]:
                    raise ValueError(f"Package checksum mismatch: {item['package']}")
            if item["type"] == "source":
                subprocess.run(["R", "CMD", "INSTALL", "-l", str(library), str(archive)], env=env, check=True)
            else:
                subprocess.run(["Rscript", "--vanilla", "-e",
                                "install.packages(commandArgs(TRUE)[1], lib=Sys.getenv('R_LIBS_USER'), repos=NULL, type='mac.binary')",
                                str(archive)], env=env, check=True)
        subprocess.run(["uv", "pip", "install", "--python", str(ROOT / ".venv/bin/python"),
                        "--target", str(work / "python"), "--no-deps", "-r",
                        str(lock / "Python-requirements.txt")], check=True)
        if destination.exists():
            raise SystemExit(f"Existing environment at {destination}; move it out of the way before reinstalling")
        destination.mkdir()
        for name in ("R-library", "python"):
            (work / name).rename(destination / name)


if __name__ == "__main__":
    main()
