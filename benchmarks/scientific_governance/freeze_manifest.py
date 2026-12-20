#!/usr/bin/env python3
"""Write cases/manifest.json for the frozen held-out suite. Run once when a suite version is created.

After the manifest is committed, never re-run this to make a failing validation pass: a mismatch means a case file
changed, which invalidates the held-out split. Create a new split version instead.
"""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import score_benchmark as sb  # noqa: E402

cases = sb.HERE / "cases"
target = cases / "manifest.json"
if target.exists():
    sys.exit("BLOCK: manifest.json already exists; the held-out split is frozen")
target.write_text(json.dumps(sb.build_manifest(cases), indent=2, sort_keys=True, allow_nan=False) + "\n")
print(f"wrote {target.relative_to(sb.HERE)}")
