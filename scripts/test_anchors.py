"""Process-local test isolation, inherited by runner and critic subprocesses."""
from contextlib import contextmanager
import os
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch


@contextmanager
def isolated_anchors():
    with TemporaryDirectory(prefix="numeric-anchors-") as root:
        with patch.dict(os.environ, BIOINFO_ANCHORS=str(Path(root).resolve())):
            yield
