from pathlib import Path
import subprocess
import sys

import pytest


def test_frozen_replay_rejects_output_inside_source_tree():
    root = Path(__file__).resolve().parent
    proc = subprocess.run(
        [sys.executable, str(root / "run_frozen_estimator_portable.py"),
         "--estimator-dir", str(root), "--terminal-dir", str(root), "--weights-dir", str(root),
         "--output-dir", str(root / "new_results")],
        text=True, capture_output=True,
    )
    assert proc.returncode == 2
    assert "choose an output directory outside the source tree" in proc.stderr
