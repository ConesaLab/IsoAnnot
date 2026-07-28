import os
import sys
import subprocess
import pytest


def test_isoannot_sh_help_and_execution():
    isoannot_path = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "isoannot.sh"))
    assert os.path.exists(isoannot_path)
    assert os.access(isoannot_path, os.X_OK)


def test_isoannot_sh_legacy_parameter_inference():
    isoannot_path = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "isoannot.sh"))
    cmd = [isoannot_path, "--database", "mytranscripts", "--species", "hsapiens", "-n"]

    # Dry run execution (snakemake -n)
    res = subprocess.run(cmd, capture_output=True, text=True, cwd=os.path.dirname(isoannot_path))

    # Should print execution matrix with inferred input_type
    assert "Input Type:    mytranscripts" in res.stdout or "Input Type:    mytranscripts" in res.stderr
    assert "Database Mode: both" in res.stdout or "Database Mode: both" in res.stderr
