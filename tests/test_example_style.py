"""Every example figure is drawn in the shared plot style (EX-002)."""

import subprocess
import sys
from pathlib import Path

import pytest

EXAMPLES = Path(__file__).resolve().parents[1] / "examples"
SCRIPTS = sorted(EXAMPLES.glob("[0-9][0-9]_*/*.py"))


def test_importing_the_shared_plotting_module_applies_its_style():
    pytest.importorskip("matplotlib")
    code = ("import matplotlib as mpl\n"
            "from _shared import plotting\n"
            "assert mpl.rcParams['axes.facecolor'] == plotting.SURFACE\n"
            "assert mpl.rcParams['axes.grid'] and not mpl.rcParams['axes.spines.top']\n")
    out = subprocess.run([sys.executable, "-c", code], cwd=EXAMPLES, capture_output=True, text=True)
    assert out.returncode == 0, out.stderr


@pytest.mark.parametrize("script", SCRIPTS, ids=lambda p: p.parent.name)
def test_example_takes_pyplot_from_the_shared_module(script):
    text = script.read_text(encoding="utf-8")
    assert "from _shared.plotting import" in text
    assert "matplotlib.pyplot" not in text
