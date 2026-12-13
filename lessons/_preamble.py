"""Shared notebook cell builders and self-contained environment bootstrap."""
from __future__ import annotations

BOOTSTRAP_CELL = '''import pathlib
import subprocess
import sys

if "google.colab" in sys.modules:
    subprocess.check_call(
        [sys.executable, "-m", "pip", "install", "-q", "git+https://github.com/ktwyw/hb1926.git"]
    )
else:
    _repo_root = pathlib.Path.cwd().resolve()
    if not (_repo_root / "hb1926").is_dir() and (_repo_root.parent / "hb1926").is_dir():
        _repo_root = _repo_root.parent
    if str(_repo_root) not in sys.path:
        sys.path.insert(0, str(_repo_root))

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

import hb1926
from hb1926.plotting import COLORS, GRID, INK, INK2, INSTR, apply_notebook_style, mark_viscometer, pchip_curve

apply_notebook_style()
'''


def md(text: str) -> tuple[str, str]:
    """Create a markdown cell specification."""
    return ("markdown", text.strip() + "\n")


def code(src: str) -> tuple[str, str]:
    """Create a code cell specification."""
    return ("code", src.strip() + "\n")
