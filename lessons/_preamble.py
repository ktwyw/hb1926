"""Shared notebook cell builders, navigation header, and standalone bootstrap."""
from __future__ import annotations

CHAPTER_META: dict[int, tuple[str, str, str]] = {
    1: ("01_tables_and_checks", "1. Auditing the 1926 Tables and Graphical Regressions", "tables-and-checks"),
    2: ("02_dryden_footnote", "2. Dryden's Footnote and the (L/d)^(n-1) Geometry Factor", "dryden-footnote"),
    3: ("03_modern_replot", "3. Modern SI Wall Stress and Weissenberg–Rabinowitsch Shear Rate", "modern-replot"),
    4: ("04_vocabulary", "4. The 1926 Vocabulary and Buckingham–Reiner Theory", "vocabulary"),
    5: (
        "05_herschel_bulkley_capillary_law",
        "5. Exact Herschel–Bulkley Capillary Plug-Flow Law",
        "herschel-bulkley-capillary-law",
    ),
    6: (
        "06_efflux_and_viscoplastic_pde",
        "6. Gravity Efflux (Table I) and Regularised Viscoplastic PDE Solvers",
        "efflux-and-viscoplastic-pde",
    ),
}

BOOTSTRAP_CELL = '''import importlib.util
import pathlib
import subprocess
import sys

_cwd = pathlib.Path.cwd().resolve()
for _cand in (_cwd, _cwd.parent):
    if (_cand / "hb1926").is_dir():
        if str(_cand) not in sys.path:
            sys.path.insert(0, str(_cand))
        break
else:
    if importlib.util.find_spec("hb1926") is None:
        subprocess.check_call(
            [sys.executable, "-m", "pip", "install", "-q", "git+https://github.com/ktwyw/hb1926.git"]
        )

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

import hb1926
from hb1926.plotting import COLORS, GRID, INK, INK2, INSTR, apply_notebook_style, mark_viscometer, pchip_curve

apply_notebook_style()
'''


def nav_header(
    chapter: int,
    *,
    is_solution: bool = False,
    prereqs: str = "Laminar pipe flow, Python / NumPy basics",
    study_time: str = "45–60 min",
) -> str:
    """Build a clean, exclamation-free navigation and Colab/Book link header."""
    stem, _, _ = CHAPTER_META[chapter]
    sol_stem = f"{chapter:02d}_solutions"
    if not is_solution:
        colab_url = f"https://colab.research.google.com/github/ktwyw/hb1926/blob/main/notebooks/{stem}.ipynb"
        links = [
            "[Online Book](https://ktwyw.github.io/hb1926/)",
            f"[Open in Google Colab]({colab_url})",
            f"[Worked Solutions](../solutions/{sol_stem}.ipynb)",
        ]
        if chapter > 1:
            prev_stem = CHAPTER_META[chapter - 1][0]
            links.insert(0, f"[← Chapter {chapter - 1}]({prev_stem}.ipynb)")
        if chapter < 6:
            next_stem = CHAPTER_META[chapter + 1][0]
            links.append(f"[Chapter {chapter + 1} →]({next_stem}.ipynb)")
        nav_line = " · ".join(links)
        meta_line = (
            f"**Companion Edition:** *Herschel and Bulkley (1926)* · "
            f"**Prerequisites:** {prereqs} · **Study Time:** {study_time}"
        )
        return f"{nav_line}\n\n{meta_line}\n\n---"
    else:
        colab_url = f"https://colab.research.google.com/github/ktwyw/hb1926/blob/main/solutions/{sol_stem}.ipynb"
        links = [
            f"[← Back to Chapter {chapter}](../notebooks/{stem}.ipynb)",
            "[Online Book](https://ktwyw.github.io/hb1926/)",
            f"[Open in Google Colab]({colab_url})",
        ]
        if chapter > 1:
            links.insert(0, f"[← Solutions {chapter - 1}]({chapter - 1:02d}_solutions.ipynb)")
        if chapter < 6:
            links.append(f"[Solutions {chapter + 1} →]({chapter + 1:02d}_solutions.ipynb)")
        return " · ".join(links) + "\n\n---"


def md(text: str) -> tuple[str, str]:
    """Create a markdown cell specification."""
    return ("markdown", text.strip() + "\n")


def code(src: str) -> tuple[str, str]:
    """Create a code cell specification."""
    return ("code", src.strip() + "\n")
