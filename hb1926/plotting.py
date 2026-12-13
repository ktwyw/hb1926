"""Publication plotting utilities for Herschel & Bulkley (1926) notebooks.

Imported lazily via ``hb1926.plotting`` so ``import hb1926`` never imports
``matplotlib``. Uses the Josey, S. A. et al. (Nature 636, 635-639, 2024,
doi:10.1038/s41586-024-08368-y) 14-stop diverging palette and clean notebook
typography without overriding interactive Jupyter backends.
"""
from __future__ import annotations

import logging
import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
from scipy.interpolate import PchipInterpolator

logging.getLogger("matplotlib.font_manager").setLevel(logging.ERROR)

INK = "#0b0b0b"
INK2 = "#52514e"
GRID = "#dddcd7"

JOSEY_RGB = (
    (128, 46, 128),
    (89, 51, 115),
    (77, 51, 153),
    (77, 102, 179),
    (77, 153, 191),
    (153, 204, 230),
    (224, 236, 243),
    (251, 229, 216),
    (251, 204, 180),
    (245, 170, 137),
    (228, 128, 102),
    (208, 85, 72),
    (184, 37, 49),
    (153, 26, 38),
)
_NAMES = (
    "plum",
    "violet",
    "indigo",
    "cobalt",
    "cerulean",
    "sky",
    "ice",
    "peach",
    "apricot",
    "salmon",
    "coral",
    "vermilion",
    "crimson",
    "carmine",
)
COLORS: dict[str, str] = {n: "#%02x%02x%02x" % rgb for n, rgb in zip(_NAMES, JOSEY_RGB)}

INSTR: dict[str, dict[str, str]] = {
    "O1": dict(label="Ostwald No. 1", color=COLORS["cobalt"], text=COLORS["cobalt"], marker="o", mfc="white"),
    "O2": dict(label="Ostwald No. 2", color=COLORS["cerulean"], text="#2e7399", marker="x", mfc=COLORS["cerulean"]),
    "B3": dict(label="Bingham No. 3", color=COLORS["carmine"], text=COLORS["carmine"], marker="^", mfc="white"),
    "B2": dict(label="Bingham No. 2", color=COLORS["vermilion"], text="#b8443a", marker="s", mfc="white"),
}


def apply_notebook_style() -> None:
    """Apply clean publication rcParams without touching the active Matplotlib backend."""
    mpl.rcParams.update(
        {
            "font.family": "serif",
            "font.serif": ["TeX Gyre Schola", "DejaVu Serif"],
            "mathtext.fontset": "stix",
            "axes.unicode_minus": True,
            "font.size": 9.5,
            "axes.titlesize": 10.0,
            "axes.titleweight": "bold",
            "axes.labelsize": 9.5,
            "legend.fontsize": 8.2,
            "xtick.labelsize": 8.5,
            "ytick.labelsize": 8.5,
            "axes.edgecolor": INK2,
            "axes.labelcolor": INK,
            "axes.linewidth": 0.9,
            "xtick.color": INK2,
            "ytick.color": INK2,
            "xtick.major.width": 0.9,
            "ytick.major.width": 0.9,
            "xtick.minor.visible": True,
            "ytick.minor.visible": True,
            "axes.grid": True,
            "grid.color": GRID,
            "grid.linewidth": 0.5,
            "axes.spines.top": True,
            "axes.spines.right": True,
            "xtick.top": True,
            "ytick.right": True,
            "xtick.direction": "in",
            "ytick.direction": "in",
            "lines.linewidth": 1.5,
            "lines.markersize": 5.2,
            "lines.markeredgewidth": 1.1,
            "legend.frameon": False,
            "figure.dpi": 150,
            "savefig.dpi": 200,
            "savefig.bbox": "tight",
            "pdf.fonttype": 42,
        }
    )


def mark_viscometer(ax: plt.Axes, x, y, key: str, **kw):
    """Plot data markers using the canonical 1926 instrument marker and colour."""
    s = INSTR[key]
    return ax.plot(
        x,
        y,
        ls="none",
        marker=s["marker"],
        mfc=s["mfc"],
        mec=s["color"],
        color=s["color"],
        label=kw.pop("label", s["label"]),
        zorder=kw.pop("zorder", 3),
        **kw,
    )


def pchip_curve(x, y, n: int = 200, x0: float | None = None, x1: float | None = None):
    """Return a monotone PCHIP guide curve through ``(x, y)``."""
    xa = np.asarray(x, dtype=float)
    ya = np.asarray(y, dtype=float)
    order = np.argsort(xa)
    xa, ya = xa[order], ya[order]
    xs = np.linspace(xa[0] if x0 is None else x0, xa[-1] if x1 is None else x1, n)
    return xs, PchipInterpolator(xa, ya, extrapolate=True)(xs)
