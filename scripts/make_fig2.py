import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import numpy as np, pandas as pd
from hbstyle import *
apply_style()

# Methods:
# 1. Points digitised from the printed Fig. 2 (Ostwald viscometers Nos. 1 and 2, three concentrations each); the values are not tabulated in the paper.
# 2. Curves: monotone cubic curves through the origin and the points of each series.
d = pd.read_csv(DATA / "fig2_ostwald_flow_pressure_DIGITISED.csv")
fig, ax = plt.subplots(figsize=FIGSIZE)
for (v, c), g in d.groupby(["viscometer", "conc_pct"]):
    xs, ys = smooth(np.r_[0, g.P_g_per_cm2], np.r_[0, g.q_cm3_per_s])
    ax.plot(xs, ys, color=INSTR[v]["color"], lw=1.2)
    mark(ax, g.P_g_per_cm2, g.q_cm3_per_s, v, label=INSTR[v]["label"] if c == 0.793 else None)
    off, ha = {
        ("O2", 0.793): ((3, 0), "left"),
        ("O1", 0.793): ((0, 7), "center"),
        ("O2", 0.993): ((3, 0), "left"),
        ("O1", 0.993): ((4, -7), "left"),
        ("O2", 1.190): ((3, 1), "left"),
        ("O1", 1.190): ((4, -3), "left"),
    }[(v, c)]
    ax.annotate(dec_str(f"{c:.3f}"), (xs[-1], ys[-1]), xytext=off, textcoords="offset points",
                fontsize=7.5, color=INSTR[v]["text"], ha=ha, va="center")
ax.set(xlim=(0, 272), ylim=(0, 0.29), xlabel=T("Pressure (g. per sq. cm.)"), ylabel=T("Flow (c.c. per sec.)"))
ax.legend(loc="upper left")
save(fig, "fig2")
