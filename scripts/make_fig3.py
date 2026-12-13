import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import numpy as np, pandas as pd
from hbstyle import *
apply_style()

# Methods:
# 1. Points: Table III, Bingham viscometer No. 3, six concentrations.
# 2. Full curves: monotone cubic curves through the origin and the points of each concentration.
# 3. Dashed lines: least-squares straight lines through the four highest points of each series, prolonged to the pressure axis (Bingham's construction for the pressure p).
t3 = pd.read_csv(DATA / "table3_flow_pressure.csv"); b3 = t3[t3.viscometer == "B3"]
fig, ax = plt.subplots(figsize=FIGSIZE)
s = INSTR["B3"]
for c, g in b3.groupby("conc_pct"):
    xs, ys = smooth(np.r_[0, g.P_g_per_cm2], np.r_[0, g.q_cm3_per_s])
    ax.plot(xs, ys, color=s["color"], lw=1.2)
    top = g.nlargest(4, "P_g_per_cm2"); a, b = np.polyfit(top.P_g_per_cm2, top.q_cm3_per_s, 1)
    p = -b / a; xx = np.array([p, top.P_g_per_cm2.max()])
    ax.plot(xx, a * xx + b, ls=(0, (3, 2)), lw=0.9, color=INK2)
    ax.plot(g.P_g_per_cm2, g.q_cm3_per_s, ls="none", marker="^", mfc="white", mec=s["color"], zorder=3)
    g2 = g.sort_values("P_g_per_cm2")
    lab = dec_str("1.21" if c == 1.21 else f"{c:.3f}")
    ax.annotate(lab, (g2.P_g_per_cm2.iloc[-1], g2.q_cm3_per_s.iloc[-1]), xytext=(2, 2),
                textcoords="offset points", fontsize=7.5, color=s["text"])
ax.set(xlim=(0, 262), ylim=(0, 0.52), xlabel=T("Pressure (g. per sq. cm.)"), ylabel=T("Flow (c.c. per sec.)"))
save(fig, "fig3")
