import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import numpy as np, pandas as pd
from hbstyle import *
apply_style()

# Methods:
# 1. Points: Table III, Bingham viscometers Nos. 3 and 2, plotted as common logarithms of flow and pressure.
# 2. For 1.004 and 1.19 per cent in viscometer No. 2 the abscissa is log(P - K) with K = 10 and 15 g. per sq. cm. (Table IV); elsewhere K = 0.
# 3. Lines: Eq. 12 with n and I from Table IV and d^4/l from Table II, log q = n log(P - K) - log(I l / d^4).
t3 = pd.read_csv(DATA / "table3_flow_pressure.csv"); t4 = pd.read_csv(DATA / "table4_constants.csv"); t2 = pd.read_csv(DATA / "table2_viscometers.csv").set_index("viscometer")
fig, ax = plt.subplots(figsize=FIGSIZE)
for v in ["B3", "B2"]:
    d4l = t2.loc[v, "d_cm"] ** 4 / t2.loc[v, "l_cm"]
    for c, g in t3[t3.viscometer == v].groupby("conc_pct"):
        r = t4[(t4.viscometer == v) & (np.isclose(t4.conc_pct, c))].iloc[0]
        x = np.log10(g.P_g_per_cm2 - r.K_g_per_cm2); y = np.log10(g.q_cm3_per_s)
        xx = np.linspace(x.min() - 0.05, x.max() + 0.05, 2)
        ax.plot(xx, r.n * xx + np.log10(d4l / r.I), color=INSTR[v]["color"], lw=1.1)
        mark(ax, x, y, v, label=INSTR[v]["label"] if c in (0.599, 0.399) else None, ms=4)
        lab = "1.21" if c == 1.21 else ("1.19" if c == 1.19 else f"{c:.3f}")
        xe = xx[-1]; ye = r.n * xe + np.log10(d4l / r.I)
        p1 = ax.transData.transform((xe, ye)); p2 = ax.transData.transform((xe + 0.1, ye + 0.1 * r.n))
        ang = np.degrees(np.arctan2(p2[1] - p1[1], p2[0] - p1[0]))
        if (v, round(c, 3)) == ("B2", 0.399):   # crowded: label below, with a leader to the first point
            ax.annotate(lab, (x.min(), y.min()), xytext=(1.08, -1.72), fontsize=7.5, color=INSTR[v]["text"], va="center",
                        arrowprops=dict(arrowstyle="-", lw=0.6, color=INSTR[v]["text"], shrinkA=1, shrinkB=3))
        elif (v, round(c, 3)) in (("B3", 0.993), ("B3", 1.107), ("B3", 1.21)):   # nearly coincident ends: labels in a row, with leaders
            xt = {0.993: 2.30, 1.107: 2.50, 1.21: 2.70}[round(c, 3)]
            ax.annotate(lab, (xe, ye), xytext=(xt, -0.08), fontsize=7.5, color=INSTR[v]["text"], ha="center", va="center",
                        arrowprops=dict(arrowstyle="-", lw=0.6, color=INSTR[v]["text"], shrinkA=2, shrinkB=1))
        else:                                    # label continues the line beyond its upper end
            ax.annotate(lab, (xe, ye), xytext={0.599: (0.5, 3.5), 0.693: (2.0, -1.5)}.get(round(c, 3), (1.5, 0)), textcoords="offset points", fontsize=7.5, color=INSTR[v]["text"],
                        rotation=ang, rotation_mode="anchor", ha="left", va="center")
ax.set(xlim=(0.97, 3.0), ylim=(-1.8, 0.0), xlabel=T(r"$\log P$ or $\log\,(P-K)$  ($P$ in g. per sq. cm.)"), ylabel=T(r"$\log q$  ($q$ in c.c. per sec.)"))
ax.legend(loc="lower right")
save(fig, "fig6")
