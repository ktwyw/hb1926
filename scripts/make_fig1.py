import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import numpy as np, pandas as pd
from hbstyle import *
apply_style()

# Methods:
# 1. Points: relative times of flow of Table I (van Rossem, Kirchhof, and Herschel and Bulkley with both Ostwald viscometers).
# 2. Full curves: monotone cubic curves through each set of points, from (0, 1) for pure benzene.
# 3. Herschel and Bulkley's curve passes through the mean of the two viscometers at each concentration.
# 4. Dotted curves: van Rossem's typical curves for different grades of rubber, digitised from the printed figure.
t1 = pd.read_csv(DATA / "table1_relative_time_of_flow.csv")
dd = pd.read_csv(DATA / "fig1_van_rossem_dotted_curves_DIGITISED.csv")
fig, ax = plt.subplots(figsize=FIGSIZE)
for k, g in dd.groupby("curve"):
    xs, ys = smooth(g.rubber_pct, g.relative_time_of_flow)
    ax.plot(xs, ys, ls=(0, (3, 2.2)), lw=1.0, color="#6b6b6b", label=T("van Rossem, typical curves") if k == "D1" else None)
vr = t1[t1.source == "van Rossem"]
xs, ys = smooth(np.r_[0, vr.rubber_pct], np.r_[1, vr.relative_time_of_flow], x1=1.0)
ax.plot(xs, ys, color=INK, lw=1.3)
ax.plot(vr.rubber_pct, vr.relative_time_of_flow, ls="none", marker="o", ms=4.5, mfc=INK, mec=INK, label=T("van Rossem"), zorder=3)
kh = t1[t1.source == "Kirchhof"]
xs, ys = smooth(np.r_[0, kh.rubber_pct], np.r_[1, kh.relative_time_of_flow], x1=1.15)
ax.plot(xs, ys, color=INK, lw=1.3)
ax.plot(kh.rubber_pct[kh.rubber_pct <= 1.2], kh.relative_time_of_flow[kh.rubber_pct <= 1.2], ls="none", marker="^", mfc="white", mec=INK, label=T("Kirchhof"), zorder=3)
o1 = t1[t1.source.str.endswith("No. 1")]; o2 = t1[t1.source.str.endswith("No. 2")]
mean = (o1.relative_time_of_flow.values + o2.relative_time_of_flow.values) / 2
xs, ys = smooth(np.r_[0, o1.rubber_pct], np.r_[1, mean], x1=1.2)
ax.plot(xs, ys, color=INSTR["O1"]["color"], lw=1.3)
mark(ax, o1.rubber_pct, o1.relative_time_of_flow, "O1", label=T("Herschel and Bulkley, Ostwald No. 1"))
mark(ax, o2.rubber_pct, o2.relative_time_of_flow, "O2", label=T("Herschel and Bulkley, Ostwald No. 2"))
ax.set(xlim=(-0.03, 1.23), ylim=(0, 64), xlabel=T("Concentration (per cent)"), ylabel=T("Relative time of flow"))
ax.legend(loc="upper left", handlelength=2.2)
save(fig, "fig1")
