import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import numpy as np, pandas as pd
from hbstyle import *
apply_style()

# Methods:
# 1. Points digitised from the printed Fig. 5: stiffness S (right axis) and mobility 1/S (left axis) of each solution in each viscometer; the values are not tabulated.
# 2. Points hidden behind other markers in the print are left out (stiffness of Ostwald No. 2 at 0.401 per cent and mobility at 0.993 per cent; Bingham No. 3 stiffness at 1.107 per cent).
# 3. Mobility: monotone cubic curves through the points of each viscometer.
# 4. Stiffness: least-squares straight line through the origin for each viscometer (the text reports an approximately linear relation).
d = pd.read_csv(DATA / "fig5_stiffness_mobility_DIGITISED.csv")
fig, ax = plt.subplots(figsize=FIGSIZE); ax2 = ax.twinx()
for v in ["O1", "O2", "B3", "B2"]:
    m = d[(d.viscometer == v) & d.quantity.str.startswith("mobility")]
    s = d[(d.viscometer == v) & d.quantity.str.startswith("stiffness")]
    xs, ys = smooth(m.conc_pct, m.value); ax.plot(xs, ys, color=INSTR[v]["color"], lw=1.1)
    mark(ax, m.conc_pct, m.value, v)
    k = np.sum(s.conc_pct * s.value / 1000) / np.sum(s.conc_pct ** 2); cc = np.array([0, 1.22]); ax2.plot(cc, k * cc, color=INSTR[v]["color"], lw=1.1, ls=(0, (4, 1.6)))
    mark(ax2, s.conc_pct, s.value / 1000, v)
ax.set(xlim=(-0.03, 1.25), ylim=(0, 100), xlabel=T("Concentration (per cent)"), ylabel=T("Mobility, $1/S$ (sq. cm. per dyne-sec.)"))
ax2.set(ylim=(0, 0.10)); ax2.set_ylabel(T("Stiffness, $S$ (dyne-sec. per sq. cm.)"))
ax2.grid(False)
ax.text(0.25, 88, T("Mobility (full lines)"), fontsize=7.5, color=INK2)
ax.text(0.0, 46, T("Stiffness\n(dashed lines)"), fontsize=7.5, color=INK2, va="top")
h, l = ax.get_legend_handles_labels(); ax.legend(h, l, loc="center right", bbox_to_anchor=(1.0, 0.36))
save(fig, "fig5")
