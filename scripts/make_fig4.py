import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import numpy as np, pandas as pd
from hbstyle import *
apply_style()

# Methods:
# 1. Points digitised from the printed Fig. 4 (yield shear value f of each solution in each of the four viscometers); the values are not tabulated in the paper.
# 2. Curves: monotone cubic curves through the origin and the points of each viscometer.
d = pd.read_csv(DATA / "fig4_yield_shear_value_DIGITISED.csv")
fig, ax = plt.subplots(figsize=FIGSIZE)
for v in ["O1", "O2", "B3", "B2"]:
    g = d[d.viscometer == v]
    xs, ys = smooth(np.r_[0, g.conc_pct], np.r_[0, g.f_dyn_per_cm2])
    ax.plot(xs, ys, color=INSTR[v]["color"], lw=1.2)
    mark(ax, g.conc_pct, g.f_dyn_per_cm2, v)
ax.set(xlim=(-0.03, 1.25), ylim=(0, 245), xlabel=T("Concentration (per cent)"), ylabel=T("Yield shear value, $f$ (dynes per sq. cm.)"))
ax.legend(loc="upper left")
save(fig, "fig4")
