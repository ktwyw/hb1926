import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import numpy as np, pandas as pd
from hbstyle import *
apply_style()

# Methods:
# 1. Points: the exponent n (right axis) and the constant I (left axis) of Table IV, for all four viscometers.
# 2. Line for n: least-squares straight line through all points.
# 3. Curve for I: least-squares fit of log I linear in concentration (an exponential curve), through all points.
t4 = pd.read_csv(DATA / "table4_constants.csv")
fig, ax = plt.subplots(figsize=FIGSIZE); ax2 = ax.twinx()
cc = np.linspace(0.15, 1.25, 200)
a, b = np.polyfit(t4.conc_pct, t4.n, 1); ax2.plot(cc, a * cc + b, color=INK2, lw=1.1, ls=(0, (4, 1.6)))
a2, b2 = np.polyfit(t4.conc_pct, np.log(t4.I), 1); ax.plot(cc, np.exp(a2 * cc + b2), color=INK2, lw=1.1)
for v in ["O1", "O2", "B3", "B2"]:
    g = t4[t4.viscometer == v]
    mark(ax, g.conc_pct, g.I, v); mark(ax2, g.conc_pct, g.n, v)
ax.set(xlim=(-0.03, 1.3), ylim=(0, 0.10), xlabel=T("Concentration (per cent)"), ylabel=r"$I=\dfrac{d^4}{L}\cdot\dfrac{(P-K)^n}{q}$")
ax2.set(ylim=(1.0, 1.55)); ax2.set_ylabel(T("Exponent, $n$")); ax2.grid(False)

# Place the n callout in the open band (x in [0.06, 0.54], y_right in [1.26, 1.33]) with a crisp leader to the dashed fit
x_target = 0.50
y_target = a * x_target + b
ax2.annotate(
    T("Exponent $n$\n(dashed line)"),
    xy=(x_target, y_target),
    xytext=(0.06, 1.30),
    fontsize=7.5,
    color=INK2,
    ha="left",
    va="center",
    arrowprops=dict(arrowstyle="-", lw=0.6, color=INK2, shrinkA=2, shrinkB=2),
)
ax.text(0.48, 0.015, T("$I$ (full line)"), fontsize=7.5, color=INK2)
ax.legend(loc="upper left")
save(fig, "fig7")
