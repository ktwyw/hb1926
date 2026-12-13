import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import numpy as np
from hbstyle import *
apply_style()

# Methods:
# 1. Schematic redrawn from Fig. 1 of the authors' closure to the ASTM discussion (Proc. ASTM 26, Part II, p. 631, 1926).
# 2. The curves are hand-shaped sketches with the letters of the original; they carry no data.
# 3. Panels (a)-(c): flow against pressure; panel (d): logarithm of flow against logarithm of pressure.
L = {
    "en": ("Flow (c.c. per sec.)", "Pressure (g. per sq. cm.)", "Log flow", "Log pressure"),
    "zh": ("流量（cm³/s）", "压力（g/cm²）", "流量的对数", "压力的对数"),
    "ru": ("Расход, см³/с", "Давление, г/см²", "lg расхода", "lg давления"),
    "kk": ("Шығын, см³/с", "Қысым, г/см²", "Шығынның логарифмі", "Қысымның логарифмі"),
}[LANG]

fig = plt.figure(figsize=(FIGSIZE[0], 5.4))
gs = fig.add_gridspec(3, 2, hspace=0.45, wspace=0.12)
axa, axb = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1])
axc, axd = fig.add_subplot(gs[1, :]), fig.add_subplot(gs[2, :])
k = dict(color=INK, lw=1.3); dk = dict(color=INK, lw=1.0, ls=(0, (3, 2)))
def lab(ax, x, y, s, **kw):
    ax.text(x, y, s, fontsize=8, ha=kw.pop("ha", "center"), va=kw.pop("va", "center"), **kw)

# (a): viscous OA; plastic E-D-C-B with BC prolonged to F; H-G with a curved middle
axa.plot([0, 0.24], [0, 0.88], **k); lab(axa, 0.29, 0.86, "A")
xe = np.linspace(0.08, 0.75, 100); ye = 0.35 * ((xe - 0.08) / 0.67) ** 1.8
axa.plot(xe[xe < 0.42], ye[xe < 0.42], **dk); axa.plot(xe[xe >= 0.42], ye[xe >= 0.42], **k)
axa.plot([0.75, 1.02], [0.35, 0.73], **k); axa.plot([0.50, 0.75], [0.0, 0.35], **dk)
lab(axa, 1.06, 0.78, "B"); lab(axa, 0.71, 0.42, "C"); lab(axa, 0.38, 0.17, "D"); lab(axa, 0.08, 0.06, "E"); lab(axa, 0.56, 0.05, "F")
xg = np.linspace(1.10, 1.75, 100); yg = 0.12 + 0.08 * (xg - 1.10) + 0.9 * np.clip(xg - 1.38, 0, None) ** 1.5
axa.plot(xg, yg, **k); lab(axa, 1.05, 0.12, "H"); lab(axa, 1.79, 0.38, "G")
lab(axa, 0.0, -0.07, "O"); lab(axa, 0.06, 0.93, "(a)", ha="left")

# (b): starting at E, an inflected curve with a plateau D
xb = np.linspace(0.08, 1.75, 200)
yb = 0.17 * np.tanh(7 * (xb - 0.32)) + 0.17 + 0.55 * np.clip(xb - 0.95, 0, None) ** 1.5
yb -= yb[0]; axb.plot(xb, yb, **k)
lab(axb, 0.05, 0.05, "E"); lab(axb, 0.95, 0.42, "D"); lab(axb, 0.0, -0.07, "O"); lab(axb, 0.06, 0.93, "(b)", ha="left")

# (c): J-I through the origin; L-M-Q-S with MN prolonged to the axis
xj = np.linspace(0, 1.0, 100); yj = 0.9 * xj ** 1.9
axc.plot(xj[xj > 0.25], yj[xj > 0.25], **k); axc.plot(xj[xj <= 0.25], yj[xj <= 0.25], **dk)
lab(axc, 0.27, 0.13, "J"); lab(axc, 1.02, 0.95, "I")
xl = np.linspace(1.35, 2.75, 200); yl = 0.62 * (np.clip(xl - 1.35, 0, None) / 1.4) ** 1.6
xm = 2.35; slope = np.gradient(yl, xl)[np.argmin(abs(xl - xm))]; ym = yl[np.argmin(abs(xl - xm))]
xn = xm - ym / slope
axc.plot(xl[xl > 1.85], yl[xl > 1.85], **k); axc.plot(xl[xl <= 1.85], yl[xl <= 1.85], **dk); axc.plot([xn, xm], [0, ym], **dk)
lab(axc, 1.33, 0.06, "S"); lab(axc, 1.86, 0.20, "Q"); lab(axc, xm + 0.06, ym - 0.06, "M"); lab(axc, xn + 0.07, 0.07, "N"); lab(axc, 2.79, 0.66, "L")
lab(axc, 0.0, -0.10, "O"); lab(axc, 0.06, 1.0, "(c)", ha="left")

# (d): log-log: AO at 45 deg, IJ steeper (Eq. 4), LQ curved (Eq. 6), L'Q' straight
axd.plot([0.1, 0.9], [0.0, 0.8], **k); lab(axd, 0.07, -0.05, "O"); lab(axd, 0.92, 0.85, "A")
axd.plot([1.15, 1.45], [0.0, 0.8], **k); lab(axd, 1.12, 0.02, "J"); lab(axd, 1.48, 0.85, "I")
axd.plot([1.75, 2.45], [0.02, 0.8], **dk); lab(axd, 1.72, 0.04, r"Q$^\prime$"); lab(axd, 2.49, 0.85, r"L$^\prime$")
yq = np.linspace(0.02, 0.8, 100); xq = 2.62 + 0.12 * (yq / 0.8) ** 0.5 + 0.08 * yq; axd.plot(xq, yq, **k)
lab(axd, 2.66, 0.02, "Q", ha="left"); lab(axd, 2.86, 0.85, "L"); lab(axd, 0.06, 0.88, "(d)", ha="left")

for ax, xl_, yl_ in ((axa, (0, 1.9), (0, 1.0)), (axb, (0, 1.9), (0, 1.0)), (axc, (0, 2.95), (0, 1.08)), (axd, (0, 3.0), (0, 0.95))):
    ax.set(xlim=xl_, ylim=yl_, xticks=[], yticks=[]); ax.grid(False)
    ax.tick_params(which="both", length=0)
axa.set_ylabel(L[0]); axc.set_ylabel(L[0]); axc.set_xlabel(L[1]); axd.set_ylabel(L[2]); axd.set_xlabel(L[3])
save(fig, "disc_fig1")
