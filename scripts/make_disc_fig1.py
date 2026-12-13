import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import numpy as np
from hbstyle import *
apply_style()

# Methods:
# 1. Schematic redrawn from Fig. 1 of the authors' closure to the ASTM discussion (Proc. ASTM 26, Part II, p. 631, 1926).
# 2. Panels (a)-(c): rate of flow against pressure, preserving 0 < OE < OF (R = OE/OF in (0, 1)).
# 3. Panel (d): logarithm of flow against logarithm of pressure, with LQ computed directly from Eq. 6 (q = k(P - K)^n, K > 0) so LQ is convex upward and approaches the slope n of L'Q' at high pressure.
L = {
    "en": ("Flow (c.c. per sec.)", "Pressure (g. per sq. cm.)", "Log flow (c.c. per sec.)", "Log pressure (g. per sq. cm.)"),
    "zh": ("流量（cm³/s）", "压力（g/cm²）", "流量对数（cm³/s）", "压力对数（g/cm²）"),
    "ru": ("Расход, см³/с", "Давление, г/см²", "log расхода (см³/с)", "log давления (г/см²)"),
    "kk": ("Шығын, см³/с", "Қысым, г/см²", "Шығын логарифмі (см³/с)", "Қысым логарифмі (г/см²)"),
}[LANG]

fig = plt.figure(figsize=(FIGSIZE[0], 5.45))
gs = fig.add_gridspec(3, 2, hspace=0.44, wspace=0.14)
axa, axb = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1])
axc, axd = fig.add_subplot(gs[1, :]), fig.add_subplot(gs[2, :])
k = dict(color=INK, lw=1.3)
dk = dict(color=INK, lw=1.0, ls=(0, (3, 2)))

def lab(ax, x, y, s, **kw):
    ax.text(x, y, s, fontsize=8, ha=kw.pop("ha", "center"), va=kw.pop("va", "center"), **kw)

# (a): viscous OA through origin; plastic E-D-C-B starting at OE > 0 with straight upper BC prolonged to F (0 < OE < OF); curve H-G
axa.plot([0, 0.34], [0, 0.88], **k)
lab(axa, 0.41, 0.87, "A")
x_e, x_c, y_c, x_b, y_b = 0.22, 0.78, 0.36, 1.06, 0.78
slope_bc = (y_b - y_c) / (x_b - x_c)         # 1.50
x_f = x_c - y_c / slope_bc                   # 0.54 (R = OE / OF = 0.22 / 0.54 = 0.41)
# Smooth C^1 transition from (x_e, 0) to (x_c, y_c) matching slope_bc at C
u = np.linspace(0.0, 1.0, 120)
xe = x_e + (x_c - x_e) * u
# y(u) = y_c * ((1 - alpha) * u^2 + alpha * u^3) with y'(1)/(x_c - x_e) = slope_bc
# Wait: y'(1) = y_c * (2 + alpha); we want y_c * (2 + alpha) = slope_bc * (x_c - x_e) = 1.50 * 0.56 = 0.84 -> 2 + alpha = 2.333 -> alpha = 1/3
ye = y_c * ((2.0 / 3.0) * (u ** 2) + (1.0 / 3.0) * (u ** 3))
axa.plot(xe[xe <= 0.48], ye[xe <= 0.48], **dk)
axa.plot(xe[xe >= 0.48], ye[xe >= 0.48], **k)
axa.plot([x_c, x_b], [y_c, y_b], **k)
axa.plot([x_f, x_c], [0.0, y_c], **dk)
lab(axa, 1.10, 0.82, "B")
lab(axa, 0.72, 0.41, "C")
lab(axa, 0.43, 0.14, "D")
lab(axa, x_e - 0.02, 0.07, "E")
lab(axa, x_f + 0.11, 0.06, "F")

xg = np.linspace(1.12, 1.78, 120)
yg = 0.11 + 0.09 * (xg - 1.12) + 0.95 * np.clip(xg - 1.38, 0, None) ** 1.45
axa.plot(xg, yg, **k)
lab(axa, 1.06, 0.11, "H")
lab(axa, 1.85, 0.45, "G")
lab(axa, 0.0, -0.07, "O")
lab(axa, 0.06, 0.92, "(a)", ha="left")

# (b): starting at OE > 0, an inflected curve with plateau D
xb = np.linspace(0.24, 1.76, 200)
yb = 0.16 * np.tanh(7.5 * (xb - 0.48)) + 0.16 + 0.62 * np.clip(xb - 1.05, 0, None) ** 1.45
yb -= yb[0]
axb.plot(xb, yb, **k)
lab(axb, 0.21, 0.07, "E")
lab(axb, 0.98, 0.39, "D")
lab(axb, 0.0, -0.07, "O")
lab(axb, 0.06, 0.92, "(b)", ha="left")

# (c): J-I power law through origin; S-Q-M-L shifted power law with upper tangent prolonged to N
xj = np.linspace(0.0, 1.02, 120)
yj = 0.88 * (xj ** 1.85)
axc.plot(xj[xj >= 0.26], yj[xj >= 0.26], **k)
axc.plot(xj[xj <= 0.26], yj[xj <= 0.26], **dk)
lab(axc, 0.27, 0.15, "J")
lab(axc, 1.05, 0.95, "I")

xl = np.linspace(1.30, 2.75, 220)
yl = 0.66 * ((xl - 1.30) / 1.45) ** 1.65
xm = 2.38
idx_m = int(np.argmin(np.abs(xl - xm)))
ym = float(yl[idx_m])
slope_m = float(np.gradient(yl, xl)[idx_m])
xn = xm - ym / slope_m
axc.plot(xl[xl >= 1.82], yl[xl >= 1.82], **k)
axc.plot(xl[xl <= 1.82], yl[xl <= 1.82], **dk)
axc.plot([xn, xm], [0.0, ym], **dk)
lab(axc, 1.27, 0.07, "S")
lab(axc, 1.81, 0.23, "Q")
lab(axc, xm + 0.07, ym - 0.05, "M")
lab(axc, xn + 0.12, 0.06, "N", ha="left")
lab(axc, 2.80, 0.70, "L")
lab(axc, 0.0, -0.10, "O")
lab(axc, 0.06, 0.98, "(c)", ha="left")

# (d): log-log diagram:
# - OA: 45-deg Newtonian line (visual 45 deg compensated for panel aspect ratio)
# - JI: steeper straight line (Eq. 4, slope n > 1, K = 0)
# - Q'L': straight dashed line of log q vs log(P - K) with the same slope n
# - QL: exact convex-upward curve of log q vs log P from Eq. 6 (q = k(P - K)^n, K > 0)
# Panel (d) physical size is ~3.5 in wide by ~1.35 in tall; choose data limits (0, 3.0) x (0, 1.15) so dx=dy gives ~45 deg visually!
axd.plot([0.12, 0.96], [0.02, 0.86], **k)
lab(axd, 0.07, 0.06, "O")
lab(axd, 0.99, 0.93, "A")

n_schem = 1.75
y_line = np.array([0.02, 0.86])
x_ji = 1.08 + (y_line - 0.02) / n_schem
axd.plot(x_ji, y_line, **k)
lab(axd, x_ji[0] - 0.05, 0.06, "J")
lab(axd, x_ji[1] + 0.03, 0.93, "I")

# Exact Eq. 6 pair: dashed L'Q' has the same slope n_schem against log(P - K); solid LQ is convex upward against log P
yq = np.linspace(0.02, 0.86, 200)
du = (yq - 0.02) / n_schem
x_qp_lp = 1.66 + du
axd.plot(x_qp_lp, yq, **dk)
lab(axd, x_qp_lp[0] - 0.06, 0.07, r"Q$^\prime$")
lab(axd, x_qp_lp[-1] + 0.03, 0.93, r"L$^\prime$")

# Exact log10(P) = log10((P - K) + K) = log10(10^du + kappa): convex upward (steep at Q, approaching slope n_schem at L)
kappa = 1.8
xq = 2.18 + np.log10(10.0 ** du + kappa)
axd.plot(xq, yq, **k)
lab(axd, xq[0] + 0.06, 0.06, "Q")
lab(axd, xq[-1] + 0.05, 0.91, "L")
lab(axd, 0.06, 1.02, "(d)", ha="left")

for ax, xl_, yl_ in (
    (axa, (0, 1.96), (0, 1.02)),
    (axb, (0, 1.96), (0, 1.02)),
    (axc, (0, 2.95), (0, 1.08)),
    (axd, (0, 3.02), (0, 1.12)),
):
    ax.set(xlim=xl_, ylim=yl_, xticks=[], yticks=[])
    ax.grid(False)
    ax.tick_params(which="both", length=0)

axa.set_ylabel(L[0])
axc.set_ylabel(L[0])
axc.set_xlabel(L[1])
axd.set_ylabel(L[2])
axd.set_xlabel(L[3])
save(fig, "disc_fig1")
