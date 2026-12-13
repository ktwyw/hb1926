"""Worked Solutions for Chapter 05: Asymptotic K = ((a+3)/(a+2)) P_y and Multi-Capillary Yield Identifiability."""
from __future__ import annotations

from lessons._preamble import BOOTSTRAP_CELL, code, md

CELLS: list[tuple[str, str]] = [
    md(
        r"""
# Chapter 5 — Worked Solutions: Asymptotic Offset $K_{\mathrm{eff}}$ and Multi-Capillary Yield Identifiability

> **Back to chapter:** [5. Centenary Capstone: From the 1926 Empirical Pipe Formula to the Modern Herschel–Bulkley Law](../notebooks/05_herschel_bulkley_capillary_law.ipynb)

Complete solutions, assertions, and plots for Chapter 5:

1. **Synthetic verification of the evolving-plug offset relation $K_{\mathrm{eff}} \approx \frac{a + 3}{a + 2} P_y$** when fitting Herschel and Bulkley's empirical shifted power law $q = k(P - K)^n$ to an exact Herschel–Bulkley fluid in Bingham No. 2.
2. **Profile-likelihood / log-flow RMSE identifiability curve $\mathrm{RMSE}(\tau_y)$** comparing `B3` alone, `B2` alone, and `B3 + B2` jointly at $c \approx 1.00\%$.
"""
    ),
    code(BOOTSTRAP_CELL),
    code(
        r"""
# Exercise 1: Fit empirical q = k (P - K)^n to exact Herschel-Bulkley flow in Bingham No. 2
from scipy.optimize import minimize_scalar

visc = hb1926.load_viscometers()
d_b2, l_b2 = float(visc["B2"]["d_cm"]), float(visc["B2"]["l_cm"])
r_b2_m, l_b2_m = 0.5e-2 * d_b2, 1.0e-2 * l_b2

ty_true, khb_true, m_true = 1.50, 0.060, 0.75
a_true = 1.0 / m_true
py_true_gf = hb1926.pa_to_gf_cm2((2.0 * l_b2_m / r_b2_m) * ty_true, g=hb1926.G_STD)
k_asymp_pred = ((a_true + 3.0) / (a_true + 2.0)) * py_true_gf

p_syn_gf = np.linspace(120.0, 620.0, 12)
q_syn_cm3 = hb1926.m3_s_to_cm3_s(
    hb1926.herschel_bulkley_capillary_flow(
        hb1926.gf_cm2_to_pa(p_syn_gf, g=hb1926.G_STD), ty_true, khb_true, m_true, r_b2_m, l_b2_m
    )
)

d4l_b2 = float(visc["B2"]["d4_over_l_cm3_printed"])
res_k = minimize_scalar(
    lambda k_try: hb1926.fit_hb1926_loglog(p_syn_gf, q_syn_cm3, d4l_b2, K_gf_cm2=k_try)["rmse_log10_q"],
    bounds=(0.0, 0.95 * float(p_syn_gf.min())),
    method="bounded",
)
k_emp_best = float(res_k.x)
fit_best = hb1926.fit_hb1926_loglog(p_syn_gf, q_syn_cm3, d4l_b2, K_gf_cm2=k_emp_best)

print(
    f"True P_y = {py_true_gf:.2f} gf/cm^2; asymptotic ((a+3)/(a+2)) P_y = {k_asymp_pred:.2f} gf/cm^2; "
    f"empirical log-log straightener K = {k_emp_best:.2f} gf/cm^2 (n_fit = {fit_best['n']:.4f} vs 1/m = {a_true:.4f})"
)
assert k_emp_best > py_true_gf
assert abs(k_emp_best - k_asymp_pred) / k_asymp_pred < 0.02
"""
    ),
    code(
        r"""
# Exercise 2: Profile RMSE(tau_y) across trial yield stresses on c ≈ 1.00% (B3 alone, B2 alone, B3 + B2 joint)
t3 = hb1926.load_table3(as_dataframe=True)
sub_b3 = t3[(t3["viscometer"] == "B3") & np.isclose(t3["conc_pct"], 0.993)]
sub_b2 = t3[(t3["viscometer"] == "B2") & np.isclose(t3["conc_pct"], 1.004)]

ty_grid = np.linspace(0.0, 2.8, 36)
rmse_b3, rmse_b2, rmse_joint = [], [], []

p_j = np.r_[sub_b3["P_g_per_cm2"], sub_b2["P_g_per_cm2"]]
q_j = np.r_[sub_b3["q_cm3_per_s"], sub_b2["q_cm3_per_s"]]
d_j = np.r_[np.full(len(sub_b3), float(visc["B3"]["d_cm"])), np.full(len(sub_b2), float(visc["B2"]["d_cm"]))]
l_j = np.r_[np.full(len(sub_b3), float(visc["B3"]["l_cm"])), np.full(len(sub_b2), float(visc["B2"]["l_cm"]))]

for ty_val in ty_grid:
    rmse_b3.append(
        hb1926.fit_herschel_bulkley_capillary(
            sub_b3["P_g_per_cm2"], sub_b3["q_cm3_per_s"], float(visc["B3"]["d_cm"]), float(visc["B3"]["l_cm"]),
            fix_tau_y_pa=float(ty_val)
        )["rel_rmse_q_pct"]
    )
    rmse_b2.append(
        hb1926.fit_herschel_bulkley_capillary(
            sub_b2["P_g_per_cm2"], sub_b2["q_cm3_per_s"], float(visc["B2"]["d_cm"]), float(visc["B2"]["l_cm"]),
            fix_tau_y_pa=float(ty_val)
        )["rel_rmse_q_pct"]
    )
    rmse_joint.append(
        hb1926.fit_herschel_bulkley_capillary(p_j, q_j, d_j, l_j, fix_tau_y_pa=float(ty_val))["rel_rmse_q_pct"]
    )

best_ty_b2 = float(ty_grid[int(np.argmin(rmse_b2))])
print(f"B2 optimal yield stress at 1.004%: tau_y ≈ {best_ty_b2:.3f} Pa (RMSE = {min(rmse_b2):.2f}%)")
assert 1.3 < best_ty_b2 < 1.9

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.3, 3.6))
k_scan = np.linspace(0.0, 35.0, 140)
rmse_dec = [
    1000.0 * hb1926.fit_hb1926_loglog(p_syn_gf, q_syn_cm3, d4l_b2, K_gf_cm2=kt)["rmse_log10_q"] for kt in k_scan
]
ax1.plot(k_scan, rmse_dec, color=COLORS["cobalt"], lw=1.6, label=r"Log–log straightness error")
ax1.axvline(py_true_gf, color=INK2, ls=":", lw=1.1, label=f"True $P_y = {py_true_gf:.1f}$ gf/cm$^2$")
ax1.axvline(k_asymp_pred, color=COLORS["crimson"], ls="--", lw=1.2, label=f"$\\frac{{a+3}}{{a+2}}P_y = {k_asymp_pred:.1f}$ gf/cm$^2$")
ax1.plot([k_emp_best], [1000.0 * res_k.fun], "o", color=COLORS["crimson"], ms=5.5)
ax1.set_xlabel(r"Trial pressure offset $K$ ($\mathrm{gf/cm^2}$)")
ax1.set_ylabel(r"Straight-line residual $10^3\,\mathrm{RMSE}(\log_{10} q)$")
ax1.set_title(r"(a) Why empirical $K \approx \frac{a+3}{a+2}P_y > P_y$")
ax1.legend(loc="upper right", fontsize=7.4)

ax2.plot(ty_grid, rmse_b3, color=COLORS["crimson"], lw=1.4, label="B3 alone ($0.993\\%$, wide)")
ax2.plot(ty_grid, rmse_b2, color=COLORS["vermilion"], lw=1.5, ls="--", label="B2 alone ($1.004\\%$, narrow)")
ax2.plot(ty_grid, rmse_joint, color=INK, lw=1.5, label="Joint B3 + B2")
ax2.plot([best_ty_b2], [min(rmse_b2)], "o", color=COLORS["vermilion"], ms=5.5, label=f"B2 optimum ($\\tau_y \\approx {best_ty_b2:.1f}$ Pa)")
ax2.set_xlabel(r"Trial yield stress $\tau_y$ ($\mathrm{Pa}$)")
ax2.set_ylabel("Flow relative RMSE (%)")
ax2.set_title(r"(b) Yield-stress identifiability at $c \approx 1.00\%$")
ax2.legend(loc="upper left", fontsize=7.4)

fig.tight_layout()
plt.show()
"""
    ),
]
