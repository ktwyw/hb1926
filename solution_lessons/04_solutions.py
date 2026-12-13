"""Worked Solutions for Chapter 04: Apparent Bingham Intercept, Buckingham-Reiner Bias & Gravity Metrology."""
from __future__ import annotations

from lessons._preamble import BOOTSTRAP_CELL, code, md, nav_header

CELLS: list[tuple[str, str]] = [
    md(
        nav_header(4, is_solution=True)
        + r"""

# Chapter 4 — Worked Solutions: Bingham Tangent Artefacts, Buckingham–Reiner Bias, and CGS Gravity Metrology

Complete derivations, code, assertions, and plots for all three Chapter 4 exercises:

1. **Analytical proof that a yield-free power-law fluid ($q = k P^n, n > 1$) exhibits a spurious Bingham intercept $p_{\mathrm{tan}} = \frac{n - 1}{n} P_0$ and apparent yield stress $f_{\mathrm{tan}} = \frac{n - 1}{n}\tau_w(P_0)$**, tested across Table III (`B3` and `B2`).
2. **Finite-pressure Buckingham–Reiner tangent error** in apparent yield stress and plastic viscosity at $\tau_w / \tau_y = 2.5$ ($\xi = 0.4$).
3. **Metrological comparison of `G_HB1926 = 981.0 cm/s²` vs `G_STD = 980.665 cm/s²`** on $(f, S, R = OE / OF)$.
"""
    ),
    code(BOOTSTRAP_CELL),
    md(
        r"""
## Exercise 1 Solution: Exact Spurious Bingham Intercept of a Yield-Free Power-Law Fluid

For $q(P) = k P^n$ ($K = 0, n > 1$), the tangent line at operating pressure $P_0$ has slope $q'(P_0) = n k P_0^{n-1}$:

$$
q_{\mathrm{tan}}(P) = k P_0^n + n k P_0^{n - 1}(P - P_0).
$$

Setting $q_{\mathrm{tan}}(p_{\mathrm{tan}}) = 0$ immediately yields

$$
p_{\mathrm{tan}} = P_0\left(1 - \frac{1}{n}\right) = \frac{n - 1}{n}\,P_0 \qquad \Longrightarrow \qquad f_{\mathrm{tan}} = \frac{n - 1}{n}\,\tau_w(P_0).
$$

Thus even when the true yield stress is identically zero, Bingham's graphical tangent produces an apparent yield stress proportional to the upper operating stress $\tau_w(P_0)$ of each capillary.
"""
    ),
    code(
        r"""
visc = hb1926.load_viscometers()
t3 = hb1926.load_table3(as_dataframe=True)
t4 = hb1926.load_table4(as_dataframe=True)

tan_rows = []
for _, r4 in t4[t4["viscometer"].isin(["B3", "B2"])].iterrows():
    v, c, n_val, k_val = str(r4["viscometer"]), float(r4["conc_pct"]), float(r4["n"]), float(r4["K_g_per_cm2"])
    sub = t3[(t3["viscometer"] == v) & np.isclose(t3["conc_pct"], c)]
    dv, lv = float(visc[v]["d_cm"]), float(visc[v]["l_cm"])
    bf_1926 = hb1926.bingham_high_pressure_fit(sub["P_g_per_cm2"], sub["q_cm3_per_s"], dv, lv, n_top=4, g=hb1926.G_HB1926)
    bf_std = hb1926.bingham_high_pressure_fit(sub["P_g_per_cm2"], sub["q_cm3_per_s"], dv, lv, n_top=4, g=hb1926.G_STD)

    # Exercise 3 verification: p_intercept (hence R = K / p_intercept) is strictly g-invariant, while f and S scale as G_HB1926 / G_STD
    assert np.isclose(bf_1926["p_intercept_gf_cm2"], bf_std["p_intercept_gf_cm2"], rtol=1e-15)
    assert np.isclose(bf_1926["f_pa"] / bf_std["f_pa"], hb1926.G_HB1926 / hb1926.G_STD, rtol=1e-14)
    assert np.isclose(bf_1926["S_pa_s"] / bf_std["S_pa_s"], hb1926.G_HB1926 / hb1926.G_STD, rtol=1e-14)

    p_top4_mean = float(sub.nlargest(4, "P_g_per_cm2")["P_g_per_cm2"].mean())
    p_tan_pred = k_val + ((n_val - 1.0) / n_val) * (p_top4_mean - k_val)
    f_pred_pa = float(hb1926.wall_shear_stress_dyn_cm2(p_tan_pred, dv, lv, g=hb1926.G_HB1926)) * 0.1
    tan_rows.append(
        {
            "Series": f"{v} {c:.3f}%",
            "viscometer": v,
            "P0_top4 (gf/cm^2)": round(p_top4_mean, 1),
            "f_top4_OLS (Pa)": round(bf_1926["f_pa"], 2),
            "f_tangent_theory (Pa)": round(f_pred_pa, 2),
            "Rel. diff (%)": round(100.0 * (f_pred_pa / bf_1926["f_pa"] - 1.0), 2),
        }
    )

df_tan = pd.DataFrame(tan_rows)
med_err = float(np.median(np.abs(df_tan["Rel. diff (%)"])))
grav_shift_pct = 100.0 * (hb1926.G_HB1926 / hb1926.G_STD - 1.0)
print(f"Median difference between power-law tangent formula and top-4 Bingham fit across all 10 series: {med_err:.2f}%")
print(f"Gravity convention shift G_HB1926 / G_STD on f and S: +{grav_shift_pct:.4f}% (0.0000% on R = OE/OF)")
assert med_err < 8.0
assert np.isclose(grav_shift_pct, 0.03416049, rtol=1e-5)
df_tan.set_index("Series")
"""
    ),
    code(
        r"""
# Exercise 2: Finite-pressure Buckingham-Reiner tangent error at tau_w / tau_y = 2.5 (xi = 0.4)
xi_op = 0.4
r_ratio = float(hb1926.buckingham_reiner_tangent_ratio(xi_op))
of_over_oe = 1.0 / r_ratio
# wrt tau_w is C * (1 - tau_y^4 / tau_w^4) = C * (1 - xi^4), so apparent stiffness S_tan = eta_p / (1 - xi^4)
stiffness_over_etap = 1.0 / (1.0 - (xi_op ** 4))

tau_y_ref, etap_ref, rad_ref, len_ref = 5.0, 0.25, 1.0e-3, 0.10
dp_op = (2.0 * len_ref / rad_ref) * (tau_y_ref / xi_op)
eps = 1.0e-4 * dp_op
q0 = float(hb1926.buckingham_reiner_flow(dp_op, tau_y_ref, etap_ref, rad_ref, len_ref))
dq_ddp = (
    float(hb1926.buckingham_reiner_flow(dp_op + eps, tau_y_ref, etap_ref, rad_ref, len_ref))
    - float(hb1926.buckingham_reiner_flow(dp_op - eps, tau_y_ref, etap_ref, rad_ref, len_ref))
) / (2.0 * eps)
dp_int_num = dp_op - q0 / dq_ddp
dp_yield = (2.0 * len_ref / rad_ref) * tau_y_ref
s_tan_num = (np.pi * (rad_ref ** 4)) / (8.0 * len_ref * dq_ddp)

assert np.isclose(dp_int_num / dp_yield, of_over_oe, rtol=1e-10)
assert np.isclose(s_tan_num / etap_ref, stiffness_over_etap, rtol=1e-10)

print(
    f"At tau_w/tau_y = 2.5 (xi = 0.4): apparent f / tau_y = {of_over_oe:.4f} (+{100*(of_over_oe-1):.2f}% overestimate), "
    f"apparent S / eta_p = {stiffness_over_etap:.4f} (+{100*(stiffness_over_etap-1):.2f}% overestimate)"
)

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.2, 3.6))
for v in ("B3", "B2"):
    sub = df_tan[df_tan["viscometer"] == v]
    mark_viscometer(ax1, sub["f_tangent_theory (Pa)"], sub["f_top4_OLS (Pa)"], v)
ax1.plot([0, 25], [0, 25], ls="--", color=INK2, lw=1.0, label="1:1 identity")
ax1.set_xlim(0, 25)
ax1.set_ylim(0, 25)
ax1.set_xlabel(r"Power-law tangent prediction $f_{\mathrm{tan}}$ ($\mathrm{Pa}$)")
ax1.set_ylabel(r"Measured top-4 Bingham $f$ ($\mathrm{Pa}$)")
ax1.set_title("(a) Spurious Bingham $f$ predicted from $(n, P_0)$")
ax1.legend(loc="upper left", fontsize=7.8)

alpha_grid = np.linspace(1.25, 10.0, 200)
xi_grid = 1.0 / alpha_grid
ax2.plot(
    alpha_grid,
    1.0 / hb1926.buckingham_reiner_tangent_ratio(xi_grid),
    color=COLORS["carmine"],
    lw=1.6,
    label=r"Apparent yield ratio $f / \tau_y \to 4/3$",
)
ax2.plot(
    alpha_grid,
    1.0 / (1.0 - xi_grid ** 4),
    color=COLORS["cobalt"],
    lw=1.6,
    ls="--",
    label=r"Apparent viscosity ratio $S / \eta_p \to 1$",
)
ax2.axhline(4.0 / 3.0, color=COLORS["carmine"], ls=":", lw=0.9)
ax2.axhline(1.0, color=INK, ls=":", lw=0.9)
ax2.set_xlabel(r"Operating wall-stress ratio $\tau_w / \tau_y$")
ax2.set_ylabel("Ratio of graphical Bingham estimate to true value")
ax2.set_title("(b) Finite-pressure Buckingham–Reiner bias")
ax2.legend(loc="upper right", fontsize=7.6)

fig.tight_layout()
plt.show()
"""
    ),
]
