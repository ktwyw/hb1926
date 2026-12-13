"""Worked Solutions for Chapter 02: Dryden's Footnote and the (L/d)^(n-1) Geometry Factor."""
from __future__ import annotations

from lessons._preamble import BOOTSTRAP_CELL, code, md

CELLS: list[tuple[str, str]] = [
    md(
        r"""
# Chapter 2 — Worked Solutions: Dryden's Footnote and Multi-Capillary Power-Law Scaling

> **Back to chapter:** [2. Dryden's Footnote: The Constitutive Law Behind $q = k P^n$](../notebooks/02_dryden_footnote.ipynb)

Complete solutions, programmatic verification, and plots for Chapter 2:

1. **Direct raw-data power-law consistency fit on `B3` ($0.693\%$) vs `B2` ($0.692\%$)** removing both $(L/d)^{n-1}$ geometry bias and the $\Delta c = 0.001\%$ concentration difference.
2. **Short extrusion die ($L/d = 10$) vs long capillary viscometer ($L/d = 211.9$) bias** for a strongly shear-thinning polymer ($n = 2.5, m = 0.40$).
"""
    ),
    code(BOOTSTRAP_CELL),
    code(
        r"""
# Exercise 1: Direct raw-data power-law fit on B3 (0.693%) and B2 (0.692%) with common exponent m = 1/1.23
visc = hb1926.load_viscometers()
t3 = hb1926.load_table3(as_dataframe=True)
t4 = hb1926.load_table4(as_dataframe=True)

m_common = 1.0 / 1.23
fit_b3 = hb1926.fit_herschel_bulkley_capillary(
    t3[(t3["viscometer"] == "B3") & np.isclose(t3["conc_pct"], 0.693)]["P_g_per_cm2"],
    t3[(t3["viscometer"] == "B3") & np.isclose(t3["conc_pct"], 0.693)]["q_cm3_per_s"],
    float(visc["B3"]["d_cm"]),
    float(visc["B3"]["l_cm"]),
    fix_tau_y_pa=0.0,
)
fit_b2 = hb1926.fit_herschel_bulkley_capillary(
    t3[(t3["viscometer"] == "B2") & np.isclose(t3["conc_pct"], 0.692)]["P_g_per_cm2"],
    t3[(t3["viscometer"] == "B2") & np.isclose(t3["conc_pct"], 0.692)]["q_cm3_per_s"],
    float(visc["B2"]["d_cm"]),
    float(visc["B2"]["l_cm"]),
    fix_tau_y_pa=0.0,
)

# Concentration sensitivity d(ln K_PL)/dc from B3 series across [0.599, 0.800]
b3_k_vals, b3_c_vals = [], []
for _, r in t4[(t4["viscometer"] == "B3") & (t4["conc_pct"] <= 0.81)].iterrows():
    dp = hb1926.dryden_power_law_parameters(
        float(r["I"]), float(r["n"]), float(visc["B3"]["d_cm"]), float(visc["B3"]["l_cm"]),
        d4_over_l_cm3=float(visc["B3"]["d4_over_l_cm3_printed"])
    )
    b3_c_vals.append(float(r["conc_pct"]))
    b3_k_vals.append(float(dp["K_PL_pa_s_m"]))

dlnk_dc, _ = np.polyfit(b3_c_vals, np.log(b3_k_vals), 1)
# Evaluate exact K_PL from raw data at fixed m = 1/1.23
def _raw_kpl_fixed_m(vc: str, conc: float) -> float:
    sub = t3[(t3["viscometer"] == vc) & np.isclose(t3["conc_pct"], conc)]
    dv, lv = float(visc[vc]["d_cm"]), float(visc[vc]["l_cm"])
    tw = np.asarray(hb1926.wall_shear_stress_pa(sub["P_g_per_cm2"], dv, lv, g=hb1926.G_STD), dtype=float)
    wr = hb1926.weissenberg_rabinowitsch_shear_rate(
        sub["P_g_per_cm2"], sub["q_cm3_per_s"], dv, n_1926=1.23, method="analytical"
    )
    gd = np.asarray(wr["gamma_dot_wall_s"], dtype=float)
    return float(np.exp(np.mean(np.log(tw) - m_common * np.log(gd))))

k_b3_raw = _raw_kpl_fixed_m("B3", 0.693)
k_b2_raw = _raw_kpl_fixed_m("B2", 0.692) * float(np.exp(dlnk_dc * (0.693 - 0.692)))
residual_gap_pct = 100.0 * abs(k_b2_raw - k_b3_raw) / k_b3_raw
print(
    f"Raw-data K_PL at c = 0.693% (m = 1/1.23): B3 = {k_b3_raw:.5f} Pa*s^m, "
    f"B2 (conc-adjusted) = {k_b2_raw:.5f} Pa*s^m (residual gap = {residual_gap_pct:.2f}%)"
)
assert residual_gap_pct < 3.0
"""
    ),
    code(
        r"""
# Exercise 2: Extrusion die (L/d = 10) vs Bingham No. 2 (L/d = 211.9) for n = 2.5 (m = 0.40)
n_poly, m_poly, k_poly_si = 2.5, 0.40, 12.0  # Pa*s^0.4
d_short_cm, l_short_cm = 0.10, 1.0           # L/d = 10.0
d_long_cm = float(visc["B2"]["d_cm"])        # 0.0689 cm
l_long_cm = float(visc["B2"]["l_cm"])        # 14.6 cm (L/d = 211.9013)

ratio_analytic = ((l_long_cm / d_long_cm) / (l_short_cm / d_short_cm)) ** (n_poly - 1.0)

p_test_gf = 200.0
p_test_pa = hb1926.gf_cm2_to_pa(p_test_gf, g=hb1926.G_STD)
q_short_cm3 = hb1926.m3_s_to_cm3_s(
    hb1926.herschel_bulkley_capillary_flow(p_test_pa, 0.0, k_poly_si, m_poly, 0.5e-2 * d_short_cm, 1e-2 * l_short_cm)
)
q_long_cm3 = hb1926.m3_s_to_cm3_s(
    hb1926.herschel_bulkley_capillary_flow(p_test_pa, 0.0, k_poly_si, m_poly, 0.5e-2 * d_long_cm, 1e-2 * l_long_cm)
)
i_short = hb1926.hb1926_empirical_I(p_test_gf, q_short_cm3, n_poly, (d_short_cm ** 4) / l_short_cm)
i_long = hb1926.hb1926_empirical_I(p_test_gf, q_long_cm3, n_poly, (d_long_cm ** 4) / l_long_cm)
ratio_sim = float(i_long / i_short)

print(f"Predicted I_long / I_short = {ratio_analytic:.4f}; simulated = {ratio_sim:.4f} (~97.6x spurious shift)")
assert np.isclose(ratio_sim, ratio_analytic, rtol=1e-13)
assert ratio_sim > 95.0

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.2, 3.6))
bars = ["1926 Table IV $I$", "Table IV Dryden $K_{\\mathrm{PL}}$", "Raw-data $K_{\\mathrm{PL}}$ ($0.693\\%$)"]
gaps = [13.70, 3.39, residual_gap_pct]
ax1.bar(bars, gaps, color=[COLORS["cobalt"], COLORS["vermilion"], COLORS["crimson"]], width=0.55)
ax1.set_ylabel("B2 vs B3 discrepancy (%)")
ax1.set_title("(a) Progressive collapse at $c \\approx 0.69\\%$")
ax1.tick_params(axis="x", labelsize=7.8)

n_grid = np.linspace(1.0, 2.6, 150)
ld_ratio = (l_long_cm / d_long_cm) / (l_short_cm / d_short_cm)
ax2.plot(n_grid, ld_ratio ** (n_grid - 1.0), color=COLORS["crimson"], lw=1.6, label=r"$L/d = 211.9$ vs $10$")
ax2.plot(n_grid, (211.9013 / 98.2318) ** (n_grid - 1.0), color=COLORS["cobalt"], lw=1.6, ls="--", label="B2 vs B3 ($2.16\\times$)")
ax2.set_yscale("log")
ax2.set_xlabel("1926 exponent $n = 1 / m$")
ax2.set_ylabel(r"Spurious ratio $I_2 / I_1 = [(L_2/d_2)/(L_1/d_1)]^{n-1}$")
ax2.set_title("(b) Aspect-ratio inflation of empirical $I$")
ax2.legend(loc="upper left")

fig.tight_layout()
plt.show()
"""
    ),
]
