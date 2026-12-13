"""Worked Solutions for Chapter 03: Weissenberg-Rabinowitsch, Mooney Slip Test & Model-Free Splines."""
from __future__ import annotations

from lessons._preamble import BOOTSTRAP_CELL, code, md, nav_header

CELLS: list[tuple[str, str]] = [
    md(
        nav_header(3, is_solution=True)
        + r"""

# Chapter 3 — Worked Solutions: Weissenberg–Rabinowitsch Correction, Mooney Wall-Slip Test, and Model-Free Differentiation

Complete solutions, assertions, and plots for all three Chapter 3 exercises:

1. **Magnitude of the non-Newtonian Rabinowitsch boost $25(b - 1)$** across all `113` Table III runs, comparing exact $b = n P / (P - K)$ against constant $b = n$.
2. **Mooney (1931) two-capillary wall-slip test** on `B3` vs `B2` at $c \approx 0.69\%$.
3. **Model-free `pchip` and `poly2` differentiation vs analytical Weissenberg–Rabinowitsch** across all 10 Bingham series.
"""
    ),
    code(BOOTSTRAP_CELL),
    code(
        r"""
# Exercises 1 & 3: Survey the Rabinowitsch boost AND model-free PCHIP/poly2 agreement across all 113 points
visc = hb1926.load_viscometers()
t3 = hb1926.load_table3(as_dataframe=True)
t4 = hb1926.load_table4(as_dataframe=True)

wr_survey = []
interior_pchip_errs = []
poly2_errs = []

for (v, c), grp in t3.groupby(["viscometer", "conc_pct"]):
    grp_s = grp.sort_values("P_g_per_cm2")
    r4 = t4[(t4["viscometer"] == v) & np.isclose(t4["conc_pct"], c)].iloc[0]
    dv = float(visc[v]["d_cm"])
    p_arr, q_arr = grp_s["P_g_per_cm2"].to_numpy(float), grp_s["q_cm3_per_s"].to_numpy(float)
    wr_ex = hb1926.weissenberg_rabinowitsch_shear_rate(
        p_arr, q_arr, dv, n_1926=float(r4["n"]), K_gf_cm2=float(r4["K_g_per_cm2"]), method="analytical"
    )
    wr_na = hb1926.weissenberg_rabinowitsch_shear_rate(
        p_arr, q_arr, dv, n_1926=float(r4["n"]), K_gf_cm2=float(r4["K_g_per_cm2"]), method="constant_n"
    )
    wr_pc = hb1926.weissenberg_rabinowitsch_shear_rate(p_arr, q_arr, dv, method="pchip")
    wr_p2 = hb1926.weissenberg_rabinowitsch_shear_rate(p_arr, q_arr, dv, method="poly2")

    interior_pchip_errs.extend(
        np.abs(wr_pc["gamma_dot_wall_s"][1:-1] / wr_ex["gamma_dot_wall_s"][1:-1] - 1.0).tolist()
    )
    poly2_errs.extend(np.abs(wr_p2["gamma_dot_wall_s"] / wr_ex["gamma_dot_wall_s"] - 1.0).tolist())

    for pj, qj, gd_a, gd_e, gd_n in zip(
        p_arr, q_arr, wr_ex["gamma_dot_app_s"], wr_ex["gamma_dot_wall_s"], wr_na["gamma_dot_wall_s"]
    ):
        wr_survey.append(
            {
                "viscometer": v,
                "conc_pct": float(c),
                "P_gf_cm2": float(pj),
                "boost_exact_pct": 100.0 * (gd_e / gd_a - 1.0),
                "boost_naive_pct": 100.0 * (gd_n / gd_a - 1.0),
            }
        )

df_wr_s = pd.DataFrame(wr_survey)
top_pt = df_wr_s.loc[df_wr_s["boost_exact_pct"].idxmax()]
med_pchip_pct = 100.0 * float(np.median(interior_pchip_errs))
med_poly2_pct = 100.0 * float(np.median(poly2_errs))

print(
    f"Largest Rabinowitsch correction: {top_pt['viscometer']} at {top_pt['conc_pct']:.3f}%, "
    f"P = {top_pt['P_gf_cm2']:.1f} gf/cm^2 -> +{top_pt['boost_exact_pct']:.2f}% "
    f"(vs +{top_pt['boost_naive_pct']:.2f}% if K=15 is ignored)"
)
print(
    f"Model-free vs analytical W-R agreement across all 10 series: "
    f"interior PCHIP median |Δgd|/gd = {med_pchip_pct:.2f}%, poly2 median = {med_poly2_pct:.2f}%"
)
assert top_pt["viscometer"] == "B2" and np.isclose(top_pt["conc_pct"], 1.19)
assert np.isclose(top_pt["boost_exact_pct"], 25.0 * (1.42 * 124.4 / 109.4 - 1.0), rtol=1e-12)
assert med_pchip_pct < 1.5 and med_poly2_pct < 0.8
"""
    ),
    code(
        r"""
# Exercise 2: Mooney (1931) wall-slip test at c ≈ 0.69% (B3 d = 0.1018 cm vs B2 d = 0.0689 cm)
from matplotlib.ticker import NullFormatter, ScalarFormatter

b3 = t3[(t3["viscometer"] == "B3") & np.isclose(t3["conc_pct"], 0.693)].copy()
b2 = t3[(t3["viscometer"] == "B2") & np.isclose(t3["conc_pct"], 0.692)].copy()

for df_sub, vc in ((b3, "B3"), (b2, "B2")):
    dv, lv = float(visc[vc]["d_cm"]), float(visc[vc]["l_cm"])
    df_sub["tau_w_pa"] = hb1926.wall_shear_stress_pa(df_sub["P_g_per_cm2"], dv, lv, g=hb1926.G_STD)
    df_sub["gd_app_s"] = hb1926.apparent_wall_shear_rate(df_sub["q_cm3_per_s"], dv)

b3 = b3.sort_values("tau_w_pa")
b2 = b2.sort_values("tau_w_pa")

tw_lo = max(float(b3["tau_w_pa"].min()), float(b2["tau_w_pa"].min()))
tw_hi = min(float(b3["tau_w_pa"].max()), float(b2["tau_w_pa"].max()))
tw_grid = np.geomspace(tw_lo, tw_hi, 25)

gd_b3 = np.exp(np.interp(np.log(tw_grid), np.log(b3["tau_w_pa"]), np.log(b3["gd_app_s"])))
gd_b2 = np.exp(np.interp(np.log(tw_grid), np.log(b2["tau_w_pa"]), np.log(b2["gd_app_s"])))

inv_d_diff_mm = (1.0 / (10.0 * float(visc["B2"]["d_cm"]))) - (1.0 / (10.0 * float(visc["B3"]["d_cm"])))
u_slip_mm_s = (gd_b2 - gd_b3) / (8.0 * inv_d_diff_mm)
mean_vel_b2_mm_s = 10.0 * gd_b2 * (float(visc["B2"]["d_cm"]) / 8.0)
rel_gd_diff_pct = 100.0 * float(np.median(np.abs(gd_b2 / gd_b3 - 1.0)))
med_slip_over_v_pct = 100.0 * float(np.median(np.abs(u_slip_mm_s) / mean_vel_b2_mm_s))

print(
    f"Overlapping wall stress band [{tw_lo:.2f}, {tw_hi:.2f}] Pa: "
    f"median |Δgd_app|/gd_app = {rel_gd_diff_pct:.2f}% "
    f"(apparent Mooney |u_s|/<V> upper bound = {med_slip_over_v_pct:.2f}%, dominated by 0.692% vs 0.693% batch scatter)"
)
assert rel_gd_diff_pct < 5.5
assert med_slip_over_v_pct < 16.0

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.3, 3.6))
for v in ("B3", "B2"):
    sub = df_wr_s[df_wr_s["viscometer"] == v]
    mark_viscometer(ax1, sub["P_gf_cm2"], sub["boost_exact_pct"], v)
sub_k = df_wr_s[(df_wr_s["viscometer"] == "B2") & (df_wr_s["conc_pct"] > 1.0)].sort_values("P_gf_cm2")
ax1.plot(sub_k["P_gf_cm2"], sub_k["boost_naive_pct"], "x", color=INK2, ms=4.5, label="Naive $b = n$ ($K$ ignored)")
ax1.set_xscale("log")
ax1.set_xticks([15, 30, 60, 120, 300, 600])
ax1.xaxis.set_major_formatter(ScalarFormatter())
ax1.xaxis.set_minor_formatter(NullFormatter())
ax1.set_xlabel(r"Driving pressure $P$ ($\mathrm{gf/cm^2}$)")
ax1.set_ylabel(r"Rabinowitsch boost $100\,(\dot{\gamma}_w / \dot{\gamma}_{\mathrm{app}} - 1)$ (%)")
ax1.set_title("(a) Non-Newtonian wall shear-rate correction")
ax1.legend(loc="upper left", fontsize=7.6)

mark_viscometer(ax2, b3["tau_w_pa"], b3["gd_app_s"], "B3", label="Bingham No. 3 ($d = 1.018$ mm)")
mark_viscometer(ax2, b2["tau_w_pa"], b2["gd_app_s"], "B2", label="Bingham No. 2 ($d = 0.689$ mm)")
ax2.axvspan(tw_lo, tw_hi, color=COLORS["sky"], alpha=0.18, label="Mooney overlap window")
ax2.set_xscale("log")
ax2.set_yscale("log")
ax2.set_xticks([3, 5, 10, 20, 30])
ax2.xaxis.set_major_formatter(ScalarFormatter())
ax2.xaxis.set_minor_formatter(NullFormatter())
ax2.set_yticks([300, 600, 1000, 2000, 5000])
ax2.yaxis.set_major_formatter(ScalarFormatter())
ax2.yaxis.set_minor_formatter(NullFormatter())
ax2.set_xlabel(r"Wall shear stress $\tau_w$ ($\mathrm{Pa}$)")
ax2.set_ylabel(r"Apparent shear rate $\dot{\gamma}_{\mathrm{app}} = 32q/(\pi d^3)$ ($\mathrm{s^{-1}}$)")
ax2.set_title(r"(b) Mooney no-slip collapse ($c \approx 0.69\%$)")
ax2.legend(loc="upper left", fontsize=7.6)

fig.tight_layout()
plt.show()
"""
    ),
]
