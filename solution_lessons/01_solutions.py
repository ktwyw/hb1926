"""Worked Solutions for Chapter 01: Auditing the 1926 Tables and Graphical Regressions."""
from __future__ import annotations

from lessons._preamble import BOOTSTRAP_CELL, code, md, nav_header

CELLS: list[tuple[str, str]] = [
    md(
        nav_header(1, is_solution=True)
        + r"""

# Chapter 1 — Worked Solutions: Auditing the 1926 Tables and Graphical Regressions

Complete derivations, executed calculations, programmatic assertions, and diagnostic plots for all three Chapter 1 exercises:

1. **Sensitivity of $I$ to two-decimal graphical slope rounding ($\Delta n$)** across the 10 Bingham series of Table III.
2. **Hagenbach kinetic-energy pressure fraction $\Delta P_{\mathrm{ke}} / P$** across all `113` measurements in Table III.
3. **Porst and Moskowitz's $5\ \mathrm{gf/cm^2}$ trial-$K$ scan on `B2, 1.190%`** comparing all `9` points against the upper `7` points ($P \ge 399.7\ \mathrm{gf/cm^2}$).
"""
    ),
    code(BOOTSTRAP_CELL),
    md(
        r"""
## Exercise 1 Solution: Separating Slope-Rounding Leverage from Intercept Scatter in $I$

From Eq. (12), $\log_{10} I = \log_{10}(d^4 / l) + n\,\overline{\log_{10}(P - K)} - \overline{\log_{10} q}$. Because $\overline{\log_{10}(P - K)}$ lies between $1.8$ and $2.6$ across Table III, shifting $n$ by $\Delta n = n_{\mathrm{fit}} - n_{\mathrm{1926}}$ shifts $I$ by $10^{\Delta n\,\overline{\log_{10}(P - K)}}$ even when the line passes through the same centroid. Holding $n = n_{\mathrm{1926}}$ fixed isolates the pure vertical intercept offset.
"""
    ),
    code(
        r"""
t2 = hb1926.load_table2(as_dataframe=True).set_index("viscometer")
t3 = hb1926.load_table3(as_dataframe=True)
t4 = hb1926.load_table4(as_dataframe=True)

ex1_rows = []
for _, r4 in t4[t4["viscometer"].isin(["B3", "B2"])].iterrows():
    v, c = str(r4["viscometer"]), float(r4["conc_pct"])
    n1926, i1926, k1926 = float(r4["n"]), float(r4["I"]), float(r4["K_g_per_cm2"])
    d4l = float(t2.loc[v, "d4_over_l_cm3_printed"])
    sub = t3[(t3["viscometer"] == v) & np.isclose(t3["conc_pct"], c)]
    p_arr, q_arr = sub["P_g_per_cm2"].to_numpy(float), sub["q_cm3_per_s"].to_numpy(float)

    wls = hb1926.fit_hb1926_loglog(p_arr, q_arr, d4l, K_gf_cm2=k1926, weights="q")
    x = np.log10(p_arr - k1926)
    y = np.log10(q_arr)
    w = q_arr / np.sum(q_arr)
    int_fixed = float(np.sum(w * (y - n1926 * x)))
    i_fixed = float(d4l / (10.0 ** int_fixed))

    err_free_pct = 100.0 * (wls["I"] / i1926 - 1.0)
    err_fixed_pct = 100.0 * (i_fixed / i1926 - 1.0)
    ex1_rows.append(
        {
            "Series": f"{v} {c:.3f}%",
            "n_1926": n1926,
            "n_WLS": round(wls["n"], 4),
            "Free-n ΔI/I (%)": round(err_free_pct, 2),
            "Fixed-n ΔI/I (%)": round(err_fixed_pct, 2),
        }
    )

df_ex1 = pd.DataFrame(ex1_rows).set_index("Series")
mean_free = float(np.mean(np.abs(df_ex1["Free-n ΔI/I (%)"])))
mean_fixed = float(np.mean(np.abs(df_ex1["Fixed-n ΔI/I (%)"])))
print(f"Mean |ΔI|/I with free n: {mean_free:.2f}% -> with fixed n = n_1926: {mean_fixed:.2f}%")
assert mean_fixed < 1.5
assert mean_fixed < 0.35 * mean_free
df_ex1
"""
    ),
    md(
        r"""
## Exercises 2 & 3 Solutions: Hagenbach Kinetic-Energy Fraction & Trial-$K$ Grid on `B2, 1.190%`

Using $t = Q / q$ and Eqs. (3)–(5) at $g = 981\ \mathrm{cm/s^2}$ and $\rho = 0.868\ \mathrm{g/cm^3}$ (benzene at $30\ ^\circ\mathrm{C}$), $\Delta P_{\mathrm{ke}} = B\rho / (C t^2) = 16 m_{\mathrm{ke}} \rho q^2 / (\pi^2 g d^4)$ reaches $4.23\%$ in `B3` and $3.86\%$ in `B2`, justifying Herschel and Bulkley's retention of the approximate viscous kinetic-energy correction on p. 294. Next, scanning $K \in \{0, 5, \dots, 25\}\ \mathrm{gf/cm^2}$ on `B2, 1.190%` confirms how $K = 15\ \mathrm{gf/cm^2}$ aligns the upper `7` points directly onto $n \approx 1.42$ and $I \approx 0.069$.
"""
    ),
    code(
        r"""
# Exercise 2: Hagenbach kinetic-energy pressure fraction across all 113 runs
rho_bz = 0.868
ke_records = []
for v in ("B3", "B2"):
    d_cm = float(t2.loc[v, "d_cm"])
    l_cm = float(t2.loc[v, "l_cm"])
    q_bulb = float(t2.loc[v, "Q_cm3"])
    c_const, b_const = hb1926.instrument_constants(d_cm, l_cm, q_bulb, g=hb1926.G_HB1926)
    sub = t3[t3["viscometer"] == v]
    for _, row in sub.iterrows():
        p_corr = float(row["P_g_per_cm2"])
        q_val = float(row["q_cm3_per_s"])
        t_flow = q_bulb / q_val
        dp_ke = (b_const * rho_bz) / (c_const * (t_flow ** 2))
        dp_ke_closed = (16.0 * 1.12 * rho_bz * (q_val ** 2)) / ((np.pi ** 2) * hb1926.G_HB1926 * (d_cm ** 4))
        assert np.isclose(dp_ke, dp_ke_closed, rtol=1e-13)
        ke_records.append(
            {
                "viscometer": v,
                "conc_pct": float(row["conc_pct"]),
                "P": p_corr,
                "q": q_val,
                "dP_ke": dp_ke,
                "ke_pct_of_P": 100.0 * dp_ke / p_corr,
            }
        )

df_ke = pd.DataFrame(ke_records)
max_b3 = float(df_ke[df_ke["viscometer"] == "B3"]["ke_pct_of_P"].max())
max_b2 = float(df_ke[df_ke["viscometer"] == "B2"]["ke_pct_of_P"].max())
print(f"Maximum kinetic-energy correction ΔP_ke / P: B3 = {max_b3:.2f}%, B2 = {max_b2:.2f}%")
assert 3.5 < max_b3 < 5.0
assert 3.0 < max_b2 < 4.5

# Exercise 3: Porst & Moskowitz 5 gf/cm^2 trial-K scan on B2, 1.190% (all 9 pts vs upper 7 pts)
sub_119 = t3[(t3["viscometer"] == "B2") & np.isclose(t3["conc_pct"], 1.190)].sort_values("P_g_per_cm2")
d4l_b2 = float(t2.loc["B2", "d4_over_l_cm3_printed"])
p9, q9 = sub_119["P_g_per_cm2"].to_numpy(float), sub_119["q_cm3_per_s"].to_numpy(float)
p7, q7 = p9[2:], q9[2:]

k_grid_rows = []
for kt in (0.0, 5.0, 10.0, 15.0, 20.0, 25.0):
    f9 = hb1926.fit_hb1926_loglog(p9, q9, d4l_b2, K_gf_cm2=kt)
    f7 = hb1926.fit_hb1926_loglog(p7, q7, d4l_b2, K_gf_cm2=kt)
    i7_fixed = float(d4l_b2 / (10.0 ** float(np.mean(np.log10(q7) - 1.42 * np.log10(p7 - kt)))))
    k_grid_rows.append(
        {
            "Trial K (gf/cm^2)": int(kt),
            "n (all 9 pts)": round(f9["n"], 3),
            "I (all 9 pts)": round(f9["I"], 5),
            "n (upper 7 pts)": round(f7["n"], 3),
            "I (upper 7 pts)": round(f7["I"], 5),
            "I (upper 7, n=1.42)": round(i7_fixed, 5),
        }
    )

df_k_grid = pd.DataFrame(k_grid_rows).set_index("Trial K (gf/cm^2)")
assert abs(float(df_k_grid.loc[15, "n (upper 7 pts)"]) - 1.42) < 0.015
assert abs(float(df_k_grid.loc[15, "I (upper 7 pts)"]) - 0.06902) / 0.06902 < 0.06
assert abs(float(df_k_grid.loc[15, "I (upper 7, n=1.42)"]) - 0.06902) / 0.06902 < 0.025

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.3, 3.6))
y_idx = np.arange(len(df_ex1))
ax1.axvline(0.0, color=INK, lw=0.9)
ax1.plot(df_ex1["Free-n ΔI/I (%)"], y_idx - 0.14, "o", color=COLORS["cobalt"], mfc="white", label="Free slope $n$")
ax1.plot(df_ex1["Fixed-n ΔI/I (%)"], y_idx + 0.14, "s", color=COLORS["carmine"], label="Fixed $n = n_{1926}$")
ax1.set_yticks(y_idx, df_ex1.index)
ax1.set_xlim(-16.5, 22.0)
ax1.set_xlabel(r"Percentage difference $100\,(I_{\mathrm{fit}} / I_{\mathrm{1926}} - 1)$ (%)")
ax1.set_title("(a) Slope-rounding leverage on $I$")
ax1.legend(loc="upper right", fontsize=7.8)

for v in ("B3", "B2"):
    sub_v = df_ke[df_ke["viscometer"] == v]
    mark_viscometer(ax2, sub_v["q"], sub_v["ke_pct_of_P"], v)
ax2.set_xlabel(r"Flow rate $q$ ($\mathrm{cm^3/s}$)")
ax2.set_ylabel(r"Kinetic-energy fraction $100\,\Delta P_{\mathrm{ke}} / P$ (%)")
ax2.set_title("(b) Hagenbach correction across Table III")
ax2.legend(loc="upper left", fontsize=7.8)

fig.tight_layout()
plt.show()

df_k_grid
"""
    ),
]
