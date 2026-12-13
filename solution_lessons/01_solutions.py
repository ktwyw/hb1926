"""Worked Solutions for Chapter 01: Auditing the 1926 Tables and Graphical Regressions."""
from __future__ import annotations

from lessons._preamble import BOOTSTRAP_CELL, code, md

CELLS: list[tuple[str, str]] = [
    md(
        r"""
# Chapter 1 — Worked Solutions: Auditing the 1926 Tables and Graphical Regressions

> **Back to chapter:** [1. Auditing the 1926 Tables and Graphical Regressions](../notebooks/01_tables_and_checks.ipynb)

This notebook provides complete derivations, executed calculations, programmatic assertions, and diagnostic plots for the Chapter 1 exercises:

1. **Sensitivity of $I$ to two-decimal graphical slope rounding ($\Delta n$)** across the 10 Bingham series of Table III.
2. **Hagenbach kinetic-energy pressure fraction $\Delta P_{\mathrm{ke}} / P$** across all `113` measurements in Table III.
"""
    ),
    code(BOOTSTRAP_CELL),
    md(
        r"""
## Exercise 1 Solution: Separating Slope-Rounding Leverage from Intercept Scatter in $I$

From Eq. (12), $\log_{10} I = \log_{10}(d^4 / l) + n\,\overline{\log_{10}(P - K)} - \overline{\log_{10} q}$. Because $\overline{\log_{10}(P - K)} \approx 1.8\text{–}2.6$ across Table III, shifting $n$ by $\Delta n = n_{\mathrm{fit}} - n_{\mathrm{1926}}$ shifts $I$ by the leverage factor $10^{\Delta n\,\overline{\log_{10}(P - K)}}$, even when the line passes through the exact same centroid $(\bar{x}, \bar{y})$. Holding $n = n_{\mathrm{1926}}$ fixed isolates the pure vertical intercept offset.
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
    # Fixed-slope WLS intercept holding n = n_1926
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
## Exercise 2 Solution: Hagenbach Kinetic-Energy Pressure Fraction Across All 113 Runs

Using $t = Q / q$ and Eqs. (3)–(5) at $g = 981\ \mathrm{cm/s^2}$ and $\rho = 0.868\ \mathrm{g/cm^3}$ (benzene at $30\ ^\circ\mathrm{C}$), the kinetic-energy pressure deduction is

$$
\Delta P_{\mathrm{ke}} = \frac{B\,\rho}{C\,t^2} = \frac{16\,m_{\mathrm{ke}}\,\rho\,q^2}{\pi^2 g\,d^4}.
$$

Notice that $Q$ and $L$ cancel completely from $\Delta P_{\mathrm{ke}}$: it depends only on $\rho q^2 / (g d^4)$.
"""
    ),
    code(
        r"""
rho_bz = 0.868  # g/cm^3 at 30 deg C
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

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.2, 3.6))
y_idx = np.arange(len(df_ex1))
ax1.axvline(0.0, color=INK, lw=0.9)
ax1.plot(df_ex1["Free-n ΔI/I (%)"], y_idx - 0.14, "o", color=COLORS["cobalt"], mfc="white", label="Free slope $n$")
ax1.plot(df_ex1["Fixed-n ΔI/I (%)"], y_idx + 0.14, "s", color=COLORS["crimson"], label="Fixed $n = n_{1926}$")
ax1.set_yticks(y_idx, df_ex1.index)
ax1.set_xlim(-16.5, 22.0)
ax1.set_xlabel(r"Percentage difference $100\,(I_{\mathrm{fit}} / I_{\mathrm{1926}} - 1)$ (%)")
ax1.set_title("(a) Slope-rounding leverage on $I$")
ax1.legend(loc="lower right")

for v in ("B3", "B2"):
    sub_v = df_ke[df_ke["viscometer"] == v]
    mark_viscometer(ax2, sub_v["q"], sub_v["ke_pct_of_P"], v)
ax2.set_xlabel(r"Flow rate $q$ ($\mathrm{cm^3/s}$)")
ax2.set_ylabel(r"Kinetic-energy fraction $100\,\Delta P_{\mathrm{ke}} / P$ (%)")
ax2.set_title("(b) Hagenbach correction across Table III")
ax2.legend(loc="upper left")

fig.tight_layout()
plt.show()
"""
    ),
]
