"""Chapter 01: Auditing the 1926 Primary Tables and Graphical Regressions."""
from __future__ import annotations

from lessons._preamble import BOOTSTRAP_CELL, code, md

CELLS: list[tuple[str, str]] = [
    md(
        r"""
# 1. Auditing the 1926 Tables and Graphical Regressions

Walter Hensel's 1926 German edition in *Kolloid-Zeitschrift* (**39**, 291–300) preserves the complete experimental record that was omitted from the shorter ASTM *Proceedings* version: relative flow times in **Table I** (`31` rows), capillary dimensions of all four viscometers in **Table II** (`4` instruments), raw flow–pressure measurements for the two Bingham viscometers in **Table III** (`113` points across `10` series), and the fitted empirical parameters $(n, I, K)$ for all `22` solution–instrument pairs in **Table IV**. In addition, **Fig. 2** of the German paper records flow–pressure curves for six Ostwald viscometer runs whose numerical coordinates were not printed in tabular form.

Before reinterpreting century-old rheological data with modern constitutive theory, we audit the internal consistency of every printed number and reconstruct how Herschel and Bulkley obtained Table IV by hand on logarithmic graph paper.

> **Companion worked solutions:** [Chapter 1 Worked Solutions](../solutions/01_solutions.ipynb)

## Learning Objectives

After completing this chapter, you will be able to:

1. Verify the printed geometric factor $d^4/l$ and instrumental calibration constants $(C, B)$ of Table II against the primary dimensions $(d, l, Q)$ using Herschel and Bulkley's stated gravitational acceleration $g = 981\ \mathrm{cm/s^2}$.
2. Audit every $(P, q)$ measurement in Table III (`113` points) and the digitised Ostwald curves of Fig. 2 (`48` points) against Table IV via Eq. (12), confirming the damaged/ambiguous print entries (`P = 87.4 g/cm²` and `I = 0.06714`).
3. Quantify why unweighted ordinary least squares (OLS) on $(\log_{10}(P - K), \log_{10} q)$ differs slightly from 1926 hand-drawn graphical fits, and show how high-flow weighting reproduces graphical equal-millimetre error on linear $(P, q)$ coordinates.
"""
    ),
    md(
        r"""
## Physical Principles: Linking Tables II, III, and IV

Herschel and Bulkley corrected raw manometer readings for hydrostatic head and kinetic energy (Hagenbach correction) using Eqs. (1)–(5) of the German paper:

$$
\mu = C\,P\,t, \qquad P = P_m + h_0\rho - \frac{B\rho}{C t^2},
$$

with instrumental constants

$$
C = \frac{\pi g d^4}{128\,Q\,L}, \qquad B = \frac{m_{\mathrm{ke}} Q}{8\pi L},
$$

where $d$ ($\mathrm{cm}$) is the mean effective capillary diameter, $L$ (or $l$, $\mathrm{cm}$) is the capillary length, $Q = q t$ ($\mathrm{cm^3}$) is the efflux bulb volume, $m_{\mathrm{ke}} = 1.12$, and $g = 981\ \mathrm{cm/s^2}$ is explicitly specified on p. 291 of the German text (distinct from modern standard gravity $g_n = 980.665\ \mathrm{cm/s^2}$ by $0.034\%$).

To relate volumetric flow rate $q$ ($\mathrm{cm^3/s}$) to corrected driving pressure $P$ ($\mathrm{gf/cm^2}$) across non-Newtonian rubber–benzene solutions, Herschel and Bulkley proposed Eq. (12) (ASTM Eq. 6):

$$
\frac{d^4}{l}\cdot\frac{(P - K)^n}{q} = I,
$$

where $K$ ($\mathrm{gf/cm^2}$) is the empirical initial pressure offset ($K = 0$ for 20 of the 22 series; $K = 10$ and $15\ \mathrm{gf/cm^2}$ for the two most concentrated solutions in the narrowest tube, Bingham No. 2), $n > 1$ is the log–log slope, and $I$ carries composite units $(\mathrm{gf/cm^2})^n\cdot\mathrm{s}$.

## Inside the Algorithm: Multi-Table Cross-Verification

Our audit proceeds in three deterministic stages:

1. **Capillary geometry check (Table II):** Compare $d^4 / l$ computed from $d$ and $l$ against the three-significant-figure values printed in Table II, and evaluate $(C, B)$ at $g = 981\ \mathrm{cm/s^2}$.
2. **Pointwise invariant check (Table III & Fig. 2 vs Table IV):** For every experimental pair $(P_j, q_j)$, evaluate $I_j = (d^4/l)_{\mathrm{printed}}(P_j - K)^n / q_j$ using $(n, K)$ from Table IV. If transcription and 1926 arithmetic are consistent, the series median $\mathrm{med}(I_j)$ must match $I_{\mathrm{Table\ IV}}$ within graphical reading precision ($\sim 1\text{–}3\%$), while any misread digit (such as $0.05714$ vs $0.06714$ on Bingham No. 3 at $1.210\%$) stands out by $> 15\%$.
3. **Graphical vs least-squares regression:** Compare unweighted log–log OLS against flow-weighted log–log regression ($w_j = q_j$), reflecting the fact that a constant absolute uncertainty $\delta q$ in flow rate corresponds to $\delta(\log_{10} q) \approx \delta q / (q \ln 10)$, giving higher-flow points smaller logarithmic variance.
"""
    ),
    code(BOOTSTRAP_CELL),
    code(
        r"""
# Stage 1: Verify Table II capillary dimensions, d^4/l, aspect ratios L/d, and (C, B)
t2 = hb1926.load_table2(as_dataframe=True).set_index("viscometer")
rows_t2 = []
for code_v, row in t2.iterrows():
    d_cm, l_cm, q_bulb = float(row["d_cm"]), float(row["l_cm"]), float(row["Q_cm3"])
    d4l_print = float(row["d4_over_l_cm3_printed"])
    d4l_exact = (d_cm ** 4) / l_cm
    rel_diff_pct = 100.0 * (d4l_print / d4l_exact - 1.0)
    c_1926, b_1926 = hb1926.instrument_constants(d_cm, l_cm, q_bulb, g=hb1926.G_HB1926)
    rows_t2.append(
        {
            "Viscometer": code_v,
            "d (cm)": f"{d_cm:.4f}",
            "l (cm)": f"{l_cm:.1f}",
            "L / d": f"{l_cm / d_cm:.1f}",
            "Q (cm^3)": f"{q_bulb:.3f}",
            "10^6 d^4/l (printed)": f"{1e6 * d4l_print:.3f}",
            "10^6 d^4/l (exact)": f"{1e6 * d4l_exact:.4f}",
            "Diff (%)": f"{rel_diff_pct:+.2f}",
            "10^6 C (s^-2*cm^2/g)": f"{1e6 * c_1926:.4f}",
            "10^3 B (cm^2)": f"{1e3 * b_1926:.3f}",
        }
    )
    assert abs(rel_diff_pct) < 1.0, f"Table II d^4/l discrepancy >= 1% on {code_v}"

df_t2_audit = pd.DataFrame(rows_t2).set_index("Viscometer")
df_t2_audit
"""
    ),
    md(
        r"""
Every printed value of $d^4/l$ in Table II is simply $d^4/l$ rounded to three significant figures (maximum rounding difference $-0.88\%$ on Bingham No. 2, where $1.5435\times 10^{-6}\ \mathrm{cm^3}$ was rounded to $1.53\times 10^{-6}\ \mathrm{cm^3}$, corresponding to a diameter difference of $0.2\%$, or $1.5\ \mu\mathrm{m}$). Notice also the wide span in aspect ratio $L/d$, from $98.2$ (`B3`) to $211.9$ (`B2`), which becomes central in Chapter 2.

Next we audit all `113` measurements of Table III (`B3` and `B2`) and the `48` digitised points of German Fig. 2 (`O1` and `O2`) against Table IV, and compare unweighted OLS against flow-weighted log–log regression.
"""
    ),
    code(
        r"""
# Stage 2 & 3: Pointwise check of Table III (113 points) + digitised Fig. 2 (48 points) vs Table IV
t3 = hb1926.load_table3(as_dataframe=True)
t4 = hb1926.load_table4(as_dataframe=True)
fig2_dig = hb1926.load_records("fig2_ostwald", as_dataframe=True)

audit_rows = []
point_records = []

for _, r4 in t4[t4["viscometer"].isin(["B3", "B2"])].iterrows():
    v = str(r4["viscometer"])
    c = float(r4["conc_pct"])
    n_tab, i_tab, k_tab = float(r4["n"]), float(r4["I"]), float(r4["K_g_per_cm2"])
    d4l = float(t2.loc[v, "d4_over_l_cm3_printed"])
    sub = t3[(t3["viscometer"] == v) & np.isclose(t3["conc_pct"], c)].sort_values("P_g_per_cm2")
    p_vals = sub["P_g_per_cm2"].to_numpy(float)
    q_vals = sub["q_cm3_per_s"].to_numpy(float)

    i_pts = hb1926.hb1926_empirical_I(p_vals, q_vals, n_tab, d4l, K_gf_cm2=k_tab)
    for pj, qj, ij in zip(p_vals, q_vals, i_pts):
        point_records.append(
            {"viscometer": v, "conc_pct": c, "P": pj, "q": qj, "I_ratio": ij / i_tab}
        )

    ols = hb1926.fit_hb1926_loglog(p_vals, q_vals, d4l, K_gf_cm2=k_tab, weights=None)
    wls = hb1926.fit_hb1926_loglog(p_vals, q_vals, d4l, K_gf_cm2=k_tab, weights="q")
    i_med = float(np.median(i_pts))
    med_diff_pct = 100.0 * (i_med / i_tab - 1.0)

    audit_rows.append(
        {
            "Visc.": v,
            "Conc. (%)": f"{c:.3f}",
            "N_pts": len(sub),
            "K (g/cm^2)": int(k_tab),
            "n (1926)": f"{n_tab:.2f}",
            "n (OLS)": f"{ols['n']:.3f}",
            "n (q-WLS)": f"{wls['n']:.3f}",
            "I (1926)": f"{i_tab:.5f}",
            "median I_j": f"{i_med:.5f}",
            "Med. diff (%)": f"{med_diff_pct:+.2f}",
        }
    )
    assert abs(med_diff_pct) < 2.4, f"Median I mismatch >= 2.4% on {v}, {c}%"

# Cross-check digitised Ostwald Fig. 2 curves against Table IV
ostwald_checks = []
for (v, c), grp in fig2_dig.groupby(["viscometer", "conc_pct"]):
    r4 = t4[(t4["viscometer"] == v) & np.isclose(t4["conc_pct"], c)].iloc[0]
    d4l = float(t2.loc[v, "d4_over_l_cm3_printed"])
    i_pts_ost = hb1926.hb1926_empirical_I(
        grp["P_g_per_cm2"].to_numpy(float),
        grp["q_cm3_per_s"].to_numpy(float),
        float(r4["n"]),
        d4l,
    )
    ost_err_pct = 100.0 * (float(np.median(i_pts_ost)) / float(r4["I"]) - 1.0)
    ostwald_checks.append((v, float(c), ost_err_pct))
    assert abs(ost_err_pct) < 3.5, f"Digitised Fig. 2 mismatch >= 3.5% on {v}, {c}%"

# Confirm the ambiguous digit on B3, 1.210%: 0.06714 matches Table III within 1.8%, whereas 0.05714 misses by > 15%
b3_121_med = float(
    np.median([r["I_ratio"] * 0.06714 for r in point_records if r["viscometer"] == "B3" and np.isclose(r["conc_pct"], 1.21)])
)
assert abs(b3_121_med - 0.06714) / 0.06714 < 0.02
assert abs(b3_121_med - 0.05714) / 0.05714 > 0.15

print(
    "Max digitised Ostwald Fig. 2 median |ΔI|/I vs Table IV: "
    f"{max(abs(x[2]) for x in ostwald_checks):.2f}%"
)
pd.DataFrame(audit_rows)
"""
    ),
    code(
        r"""
# Visualize pointwise I_j / I_TableIV residuals and graphical vs OLS slope differences
df_pts = pd.DataFrame(point_records)
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.2, 3.6))

for v in ("B3", "B2"):
    sub = df_pts[df_pts["viscometer"] == v]
    pct_dev = 100.0 * (sub["I_ratio"].to_numpy(float) - 1.0)
    mark_viscometer(ax1, sub["P"], pct_dev, v, ms=4.6)

ax1.axhline(0.0, color=INK, lw=0.9)
ax1.axhspan(-2.5, 2.5, color=COLORS["sky"], alpha=0.18, label="±2.5% band")
ax1.set_xscale("log")
ax1.set_xlim(10.0, 750.0)
ax1.set_ylim(-9.0, 9.0)
ax1.set_xlabel("Corrected pressure $P$ (gf/cm$^2$)")
ax1.set_ylabel(r"Pointwise deviation $100\,(I_j / I_{\mathrm{IV}} - 1)$ (%)")
ax1.set_title("(a) All 113 Table III points vs Table IV")
ax1.legend(loc="lower right")

# Panel (b): Compare n_OLS - n_1926 vs n_WLS - n_1926 across the 10 Bingham series
labels_s, dn_ols, dn_wls = [], [], []
for _, r4 in t4[t4["viscometer"].isin(["B3", "B2"])].iterrows():
    v, c = str(r4["viscometer"]), float(r4["conc_pct"])
    d4l = float(t2.loc[v, "d4_over_l_cm3_printed"])
    sub = t3[(t3["viscometer"] == v) & np.isclose(t3["conc_pct"], c)]
    ols = hb1926.fit_hb1926_loglog(
        sub["P_g_per_cm2"], sub["q_cm3_per_s"], d4l, K_gf_cm2=float(r4["K_g_per_cm2"])
    )
    wls = hb1926.fit_hb1926_loglog(
        sub["P_g_per_cm2"], sub["q_cm3_per_s"], d4l, K_gf_cm2=float(r4["K_g_per_cm2"]), weights="q"
    )
    labels_s.append(f"{v} {c:.2f}%")
    dn_ols.append(ols["n"] - float(r4["n"]))
    dn_wls.append(wls["n"] - float(r4["n"]))

y_idx = np.arange(len(labels_s))
ax2.axvline(0.0, color=INK, lw=0.9)
ax2.plot(dn_ols, y_idx - 0.14, "o", color=COLORS["cobalt"], mfc="white", label="Unweighted log–log OLS")
ax2.plot(dn_wls, y_idx + 0.14, "s", color=COLORS["crimson"], label="Flow-weighted log–log WLS")
ax2.set_yticks(y_idx, labels_s)
ax2.set_xlim(-0.045, 0.045)
ax2.set_xlabel(r"Exponent difference $n_{\mathrm{fit}} - n_{\mathrm{1926}}$")
ax2.set_title("(b) Re-fitted exponents vs 1926 graphical slopes")
ax2.legend(loc="lower left")

fig.tight_layout()
plt.show()

assert float(np.mean(np.abs(dn_wls))) < float(np.mean(np.abs(dn_ols)))
"""
    ),
    md(
        r"""
### How to Read This Figure

- **Panel (a)** tests every single row of Table III (`113` points) against Eq. (12) using the constants of Tables II and IV. Above $P \approx 40\ \mathrm{gf/cm^2}$, the measurements cluster tightly within the $\pm 2.5\%$ band around zero; wider scatter ($\pm 5\text{–}8\%$) appears only at the lowest pressures and smallest flow rates ($q \leq 0.05\ \mathrm{cm^3/s}$, where $0.001\ \mathrm{cm^3/s}$ rounding in Table III represents $2\text{–}5\%$ of $q$). Both damaged/ambiguous print entries are resolved unambiguously: `P = 87.4 gf/cm²` in `B3, 0.800%` sits within $0.5\%$ of the series median, and `I = 0.06714` in `B3, 1.210%` matches the Table III median (`0.0660`) within $1.7\%$ (as well as the triangle plotted at $I \approx 0.067$ in 1926 Fig. 7 / ASTM Fig. 6).
- **Panel (b)** compares unweighted OLS against flow-weighted WLS ($w_j = q_j$) for the 10 Bingham series. Weighting by $q_j$ reduces the mean absolute slope discrepancy $|\Delta n|$ relative to Herschel and Bulkley's hand-drawn lines, because an experimenter aligning a straightedge gives less weight to the lowest-$q$ points where timing and meniscus reading uncertainties are largest on a logarithmic scale.

## Exercises

1. **Sensitivity of $I$ to graphical slope rounding:** Because $I = (d^4/l)(P - K)^n / q$ contains $(P - K)^n$ with $P - K \sim 50\text{–}600\ \mathrm{gf/cm^2}$, a $\pm 0.01$ rounding of $n$ shifts $I$ multiplicatively by $(P - K)^{\pm 0.01} \approx \exp(\pm 0.01 \ln P) \approx 4\text{–}6\%$. Compute the ratio $I_{\mathrm{WLS}} / I_{\mathrm{1926}}$ before and after holding $n$ fixed at $n_{\mathrm{1926}}$, and verify how much of the difference between re-fitted $I$ and Table IV comes solely from two-decimal rounding of $n$.
2. **Hagenbach kinetic-energy pressure fraction:** Using the instrumental constants $(C, B)$ of Table II at $g = 981\ \mathrm{cm/s^2}$ and benzene density $\rho \approx 0.868\ \mathrm{g/cm^3}$ at $30\ ^\circ\mathrm{C}$, compute the kinetic-energy pressure term $\Delta P_{\mathrm{ke}} = B\rho / (C t^2)$ across all `113` points of Table III (using $t = Q / q$) and determine the maximum percentage $\Delta P_{\mathrm{ke}} / P$ reached in `B3` and `B2`.
"""
    ),
]
