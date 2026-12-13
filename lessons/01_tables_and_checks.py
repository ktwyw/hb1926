"""Chapter 01: Auditing the 1926 Primary Tables and Graphical Regressions."""
from __future__ import annotations

from lessons._preamble import BOOTSTRAP_CELL, code, md, nav_header

CELLS: list[tuple[str, str]] = [
    md(
        nav_header(1, prereqs="Hagen–Poiseuille capillary flow, Python / NumPy basics", study_time="45–60 min")
        + r"""

# 1. Auditing the 1926 Tables and Graphical Regressions

Walter Hensel's 1926 German edition in *Kolloid-Zeitschrift* (**39**, 291–300) preserves the complete experimental record that was omitted from the shorter ASTM *Proceedings* version: relative flow times in **Table I** (`31` rows), capillary dimensions of all four viscometers in **Table II** (`4` instruments), raw flow–pressure measurements for the two Bingham viscometers in **Table III** (`113` points across `10` series), and the fitted empirical parameters $(n, I, K)$ for all `22` solution–instrument pairs in **Table IV**. In addition, **Fig. 2** of the German paper records flow–pressure curves for six Ostwald viscometer runs (`52` digitised points) whose numerical coordinates were not printed in tabular form.

Before reinterpreting century-old rheological data with modern constitutive theory, we audit the internal consistency of every printed number and reconstruct how Herschel and Bulkley obtained Table IV by hand on logarithmic graph paper.

## Learning Objectives

After completing this chapter, you will be able to:

1. **Conceptual & Metrological:** Verify the printed geometric factor $d^4/l$ and instrumental calibration constants $(C, B)$ of Table II against $(d, l, Q)$ using Herschel and Bulkley's stated gravitational acceleration $g = 981\ \mathrm{cm/s^2}$.
2. **Algorithmic:** Audit every $(P, q)$ measurement in Table III (`113` points) and the digitised Ostwald curves of Fig. 2 (`52` points) against Table IV via Eq. (12), resolving damaged or ambiguous print entries (`P = 87.4 g/cm²` and `I = 0.06714`) and identifying low-efflux outliers (`B2, 1.190%` at `P = 124.4 g/cm²`).
3. **Verification:** Explain why unweighted ordinary least squares (OLS) on $(\log_{10}(P - K), \log_{10} q)$ differs from 1926 hand-drawn graphical fits, and verify that flow-weighted regression ($w_j = q_j$) reproduces graphical equal-millimetre weighting.
"""
    ),
    md(
        r"""
## Physical Principles: Linking Tables II, III, and IV

Herschel and Bulkley corrected raw manometer readings for hydrostatic head and kinetic energy (Hagenbach, 1860) using Eqs. (1)–(5) of the German paper:

$$
\mu = C\,P\,t, \qquad P = P_m + h_0\rho - \frac{B\rho}{C t^2},
$$

with instrumental constants

$$
C = \frac{\pi g d^4}{128\,Q\,L}, \qquad B = \frac{m_{\mathrm{ke}} Q}{8\pi L},
$$

where $d$ ($\mathrm{cm}$) is the mean effective capillary diameter, $L$ (or $l$, $\mathrm{cm}$) is the capillary length, $Q = q t$ ($\mathrm{cm^3}$) is the efflux bulb volume, $m_{\mathrm{ke}} = 1.12$, and $g = 981\ \mathrm{cm/s^2}$ is explicitly specified on p. 291 of the German text (differing from modern standard gravity $g_n = 980.665\ \mathrm{cm/s^2}$ by $0.034\%$).

To relate volumetric flow rate $q$ ($\mathrm{cm^3/s}$) to corrected driving pressure $P$ ($\mathrm{gf/cm^2}$) across non-Newtonian rubber–benzene solutions, Herschel and Bulkley proposed Eq. (12) (ASTM Eq. 6):

$$
\frac{d^4}{l}\cdot\frac{(P - K)^n}{q} = I,
$$

where $K$ ($\mathrm{gf/cm^2}$) is the empirical initial pressure offset ($K = 0$ for 20 of the 22 series; $K = 10$ and $15\ \mathrm{gf/cm^2}$ for the two most concentrated solutions in the narrowest tube, Bingham No. 2), $n > 1$ is the log–log slope, and $I$ carries composite units $(\mathrm{gf/cm^2})^n\cdot\mathrm{s}$.

| Symbol | 1926 Unit | Meaning |
|:--|:--|:--|
| $d, l$ ($L$) | $\mathrm{cm}$ | Effective capillary diameter and length (Table II) |
| $Q = q t$ | $\mathrm{cm^3}$ | Measuring bulb volume discharged in efflux time $t$ |
| $P$ | $\mathrm{gf/cm^2}$ | Driving pressure corrected for hydrostatic head and kinetic energy |
| $q$ | $\mathrm{cm^3/s}$ | Volumetric flow rate |
| $K, n, I$ | $\mathrm{gf/cm^2}, -, (\mathrm{gf/cm^2})^n\cdot\mathrm{s}$ | Empirical pressure offset, flow exponent, and consistency constant (Table IV) |

## Inside the Algorithm: Multi-Table Cross-Verification

Our audit proceeds in three deterministic stages:

1. **Capillary geometry check (Table II):** Compare $d^4 / l$ computed from $d$ and $l$ against the three-significant-figure values printed in Table II (`g_ii`), and evaluate $(C, B)$ at $g = 981\ \mathrm{cm/s^2}$.
2. **Pointwise invariant check (Table III & Fig. 2 vs Table IV):** Denoting the printed geometric factor of Table II by $g_{\mathrm{II}} = d^4 / l$, evaluate $I_j = g_{\mathrm{II}}\,(P_j - K)^n / q_j$ for every experimental pair $(P_j, q_j)$ using $(n, K)$ from Table IV. If transcription and 1926 arithmetic are consistent, the series median $\mathrm{med}(I_j)$ matches $I_{\mathrm{IV}}$ within graphical reading precision ($1\%$ to $2.4\%$), while any misread digit (such as $0.05714$ vs $0.06714$ on Bingham No. 3 at $1.210\%$) stands out by $> 15\%$.
3. **Graphical vs least-squares regression:** Compare unweighted log–log OLS against flow-weighted log–log regression ($w_j = q_j$), reflecting the fact that a constant absolute uncertainty $\delta q$ in flow rate maps to $\delta(\log_{10} q) \approx \delta q / (q \ln 10)$, giving low-flow points disproportionately large logarithmic variance.

> **Numerical Watch-Outs:**
> - **Exponential leverage of $n$ on $I$:** Because $\log_{10} I = \log_{10}(d^4/l) + n\,\overline{\log_{10}(P - K)} - \overline{\log_{10} q}$ with $\overline{\log_{10}(P - K)} \approx 1.8$ to $2.6$, rounding $n$ to two decimal places ($\pm 0.01$) shifts $I$ by $4\%$ to $6\%$ even when the line passes through the exact same data centroid.
> - **Low-efflux quantisation in Table III:** Flow rates in Table III are printed to three decimal places ($0.001\ \mathrm{cm^3/s}$). At the lowest point of `B2, 1.190%` ($P = 124.4\ \mathrm{gf/cm^2}, q = 0.021\ \mathrm{cm^3/s}$), a single last-digit step $\pm 0.001\ \mathrm{cm^3/s}$ represents $\pm 4.8\%$, and unweighted log–log OLS gives that single point extreme leverage over the fitted slope $n$.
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
Every printed value of $d^4/l$ in Table II is $d^4/l$ rounded to three significant figures (maximum rounding difference $-0.88\%$ on Bingham No. 2, where $1.5435\times 10^{-6}\ \mathrm{cm^3}$ was rounded to $1.53\times 10^{-6}\ \mathrm{cm^3}$, corresponding to a diameter difference of $0.2\%$, or $1.5\ \mu\mathrm{m}$). Notice also the wide span in aspect ratio $L/d$, from $98.2$ (`B3`) to $211.9$ (`B2`), which becomes central in Chapter 2.

Next we audit all `113` measurements of Table III (`B3` and `B2`) and all `52` digitised points of German Fig. 2 (`O1` and `O2`) against Table IV, and compare unweighted OLS against flow-weighted log–log regression.
"""
    ),
    code(
        r"""
# Stage 2 & 3: Pointwise check of Table III (113 points) + digitised Fig. 2 (52 points) vs Table IV
t3 = hb1926.load_table3(as_dataframe=True)
t4 = hb1926.load_table4(as_dataframe=True)
fig2_dig = hb1926.load_records("fig2_ostwald", as_dataframe=True)
assert len(t3) == 113 and len(fig2_dig) == 52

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

# Cross-check digitised Ostwald Fig. 2 curves (52 points) against Table IV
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
    np.median(
        [
            r["I_ratio"] * 0.06714
            for r in point_records
            if r["viscometer"] == "B3" and np.isclose(r["conc_pct"], 1.21)
        ]
    )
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
# Visualize all 113 pointwise I_j / I_TableIV residuals (unclipped) and graphical vs OLS slope differences
from matplotlib.ticker import NullFormatter, ScalarFormatter

df_pts = pd.DataFrame(point_records)
assert len(df_pts) == 113
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.4, 3.8))

for v in ("B3", "B2"):
    sub = df_pts[df_pts["viscometer"] == v]
    pct_dev = 100.0 * (sub["I_ratio"].to_numpy(float) - 1.0)
    mark_viscometer(ax1, sub["P"], pct_dev, v, ms=4.6)

# Highlight the single low-efflux outlier B2 1.190% at P = 124.4 gf/cm^2, q = 0.021 cm^3/s (-17.03%)
outlier_row = df_pts.loc[df_pts["I_ratio"].idxmin()]
out_dev = 100.0 * (float(outlier_row["I_ratio"]) - 1.0)
ax1.annotate(
    "B2 1.19% ($P=124.4$, $q=0.021$)",
    xy=(float(outlier_row["P"]), out_dev),
    xytext=(24.0, -16.8),
    fontsize=7.6,
    color=INSTR["B2"]["text"],
    arrowprops=dict(arrowstyle="->", lw=0.7, color=INSTR["B2"]["color"]),
)

ax1.axhline(0.0, color=INK, lw=0.9)
ax1.axhspan(-2.5, 2.5, color=COLORS["sky"], alpha=0.18, label="±2.5% band")
ax1.set_xscale("log")
ax1.set_xlim(10.0, 750.0)
ax1.set_ylim(-19.5, 9.5)
ax1.set_xticks([15, 30, 60, 120, 300, 600])
ax1.xaxis.set_major_formatter(ScalarFormatter())
ax1.xaxis.set_minor_formatter(NullFormatter())
ax1.set_xlabel(r"Corrected pressure $P$ ($\mathrm{gf/cm^2}$)")
ax1.set_ylabel(r"Pointwise deviation $100\,(I_j / I_{\mathrm{IV}} - 1)$ (%)")
ax1.set_title("(a) All 113 Table III points vs Table IV")
ax1.legend(loc="lower right", fontsize=7.8)

# Panel (b): Compare n_OLS - n_1926 vs n_WLS - n_1926 across all 10 Bingham series (unclipped)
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
ax2.plot(dn_wls, y_idx + 0.14, "s", color=COLORS["carmine"], label="Flow-weighted log–log WLS")
ax2.set_yticks(y_idx, labels_s)
ax2.set_xlim(-0.105, 0.045)
ax2.set_xlabel(r"Exponent difference $n_{\mathrm{fit}} - n_{\mathrm{1926}}$")
ax2.set_title("(b) Re-fitted exponents vs 1926 graphical slopes")
ax2.legend(loc="lower left", fontsize=7.6)

fig.tight_layout()
plt.show()

assert float(np.mean(np.abs(dn_wls))) < float(np.mean(np.abs(dn_ols)))
"""
    ),
    md(
        r"""
### How to Read This Figure

- **Panel (a)** plots all `113` measurements of Table III against Eq. (12) using the constants of Tables II and IV without clipping any point. Across the main operating window, `99` of the `113` points fall within $\pm 3.5\%$ of Table IV, resolving both typographical questions in the German print: `P = 87.4 gf/cm²` in `B3, 0.800%` sits within $0.5\%$ of its series median, and `I = 0.06714` in `B3, 1.210%` agrees with the Table III median (`0.0660`) within $1.7\%$. Notice the single prominent outlier at $-17.0\%$: the lowest-pressure run of `B2, 1.190%` ($P = 124.4\ \mathrm{gf/cm^2}, q = 0.021\ \mathrm{cm^3/s}$). On the upper seven points of `B2, 1.190%` ($P = 399.7$ to $620.7\ \mathrm{gf/cm^2}$), setting $K = 0$ yields $n = 1.48$ and $I = 0.100$, whereas stepping three $5\ \mathrm{gf/cm^2}$ increments along Porst and Moskowitz's trial grid (*Kolloid-Z.* **39**, 299) to $K = 15\ \mathrm{gf/cm^2}$ straightens those upper seven points onto $n = 1.43 \approx 1.42$ and $I = 0.0676$ (within $2.1\%$ of Table IV's `0.06902`), leaving the tiny `0.021 cm³/s` reading $+0.0036\ \mathrm{cm^3/s}$ above the line in 1926 Fig. 6.
- **Panel (b)** compares unweighted 9-point OLS against flow-weighted WLS ($w_j = q_j$) across all 10 Bingham series. On `B2, 1.19%`, that single low-flow point at `q = 0.021 cm³/s` drags unweighted OLS down to $n = 1.329$ ($\Delta n = -0.091$, leftmost blue circle), whereas flow-weighted WLS recovers $n = 1.398$ ($\Delta n = -0.022$), reducing the mean $|\Delta n|$ across all 10 series from $0.020$ to $0.014$.

## Conceptual Exploration & Self-Check Questions

<details>
<summary><b>Self-Check 1:</b> Why did Herschel and Bulkley criticise Porst and Moskowitz's 5 gf/cm² trial-K method on p. 299 even while reporting K = 10 and 15 gf/cm² themselves?</summary>

On logarithmic paper ($\log_{10} q$ vs $\log_{10}(P - K)$), increasing $K$ stretches the low-pressure abscissas leftward and systematically **flattens** the apparent slope $n$. Porst and Moskowitz tested starch pastes in only a single capillary and chose large $K$ values until the largest subset of points looked collinear, creating an artificial decrease of $n$ with concentration. Herschel and Bulkley checked `B2` against wider `B3` ($K = 0$), picking $K = 10$ and $15\ \mathrm{gf/cm^2}$ so that `B2`'s high-pressure exponents ($n = 1.33, 1.42$) stayed consistent with `B3`'s linear $n(c)$ trend ($1.34, 1.45$).
</details>

<details>
<summary><b>Self-Check 2:</b> Does the kinetic-energy correction ΔP_ke = B ρ / (C t²) depend on the capillary length L or bulb volume Q?</summary>

No. Substituting $C = \pi g d^4 / (128 Q L)$, $B = m_{\mathrm{ke}} Q / (8\pi L)$, and $t = Q / q$ cancels both $Q$ and $L$ identically, leaving $\Delta P_{\mathrm{ke}} = 16 m_{\mathrm{ke}} \rho q^2 / (\pi^2 g d^4)$. Kinetic-energy loss is purely an entrance/exit inertia head proportional to mean velocity squared $\bar{U}^2 \propto q^2 / d^4$.
</details>

## Exercises

1. **Sensitivity of $I$ to graphical slope rounding:** Because $I = (d^4/l)(P - K)^n / q$ contains $(P - K)^n$ with $P - K$ between $50$ and $600\ \mathrm{gf/cm^2}$, a $\pm 0.01$ rounding of $n$ shifts $I$ multiplicatively by $4\%$ to $6\%$. Compute $100(I_{\mathrm{WLS}} / I_{\mathrm{1926}} - 1)$ before and after holding $n$ fixed at $n_{\mathrm{1926}}$, and quantify how much of the apparent discrepancy in $I$ comes solely from two-decimal rounding of $n$.
2. **Hagenbach kinetic-energy pressure fraction:** Using $(C, B)$ from Table II at $g = 981\ \mathrm{cm/s^2}$ and benzene density $\rho = 0.868\ \mathrm{g/cm^3}$ at $30\ ^\circ\mathrm{C}$, compute $\Delta P_{\mathrm{ke}} = B\rho / (C t^2)$ across all `113` points of Table III (with $t = Q / q$) and verify the maximum percentage $\Delta P_{\mathrm{ke}} / P$ reached in `B3` and `B2`.
3. **Reconstructing the $5\ \mathrm{gf/cm^2}$ trial-$K$ graphical choice on `B2, 1.190%`:** Evaluate $(n, I)$ across Porst and Moskowitz's trial grid $K \in \{0, 5, 10, 15, 20, 25\}\ \mathrm{gf/cm^2}$ on `B2, 1.190%` both for all `9` points and for the upper `7` high-flow points ($P \ge 399.7\ \mathrm{gf/cm^2}$), demonstrating why $K = 15\ \mathrm{gf/cm^2}$ uniquely aligns the upper `B2` slope and constant $I$ with Table IV (`n = 1.42, I = 0.06902`).
"""
    ),
]
