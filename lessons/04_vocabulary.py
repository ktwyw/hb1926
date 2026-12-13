"""Chapter 04: The 1926 Rheological Vocabulary, Bingham's Intercept, and Buckingham-Reiner Theory."""
from __future__ import annotations

from lessons._preamble import BOOTSTRAP_CELL, code, md

CELLS: list[tuple[str, str]] = [
    md(
        r"""
# 4. The 1926 Vocabulary, CGS-to-SI Dictionary, and Buckingham–Reiner Theory

Three years before E. C. Bingham and M. Reiner founded the Society of Rheology (1929), Herschel and Bulkley wrote in the transitional vocabulary of *consistency*, *yield shear value* ($f$), *mobility* ($1/S$), *stiffness* ($S$), *starting pressure* ($OE$), and *initial pressure* ($K$), measuring pressures in grams-force per square centimetre ($\mathrm{gf/cm^2}$) and stresses in CGS $\mathrm{dyn/cm^2}$.

Moreover, two historical puzzles appear in Section III of the German paper and in the Authors' Closure of the ASTM paper:

1. Immediately after Eq. (7) (*Kolloid-Z.* **39**, 294), Herschel and Bulkley remark without proof that Bingham's linear stiffness formula *"is only an approximation, and cannot be derived exactly from the assumption that the rate of shear is proportional to the excess of the shearing force over a constant value $f$, below which no flow takes place, unless there is slip at the walls of the capillary."*
2. In the ASTM Authors' Closure (p. 632), they define the ratio $R = OE / OF$ of the true starting pressure $OE$ to Bingham's extrapolated high-pressure intercept $OF = p$, reporting $R = 0.10$ and $R = 0.07$ for the `1.004%` and `1.19%` rubber solutions in Bingham No. 2.

In this chapter we establish an exact bidirectional CGS–SI conversion dictionary, derive the **Buckingham (1921) – Reiner (1926)** capillary equation (published by Markus Reiner in *Kolloid-Zeitschrift* **39**, 80–87, 1926—the **same volume** as Herschel and Bulkley's paper), prove why $R = OE / OF \geq 0.75$ for every true Bingham plastic, and verify Herschel and Bulkley's graphical $(f, S)$ values and Closure $R$ ratios directly from Table III.

> **Companion worked solutions:** [Chapter 4 Worked Solutions](../solutions/04_solutions.ipynb)

## Learning Objectives

After completing this chapter, you will be able to:

1. Convert bidirectionally and without sign-inversion errors between 1926 technical/CGS units ($\mathrm{gf/cm^2}$, $\mathrm{dyn/cm^2}$, poise, $\mathrm{cm^2/(dyn\cdot s)}$) and modern SI units ($\mathrm{Pa}$, $\mathrm{Pa\cdot s}$, $(\mathrm{Pa\cdot s})^{-1}$), distinguishing $g_{1926} = 981\ \mathrm{cm/s^2}$ from $g_n = 980.665\ \mathrm{cm/s^2}$.
2. Derive the exact Buckingham–Reiner capillary equation for a Bingham plastic ($\tau = \tau_y + \eta_p\dot{\gamma}$) and prove analytically that its high-pressure asymptote intercepts the pressure axis at $OF = \frac{4}{3} OE$ ($R_{\infty} = 0.75$).
3. Recompute Bingham's graphical yield shear value $f$, stiffness $S$, and Closure ratio $R = K / p$ on Table III (`B3` and `B2`), confirming both the digitised points of Figs. 4–5 and the published ratios $R = 0.10$ and $0.07$.
"""
    ),
    md(
        r"""
## Physical Principles: Units Dictionary and Buckingham–Reiner Mechanics

### 1. Exact Bidirectional 1926-to-Modern Unit Dictionary

Careful attention to direction ($1\ \text{1926 unit} = X\ \text{SI}$ vs $1\ \text{SI} = X^{-1}\ \text{1926 unit}$) avoids the common trap of inverting gram-force pressure conversions:

| 1926 quantity & symbol | Modern quantity & symbol | 1926 unit | Modern SI unit | Exact conversion ($1\ \text{1926 unit} \to \text{SI}$) | Inverse ($1\ \text{SI} \to \text{1926 unit}$) |
|:--|:--|:--|:--|:--|:--|
| Corrected pressure, $P$, $p$, $K$ | Driving pressure drop, $\Delta p$ | $\mathrm{gf/cm^2}$ ("g. per sq. cm.") | $\mathrm{Pa}$ | $1\ \mathrm{gf/cm^2} = 98.0665\ \mathrm{Pa}$ ($g_n$) or $98.1\ \mathrm{Pa}$ ($g_{1926}$) | $1\ \mathrm{Pa} = 0.01019716\ \mathrm{gf/cm^2}$ |
| Yield shear value, $f$ | Bingham yield stress, $\tau_B$ | $\mathrm{dyn/cm^2}$ | $\mathrm{Pa}$ | $1\ \mathrm{dyn/cm^2} = 0.1\ \mathrm{Pa}$ | $1\ \mathrm{Pa} = 10\ \mathrm{dyn/cm^2}$ |
| Viscosity $\mu$; stiffness $S$ | Viscosity $\eta$; plastic viscosity $\eta_p$ | poise ($\mathrm{P} = \mathrm{dyn\cdot s/cm^2}$) | $\mathrm{Pa\cdot s}$ | $1\ \mathrm{P} = 0.1\ \mathrm{Pa\cdot s}$ | $1\ \mathrm{Pa\cdot s} = 10\ \mathrm{P}$ |
| Mobility, $1/S$ | Mobility / fluidity, $1/\eta_p$ | $\mathrm{cm^2/(dyn\cdot s)} = \mathrm{P^{-1}}$ | $(\mathrm{Pa\cdot s})^{-1}$ | $1\ \mathrm{cm^2/(dyn\cdot s)} = 10\ (\mathrm{Pa\cdot s})^{-1}$ | $1\ (\mathrm{Pa\cdot s})^{-1} = 0.1\ \mathrm{cm^2/(dyn\cdot s)}$ |
| Rate of flow, $q$ | Volumetric flow rate, $Q$ | $\mathrm{cm^3/s}$ ("c.c. per sec.") | $\mathrm{m^3/s}$ | $1\ \mathrm{cm^3/s} = 10^{-6}\ \mathrm{m^3/s}$ | $1\ \mathrm{m^3/s} = 10^6\ \mathrm{cm^3/s}$ |
| Exponent $n$ (`Eq. 12`) | Reciprocal flow index, $1/m$ | dimensionless ($n > 1$) | dimensionless ($m = 1/n < 1$) | $m = 1 / n$ | $n = 1 / m$ |

### 2. Why Bingham's Straight Line Gives $OF = \frac{4}{3} OE$ (Buckingham 1921; Reiner 1926)

For an ideal Bingham plastic with true yield stress $\tau_y$ and plastic viscosity $\eta_p$,

$$
\dot{\gamma}(\tau) = \begin{cases} 0, & \tau \leq \tau_y, \\ (\tau - \tau_y) / \eta_p, & \tau > \tau_y. \end{cases}
$$

In a tube of radius $R_{\mathrm{tube}} = d/2$ and length $L$, $\tau(r) = \tau_w (r / R_{\mathrm{tube}})$, so flow begins only when $\tau_w > \tau_y$, i.e., above the true starting pressure $OE = P_y = 4 L \tau_y / (g d)$. Even for $P > P_y$, an unyielded solid **plug core** of radius $r_p = (\tau_y / \tau_w) R_{\mathrm{tube}}$ translates down the centre of the capillary. Integrating $q = (\pi R_{\mathrm{tube}}^3 / \tau_w^3)\int_{\tau_y}^{\tau_w} \tau^2 [(\tau - \tau_y)/\eta_p]\,\mathrm{d}\tau$ yields the **Buckingham–Reiner equation**:

$$
q = \frac{\pi R_{\mathrm{tube}}^3 \tau_w}{4\eta_p}\left[1 - \frac{4}{3}\left(\frac{\tau_y}{\tau_w}\right) + \frac{1}{3}\left(\frac{\tau_y}{\tau_w}\right)^4\right] = \frac{\pi g d^4}{128\,\eta_p L}\left(P - \frac{4}{3}P_y + \frac{P_y^4}{3 P^3}\right).
$$

At high pressures ($P \gg P_y$), the quartic plug term $P_y^4 / (3 P^3)$ vanishes, leaving the straight asymptote $q \sim \frac{\pi g d^4}{128\,\eta_p L}(P - \frac{4}{3}P_y)$. Therefore:

- The asymptotic slope equals $\frac{\pi g d^4}{128\,\eta_p L}$, so Bingham's stiffness $S$ (Eq. 7) approaches $\eta_p$ at high pressure.
- However, the extrapolated pressure-axis intercept is **$p = OF = \frac{4}{3} P_y = \frac{4}{3} OE$**, so Eq. (6) overestimates the true yield stress by $4/3$ ($f = \frac{4}{3}\tau_y$), and the asymptotic Closure ratio is **$R_{\infty} = OE / OF = \frac{3}{4} = 0.75$**. At any finite tangent point $\xi = \tau_y / \tau_w \in (0, 1)$, $R(\xi) = \frac{3(1 - \xi^4)}{4(1 - \xi^3)} \in (0.75, 1)$.

Hence **no true Bingham plastic without wall slip can ever produce $R < 0.75$**. Observing $R = 0.10$ and $0.07$ in rubber–benzene solutions proves immediately that the curvature of $q(P)$ comes predominantly from bulk shear thinning ($m = 1/n < 1$), not from Bingham plug yielding alone.

## Inside the Algorithm

1. Verify every row of the bidirectional CGS–SI dictionary via programmatic assertions.
2. Recompute Bingham's high-pressure linear construction (`hb1926.bingham_high_pressure_fit`, top 4 points of each series at $g = 981\ \mathrm{cm/s^2}$) across all 10 series of Table III, comparing $(f, S)$ against the digitised values of 1926 Figs. 4 and 5 and checking the ASTM Closure ratios $R = K / p$ on Bingham No. 2.
"""
    ),
    code(BOOTSTRAP_CELL),
    code(
        r"""
# Programmatic verification of the CGS-1926 <-> modern SI dictionary (C1 & C5 guards)
assert np.isclose(hb1926.gf_cm2_to_pa(1.0, g=hb1926.G_STD), 98.0665, rtol=1e-15)
assert np.isclose(hb1926.pa_to_gf_cm2(1.0, g=hb1926.G_STD), 1.0 / 98.0665, rtol=1e-15)
assert np.isclose(hb1926.gf_cm2_to_pa(1.0, g=hb1926.G_HB1926), 98.1, rtol=1e-15)
assert np.isclose(hb1926.dyn_cm2_to_pa(1.0), 0.1, rtol=1e-15)
assert np.isclose(hb1926.poise_to_pa_s(1.0), 0.1, rtol=1e-15)
assert np.isclose(hb1926.mobility_cgs_to_si(1.0), 10.0, rtol=1e-15)

# Recompute Bingham's graphical fit (top 4 points, g = 981 cm/s^2) vs digitised Figs. 4 & 5 and ASTM Closure R
visc = hb1926.load_viscometers()
t3 = hb1926.load_table3(as_dataframe=True)
t4 = hb1926.load_table4(as_dataframe=True)
fig4_dig = hb1926.load_records("fig4_yield", as_dataframe=True)
fig5_dig = hb1926.load_records("fig5_stiffness", as_dataframe=True)

bingham_rows = []
for _, r4 in t4[t4["viscometer"].isin(["B3", "B2"])].iterrows():
    v, c, k_init = str(r4["viscometer"]), float(r4["conc_pct"]), float(r4["K_g_per_cm2"])
    sub = t3[(t3["viscometer"] == v) & np.isclose(t3["conc_pct"], c)]
    bf = hb1926.bingham_high_pressure_fit(
        sub["P_g_per_cm2"],
        sub["q_cm3_per_s"],
        float(visc[v]["d_cm"]),
        float(visc[v]["l_cm"]),
        n_top=4,
        g=hb1926.G_HB1926,
    )
    f_dig_match = fig4_dig[(fig4_dig["viscometer"] == v) & (np.abs(fig4_dig["conc_pct"] - c) < 0.015)]
    s_dig_match = fig5_dig[
        (fig5_dig["viscometer"] == v)
        & (fig5_dig["quantity"].str.startswith("stiffness"))
        & (np.abs(fig5_dig["conc_pct"] - c) < 0.015)
    ]
    f_dig = float(f_dig_match["f_dyn_per_cm2"].iloc[0]) if len(f_dig_match) else np.nan
    s_dig = float(s_dig_match["value"].iloc[0]) / 1000.0 if len(s_dig_match) else np.nan
    r_closure = k_init / bf["p_intercept_gf_cm2"]

    bingham_rows.append(
        {
            "Visc.": v,
            "Conc. (%)": f"{c:.3f}",
            "p = OF (gf/cm^2)": f"{bf['p_intercept_gf_cm2']:.1f}",
            "K = OE (gf/cm^2)": int(k_init),
            "R = OE/OF": f"{r_closure:.3f}",
            "f calc (dyn/cm^2)": f"{bf['f_dyn_per_cm2']:.1f}",
            "f Fig. 4": f"{f_dig:.1f}",
            "f (Pa)": f"{bf['f_pa']:.2f}",
            "S calc (P)": f"{bf['S_poise']:.4f}",
            "S Fig. 5 (P)": f"{s_dig:.4f}",
            "S (mPa*s)": f"{1e3 * bf['S_pa_s']:.1f}",
        }
    )

df_bingham = pd.DataFrame(bingham_rows)

# Verify ASTM Closure p. 632 printed R = 0.10 (1.004%) and R = 0.07 (1.190%)
r_1004 = float(df_bingham.loc[df_bingham["Conc. (%)"] == "1.004", "R = OE/OF"].iloc[0])
r_1190 = float(df_bingham.loc[df_bingham["Conc. (%)"] == "1.190", "R = OE/OF"].iloc[0])
assert abs(r_1004 - 0.10) < 0.015
assert abs(r_1190 - 0.07) < 0.015

df_bingham
"""
    ),
    code(
        r"""
# Two-panel figure:
# (a) Exact Buckingham-Reiner flow curve vs high-pressure asymptote showing R_inf = OE / OF = 3/4
# (b) Recomputed Bingham (f, S) in modern SI units vs digitised 1926 Figs. 4-5 showing strong capillary dependence
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.4, 3.8))

p_norm = np.linspace(0.0, 4.2, 300)
q_br_norm = np.array(
    [hb1926.buckingham_reiner_flow(px, 1.0, 1.0, 2.0, 1.0) / np.pi for px in p_norm]
)
q_asymp = np.maximum(p_norm - 4.0 / 3.0, 0.0)
# Wait: for radius=2, length=1, tau_w = |dp|*2/2 = |dp|; prefactor pi*R^3*tau_w/(4*eta) / pi = 8*tau_w/4 = 2*tau_w
q_asymp_exact = 2.0 * (p_norm - 4.0 / 3.0)

ax1.plot(p_norm, q_br_norm, color=COLORS["cobalt"], lw=1.8, label="Exact Buckingham–Reiner curve")
ax1.plot(
    p_norm[p_norm >= 4.0 / 3.0],
    q_asymp_exact[p_norm >= 4.0 / 3.0],
    ls="--",
    color=COLORS["crimson"],
    lw=1.3,
    label=r"High-$P$ asymptote ($OF = \frac{4}{3}\,OE$)",
)
ax1.plot([1.0], [0.0], "o", color=COLORS["cobalt"], ms=5.5, zorder=4)
ax1.plot([4.0 / 3.0], [0.0], "s", color=COLORS["crimson"], mfc="white", ms=5.5, zorder=4)
ax1.annotate("$E$ ($P / P_y = 1$)", xy=(1.0, 0.0), xytext=(0.18, 1.05), fontsize=8.0, color=COLORS["cobalt"],
             arrowprops=dict(arrowstyle="->", lw=0.7, color=COLORS["cobalt"]))
ax1.annotate(r"$F$ ($P / P_y = 4/3$)", xy=(4.0 / 3.0, 0.0), xytext=(1.02, 1.95), fontsize=8.0, color=COLORS["crimson"],
             arrowprops=dict(arrowstyle="->", lw=0.7, color=COLORS["crimson"]))
ax1.text(0.18, 4.85, r"Bingham plastic: $R = \frac{OE}{OF} \geq 0.75$" "\n" r"HB 1926 rubber (B2): $R = 0.07\text{–}0.10$",
         fontsize=8.0, color=INK, bbox=dict(boxstyle="round,pad=0.3", fc="#f8f7f4", ec=GRID))

ax1.set_xlim(0.0, 4.2)
ax1.set_ylim(0.0, 6.0)
ax1.set_xlabel(r"Dimensionless driving pressure $P / P_y = \tau_w / \tau_y$")
ax1.set_ylabel(r"Dimensionless flow rate $4\eta_p q / (\pi R^3 \tau_y)$")
ax1.set_title(r"(a) Why Bingham's intercept gives $OF = \frac{4}{3}OE$")
ax1.legend(loc="lower right", fontsize=7.6)

# Panel (b): Apparent Bingham yield stress f (Pa) from 1926 Fig. 4 (lines/markers) vs Table III top-4 fits (filled stars)
for v in ("O1", "O2", "B3", "B2"):
    sub4 = fig4_dig[fig4_dig["viscometer"] == v].sort_values("conc_pct")
    xs, ys = pchip_curve(np.r_[0.0, sub4["conc_pct"]], np.r_[0.0, 0.1 * sub4["f_dyn_per_cm2"]])
    ax2.plot(xs, ys, color=INSTR[v]["color"], lw=1.15)
    mark_viscometer(ax2, sub4["conc_pct"], 0.1 * sub4["f_dyn_per_cm2"], v)

for v, marker_fill in (("B3", "^"), ("B2", "s")):
    sub_b = df_bingham[df_bingham["Visc."] == v]
    ax2.plot(
        sub_b["Conc. (%)"].astype(float),
        sub_b["f (Pa)"].astype(float),
        ls="none",
        marker="+",
        ms=6.5,
        mew=1.2,
        color=INK,
        label="Top-4 OLS check" if v == "B3" else None,
        zorder=5,
    )

ax2.set_xlim(0.0, 1.26)
ax2.set_ylim(0.0, 25.0)
ax2.set_xlabel("Rubber concentration (wt %)")
ax2.set_ylabel(r"Apparent Bingham yield value $f$ ($\mathrm{Pa}$)")
ax2.set_title("(b) Instrument-dependent Bingham yield value $f$")
ax2.legend(loc="upper left", fontsize=7.8)

fig.tight_layout()
plt.show()
"""
    ),
    md(
        r"""
### How to Read This Figure

- **Panel (a)** illustrates the exact Buckingham (1921) – Reiner (1926) flow curve of a true Bingham plastic ($\tau = \tau_y + \eta_p\dot{\gamma}$). Because the unyielded central plug shrinks as $\tau_y / \tau_w \to 0$ while still contributing the linear stress offset $-\frac{4}{3}P_y$, prolonging the high-pressure straight portion back to the pressure axis always lands at $F = \frac{4}{3} E$ ($R_{\infty} = OE / OF = 0.75$), and any finite-pressure secant lands between $E$ and $\frac{4}{3}E$ ($0.75 < R < 1$). By contrast, Herschel and Bulkley's two concentrated `B2` runs give $R = 0.093 \approx 0.10$ (`1.004%`) and $R = 0.074 \approx 0.07$ (`1.190%`), nearly an order of magnitude smaller than $0.75$—demonstrating that $OF$ in rubber–benzene solutions is primarily an artefact of fitting a tangent to a shear-thinning power-law curve at high pressure.
- **Panel (b)** converts the 1926 yield shear values $f$ of Fig. 4 from $\mathrm{dyn/cm^2}$ to modern SI pascals ($1\ \mathrm{dyn/cm^2} = 0.1\ \mathrm{Pa}$) and overlays our direct top-4 least-squares reconstructions (`+`) from Table III. Unlike the collapsed power-law consistency $K_{\mathrm{PL}}$ of Chapter 2 or the collapsed $\tau_w(\dot{\gamma}_w)$ master curves of Chapter 3, Bingham's apparent $f$ diverges strongly across the four instruments (reaching $15.7\ \mathrm{Pa}$ in `O1`, $18.8\ \mathrm{Pa}$ in `B3`, and $23.5\ \mathrm{Pa}$ in `B2` at $c \approx 1.2\%$) simply because `B2` operates at higher wall shear stresses where a tangent to a concave-upward $q(P)$ curve intercepts the pressure axis much farther to the right.

## Exercises

1. **Why Bingham's $f$ increases with maximum operating stress $\tau_{w,\max}$ on a power-law fluid:** Suppose a yield-free power-law fluid ($q = k P^n$ with $n > 1$, so $OE = 0$) is approximated by a tangent line drawn at operating pressure $P_{\max}$. Derive the exact analytical expression for the tangent intercept $p_{\mathrm{tan}} = OF$ as a fraction of $P_{\max}$, compute the implied apparent yield stress $f_{\mathrm{tan}} = \tau_{w,\max}(n - 1)/n$, and compare that formula's prediction against the `B3` and `B2` values of $f$ in Table III.
2. **Finite-pressure Buckingham–Reiner bias in Bingham stiffness $S$:** For a true Bingham plastic tested up to $\tau_{w,\max} / \tau_y = 2.5$ ($\xi = 0.4$), use `hb1926.buckingham_reiner_flow` and `hb1926.buckingham_reiner_tangent_ratio` to compute the percentage error in both $\tau_y$ (estimated from $f$ without the $3/4$ Buckingham factor) and $\eta_p$ (estimated from the local tangent slope).
"""
    ),
]
