"""Chapter 04: The 1926 Vocabulary, CGS-to-SI Dictionary, and Buckingham-Reiner Theory."""
from __future__ import annotations

from lessons._preamble import BOOTSTRAP_CELL, code, md, nav_header

CELLS: list[tuple[str, str]] = [
    md(
        nav_header(4, prereqs="Chapters 1–3, Bingham plastic constitutive model", study_time="45–60 min")
        + r"""

# 4. The 1926 Vocabulary, CGS-to-SI Dictionary, and Buckingham–Reiner Theory

A major barrier to reading Herschel and Bulkley (1926) today—especially across the English ASTM *Proceedings* (with its 4-page Annual Meeting Discussion and Authors' Closure) and Walter Hensel's German translation in *Kolloid-Zeitschrift*—is that early rheology used familiar words with distinct meanings and CGS gravitational units:

- **"Plastic"** meant *any* fluid whose flow–pressure curve failed to pass linearly through the origin (encompassing both yield-stress viscoplastics and yield-free shear-thinning polymer solutions).
- **"Apparent viscosity"** meant the single-point Newtonian Poiseuille viscosity computed from total pressure $P$ and flow rate $q$.
- **"Yield shear value" ($f$, German *Scherungsmodul*)** meant the wall shear stress computed from Bingham's high-pressure linear extrapolation $p = OF$ to the pressure axis—which Herschel and Bulkley carefully distinguished in their ASTM Closure (pp. 631–632, Discussion Fig. 1) from the **"starting pressure" ($OE = K$)** at which flow actually begins.
- **"Stiffness" ($S$, German *Steifigkeit*, Kazakh *қатаңдық*)** was proposed by Herschel and Bulkley on p. 294 / ASTM p. 624 to replace *"hardness (rigidity)"* for the reciprocal of Bingham's **"mobility"** ($1/S$, modern plastic viscosity $\eta_p$).

In this chapter we build an exact computational dictionary between 1926 CGS quantities and modern SI units, verify the Buckingham (1921) – Reiner (1926) Bingham capillary equation, and reproduce the two ratios $R = OE / OF = 0.10$ and $0.07$ reported in the ASTM Authors' Closure (p. 632).

## Learning Objectives

After completing this chapter, you will be able to:

1. **Conceptual & Metrological:** Convert 1926 pressures ($\mathrm{gf/cm^2}$), stresses ($\mathrm{dyn/cm^2}$), viscosities/stiffnesses ($\mathrm{poise}$), and mobilities ($\mathrm{cm^2/(dyn\cdot s)}$) bidirectionally into coherent SI units under both `G_HB1926 = 981.0 cm/s²` and `G_STD = 980.665 cm/s²`.
2. **Algorithmic:** Derive the Buckingham (1921) – Reiner (1926) capillary flow equation for a true Bingham plastic ($\tau = \tau_y + \eta_p\dot\gamma$) and prove why Bingham's high-pressure asymptote intercepts the pressure axis at $OF = \frac{4}{3}\,OE$ ($R = OE / OF \ge 0.75$).
3. **Verification:** Reconstruct Bingham's graphical high-pressure $(f, S, 1/S)$ fits directly from Table III, compare them against digitised Figs. 4–5 (including the ASTM Fig. 4 point at `B3, 1.107%`), and verify $R = OE / OF \approx 0.10$ and $0.07$ on `B2` (`1.004%` and `1.190%`).
"""
    ),
    md(
        r"""
## Physical Principles: Bingham's Graphical Intercept vs Exact Buckingham–Reiner Flow

For a true Bingham plastic ($\dot\gamma = (\tau - \tau_y)/\eta_p$ for $\tau > \tau_y$, and $\dot\gamma = 0$ for $\tau \le \tau_y$), integrating $\frac{\pi R^3}{\tau_w^3}\int_{\tau_y}^{\tau_w} \tau^2 \frac{\tau - \tau_y}{\eta_p}\,\mathrm{d}\tau$ yields the **Buckingham–Reiner equation** (Buckingham, 1921; Reiner, 1926):

$$
q = \frac{\pi R^3 \tau_w}{4\,\eta_p}\left[1 - \frac{4}{3}\left(\frac{\tau_y}{\tau_w}\right) + \frac{1}{3}\left(\frac{\tau_y}{\tau_w}\right)^4\right] \qquad (\tau_w > \tau_y).
$$

Notice the fourth-power plug-core term $\frac{1}{3}(\tau_y / \tau_w)^4$:

- **True onset of flow ($OE$):** Flow begins when $\tau_w = \tau_y$, i.e. at starting pressure $P_{\mathrm{start}} = OE = \frac{4 L}{g d}\tau_y$.
- **High-pressure asymptote ($OF$):** At high pressures ($\tau_w \gg \tau_y$), the $(\tau_y/\tau_w)^4$ term becomes negligible and $q(P)$ approaches the straight line $q_{\mathrm{asymp}} \propto \tau_w - \frac{4}{3}\tau_y$, whose pressure-axis intercept is $p = OF = \frac{4}{3}\,OE$.
- **Finite-pressure tangent ratio $R(\xi) = OE / OF$:** If an experimenter draws a tangent at a finite operating stress ratio $\xi = \tau_y / \tau_w \in (0, 1)$, differentiating the Buckingham–Reiner curve gives

$$
R(\xi) = \frac{OE}{OF} = \frac{3\,(1 - \xi^4)}{4\,(1 - \xi^3)} \in \left(\frac{3}{4},\, 1\right).
$$

In the **ASTM Authors' Closure** (p. 632), Herschel and Bulkley used this exact physical inequality ($R \ge 0.75$ for a true Bingham plastic) to test their two concentrated rubber–benzene runs in Bingham No. 2 (`1.004%` with $OE = K = 10\ \mathrm{gf/cm^2}$, and `1.190%` with $OE = K = 15\ \mathrm{gf/cm^2}$), finding $R = 0.10$ and $0.07$ — nearly ten times smaller than $0.75$, proving that rubber–benzene solutions do **not** obey Bingham's linear plastic law.

| 1926 Symbol & Name | 1926 CGS Unit | Modern SI Equivalent | Exact Conversion |
|:--|:--|:--|:--|
| Pressure $P, p, K$ | $\mathrm{gf/cm^2}$ | $\Delta p$ ($\mathrm{Pa}$) | $1\ \mathrm{gf/cm^2} = 98.0665\ \mathrm{Pa}$ ($g_n$) or $98.1\ \mathrm{Pa}$ ($g_{1926}$) |
| Yield shear value $f$ | $\mathrm{dyn/cm^2}$ | Apparent Bingham $\tau_B$ ($\mathrm{Pa}$) | $1\ \mathrm{dyn/cm^2} = 0.1\ \mathrm{Pa}$ |
| Stiffness $S$ (viscosity $\mu$) | $\mathrm{poise}$ ($\mathrm{dyn\cdot s/cm^2}$) | Plastic viscosity $\eta_p$ ($\mathrm{Pa\cdot s}$) | $1\ \mathrm{P} = 0.1\ \mathrm{Pa\cdot s}$ |
| Mobility $1/S$ | $\mathrm{cm^2/(dyn\cdot s)}$ | Fluidity $1/\eta_p$ ($\mathrm{Pa^{-1}\cdot s^{-1}}$) | $1\ \mathrm{cm^2/(dyn\cdot s)} = 10\ \mathrm{Pa^{-1}\cdot s^{-1}}$ |

## Inside the Algorithm

1. Reconstruct Bingham's high-pressure linear fit (`hb1926.bingham_high_pressure_fit`, fitting the top 4 pressure points of each Table III series at $g = 981\ \mathrm{cm/s^2}$) to compute $p = OF$, $f$ ($\mathrm{dyn/cm^2}$ and $\mathrm{Pa}$), stiffness $S$ ($\mathrm{P}$ and $\mathrm{Pa\cdot s}$), and $R = K / OF$.
2. Cross-check our Table III reconstructions against the digitised points of 1926 Figs. 4 and 5 (including the `B3, 1.107%` stiffness point $S \approx 0.0898\ \mathrm{P}$ preserved in ASTM Fig. 4).

> **Numerical Watch-Outs:**
> - **Operating-window dependence of Bingham's $(f, S)$:** On any shear-thinning fluid ($n > 1$), drawing a chord through the highest-pressure points produces a positive intercept $OF > 0$ even when the true yield stress is identically zero ($\tau_y = 0$). Because `B2` operates at $2\times$ to $3\times$ higher wall shear stresses than `B3`, its apparent Bingham $f$ is systematically larger and its apparent stiffness $S$ systematically smaller.
"""
    ),
    code(BOOTSTRAP_CELL),
    code(
        r"""
# Reconstruct Bingham's high-pressure (f, S, mobility, and ASTM Closure R = OE / OF) across Table III
visc = hb1926.load_viscometers()
t3 = hb1926.load_table3(as_dataframe=True)
t4 = hb1926.load_table4(as_dataframe=True)
fig4_dig = hb1926.load_records("fig4_yield", as_dataframe=True)
fig5_dig = hb1926.load_records("fig5_stiffness", as_dataframe=True)

bingham_rows = []
for _, r4 in t4[t4["viscometer"].isin(["B3", "B2"])].iterrows():
    v, c, k_tab = str(r4["viscometer"]), float(r4["conc_pct"]), float(r4["K_g_per_cm2"])
    sub = t3[(t3["viscometer"] == v) & np.isclose(t3["conc_pct"], c)]
    dv, lv = float(visc[v]["d_cm"]), float(visc[v]["l_cm"])
    bf = hb1926.bingham_high_pressure_fit(
        sub["P_g_per_cm2"], sub["q_cm3_per_s"], dv, lv, n_top=4, g=hb1926.G_HB1926
    )
    r_oe_of = k_tab / bf["p_intercept_gf_cm2"] if k_tab > 0 else 0.0
    bingham_rows.append(
        {
            "Visc.": v,
            "Conc. (%)": f"{c:.3f}",
            "OE = K (gf/cm^2)": f"{k_tab:.0f}",
            "OF = p (gf/cm^2)": f"{bf['p_intercept_gf_cm2']:.1f}",
            "R = OE/OF": "—" if k_tab == 0 else f"{r_oe_of:.3f}",
            "f (dyn/cm^2)": f"{bf['f_dyn_per_cm2']:.1f}",
            "f (Pa)": f"{bf['f_pa']:.2f}",
            "S (poise)": f"{bf['S_poise']:.4f}",
            "S (mPa*s)": f"{1e3 * bf['S_pa_s']:.2f}",
        }
    )

df_bingham = pd.DataFrame(bingham_rows)
r_1004 = float(df_bingham.loc[df_bingham["Conc. (%)"] == "1.004", "R = OE/OF"].iloc[0])
r_1190 = float(df_bingham.loc[df_bingham["Conc. (%)"] == "1.190", "R = OE/OF"].iloc[0])
assert abs(r_1004 - 0.10) < 0.01 and abs(r_1190 - 0.07) < 0.01

# Verify the extra ASTM Fig. 4 stiffness point (B3, 1.107%, digitised S = 0.0898 P) against Table III top-4 fit
s_b3_1107_fit = float(df_bingham.loc[df_bingham["Conc. (%)"] == "1.107", "S (poise)"].iloc[0])
s_b3_1107_dig = (
    float(
        fig5_dig[
            (fig5_dig["viscometer"] == "B3")
            & np.isclose(fig5_dig["conc_pct"], 1.107)
            & (fig5_dig["quantity"] == "stiffness_S_x1000_dyn_s_per_cm2")
        ]["value"].iloc[0]
    )
    * 1.0e-3
)
print(
    f"ASTM Closure R = OE/OF: 1.004% -> {r_1004:.3f} (printed 0.10), 1.190% -> {r_1190:.3f} (printed 0.07)\n"
    f"B3 1.107% stiffness S: Table III top-4 fit = {s_b3_1107_fit:.4f} P vs ASTM Fig. 4 digitised = {s_b3_1107_dig:.4f} P"
)
assert abs(s_b3_1107_fit - s_b3_1107_dig) / s_b3_1107_dig < 0.05
df_bingham
"""
    ),
    code(
        r"""
# Two-panel figure:
# (a) Exact Buckingham-Reiner dimensionless curve 4*eta_p*q / (pi*R^3*tau_y) vs P / P_y = tau_w / tau_y
# (b) Multi-capillary divergence of Bingham's apparent yield value f (Pa) across O1, O2, B3, B2
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.4, 3.8))

p_norm = np.linspace(0.0, 4.2, 400)
# With radius = 1.0, length = 0.5, tau_y = 1.0, eta_p = 1.0: tau_w = dp * 1 / (2 * 0.5) = dp = P / P_y,
# and 4 * eta_p * q / (pi * R^3 * tau_y) = q / (0.25 * pi) = (P/P_y) - 4/3 + (1/3)*(P/P_y)^(-3) for P/P_y > 1.
q_br_dimless = np.asarray(
    hb1926.buckingham_reiner_flow(p_norm, 1.0, 1.0, 1.0, 0.5), dtype=float
) / (0.25 * np.pi)
q_asymp_dimless = p_norm - 4.0 / 3.0
assert np.isclose(q_br_dimless[-1], 4.2 - 4.0 / 3.0 + (1.0 / 3.0) * (4.2 ** -3), rtol=1e-14)

ax1.plot(p_norm, q_br_dimless, color=COLORS["cobalt"], lw=1.8, label="Exact Buckingham–Reiner curve")
ax1.plot(
    p_norm[p_norm >= 4.0 / 3.0],
    q_asymp_dimless[p_norm >= 4.0 / 3.0],
    ls="--",
    color=COLORS["carmine"],
    lw=1.3,
    label=r"High-$P$ asymptote ($OF = \frac{4}{3}\,OE$)",
)
ax1.plot([1.0], [0.0], "o", color=COLORS["cobalt"], ms=5.5, zorder=4)
ax1.plot([4.0 / 3.0], [0.0], "s", color=COLORS["carmine"], mfc="white", ms=5.5, zorder=4)
ax1.annotate(
    "$E$ ($P / P_y = 1$)",
    xy=(1.0, 0.0),
    xytext=(0.16, 0.56),
    fontsize=8.0,
    color=COLORS["cobalt"],
    arrowprops=dict(arrowstyle="->", lw=0.7, color=COLORS["cobalt"]),
)
ax1.annotate(
    r"$F$ ($P / P_y = 4/3$)",
    xy=(4.0 / 3.0, 0.0),
    xytext=(1.00, 1.02),
    fontsize=8.0,
    color=COLORS["carmine"],
    arrowprops=dict(arrowstyle="->", lw=0.7, color=COLORS["carmine"]),
)
ax1.text(
    0.18,
    2.40,
    "Bingham plastic: $R = \\frac{OE}{OF} \\geq 0.75$\nHB 1926 rubber (B2): $R = 0.07$\u2013$0.10$",
    fontsize=8.0,
    color=INK,
    bbox=dict(boxstyle="round,pad=0.3", fc="#f8f7f4", ec=GRID),
)

ax1.set_xlim(0.0, 4.2)
ax1.set_ylim(0.0, 3.0)
ax1.set_xlabel(r"Dimensionless driving pressure $P / P_y = \tau_w / \tau_y$")
ax1.set_ylabel(r"Dimensionless flow rate $4\eta_p q / (\pi R^3 \tau_y)$")
ax1.set_title(r"(a) Why Bingham's intercept gives $OF = \frac{4}{3}OE$")
ax1.legend(loc="lower right", fontsize=7.6)

# Panel (b): Apparent Bingham yield stress f (Pa) from 1926 Fig. 4 vs Table III top-4 OLS (+)
for v in ("O1", "O2", "B3", "B2"):
    sub4 = fig4_dig[fig4_dig["viscometer"] == v].sort_values("conc_pct")
    xs, ys = pchip_curve(np.r_[0.0, sub4["conc_pct"]], np.r_[0.0, 0.1 * sub4["f_dyn_per_cm2"]])
    ax2.plot(xs, ys, color=INSTR[v]["color"], lw=1.15)
    mark_viscometer(ax2, sub4["conc_pct"], 0.1 * sub4["f_dyn_per_cm2"], v)

for v in ("B3", "B2"):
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

- **Panel (a)** plots the exact dimensionless Buckingham (1921) – Reiner (1926) flow curve $\tilde q = 4\eta_p q / (\pi R^3 \tau_y) = (\tau_w/\tau_y) - \frac{4}{3} + \frac{1}{3}(\tau_w/\tau_y)^{-3}$ with unit asymptotic slope. Because the unyielded central plug shrinks as $\tau_y / \tau_w \to 0$ while contributing the linear stress offset $-\frac{4}{3}P_y$, prolonging the high-pressure asymptote back to the pressure axis lands at $F = \frac{4}{3} E$ ($R_{\infty} = OE / OF = 0.75$), and any finite-pressure tangent lands between $E$ and $\frac{4}{3}E$ ($0.75 < R < 1$). By contrast, Herschel and Bulkley's two concentrated `B2` runs give $R = 0.093 \approx 0.10$ (`1.004%`) and $R = 0.074 \approx 0.07$ (`1.190%`), nearly an order of magnitude below $0.75$.
- **Panel (b)** converts the 1926 yield shear values $f$ of Fig. 4 from $\mathrm{dyn/cm^2}$ to modern SI pascals ($1\ \mathrm{dyn/cm^2} = 0.1\ \mathrm{Pa}$) and overlays our direct top-4 least-squares reconstructions (`+`) from Table III. Unlike the collapsed $\tau_w(\dot\gamma_w)$ master curves of Chapter 3, Bingham's apparent $f$ diverges strongly across the four instruments ($15.7\ \mathrm{Pa}$ in `O1`, $18.8\ \mathrm{Pa}$ in `B3`, and $23.5\ \mathrm{Pa}$ in `B2` at $c \approx 1.2\%$) because `B2` operates at higher wall shear stresses where a tangent to a shear-thinning curve intercepts the pressure axis much farther to the right.

## Conceptual Exploration & Self-Check Questions

<details>
<summary><b>Self-Check 1:</b> Why did Herschel and Bulkley state on p. 294 that Eq. (7) for stiffness S cannot be derived from Bingham's constitutive law "unless there is slip at the walls of the capillary"?</summary>

If a material slipped rigidly at the capillary wall as a solid plug without internal shear deformation (pure wall-friction slip velocity $u_s \propto \tau_w - f$), then flow $q = \pi R^2 u_s$ would be strictly linear in $P - p$ right down to the onset pressure $p$. Under true no-slip laminar shear of a Bingham plastic, however, the plug radius $r_p = (\tau_y / \tau_w) R$ varies with pressure, generating the nonlinear $\frac{1}{3}(\tau_y / \tau_w)^4$ Buckingham–Reiner term and shifting the high-pressure intercept to $\frac{4}{3}P_y$.
</details>

<details>
<summary><b>Self-Check 2:</b> Does the ratio R = OE / OF depend on whether gravity is taken as g = 981.0 cm/s² or g_n = 980.665 cm/s²?</summary>

No. Both $OE = K$ and $OF = p = -\text{intercept}/\text{slope}$ are determined purely in units of manometer/head pressure ($\mathrm{gf/cm^2}$) from $(P, q)$, so the gravity factor $g$ cancels identically in $R = OE / OF$, whereas dimensional $f$ ($\mathrm{Pa}$) and $S$ ($\mathrm{Pa\cdot s}$) shift by exactly $981.0 / 980.665 - 1 = +0.0342\%$.
</details>

## Exercises

1. **Spurious Bingham $f$ of a yield-free power-law fluid:** Prove analytically that drawing a tangent at operating pressure $P_0$ to a yield-free power-law curve $q = k P^n$ ($n > 1$) produces an apparent pressure intercept $p_{\mathrm{tan}} = \frac{n - 1}{n} P_0$ and apparent yield stress $f_{\mathrm{tan}} = \frac{n - 1}{n}\tau_w(P_0)$, and test this prediction against all 10 `B3` and `B2` series in Table III.
2. **Finite-pressure Buckingham–Reiner bias in both $\tau_y$ and $\eta_p$:** For a true Bingham plastic tested up to $\tau_w / \tau_y = 2.5$ ($\xi = 0.4$), compute the exact percentage overestimate in both $\tau_y$ (if $f$ is used without the $3/4$ Buckingham factor) and $\eta_p$ (if stiffness $S$ is taken from the local tangent slope).
3. **Quantifying the 1926 CGS (`g = 981 cm/s²`) vs modern SI (`g_n = 980.665 cm/s²`) metrological shift:** Evaluate $(f_{\mathrm{Pa}}, S_{\mathrm{Pa\cdot s}}, R)$ across Table III under both `G_HB1926` and `G_STD`, verifying exact invariance of $R = OE / OF$ and exact $+0.03416\%$ scaling of $f$ and $S$.
"""
    ),
]
