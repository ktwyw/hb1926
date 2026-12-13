"""Chapter 02: Dryden's Footnote and the Missing Aspect-Ratio Factor in I."""
from __future__ import annotations

from lessons._preamble import BOOTSTRAP_CELL, code, md, nav_header

CELLS: list[tuple[str, str]] = [
    md(
        nav_header(2, prereqs="Chapter 1, cylindrical momentum balance, SymPy / NumPy", study_time="45–60 min")
        + r"""

# 2. Dryden's Footnote: The Constitutive Law Behind $q = k P^n$ and the $(L/d)^{n-1}$ Geometry Factor

In Footnote 12 of the German paper (*Kolloid-Zeitschrift* **39**, 297, 1926 — omitted from the ASTM paper), Herschel and Bulkley record a theoretical result communicated by their Bureau of Standards colleague Hugh L. Dryden (1898–1965): if a yield-free fluid obeys the power-law shear relation

$$
\tau = (\mu\,\dot\gamma)^{1/n},
$$

then steady laminar Poiseuille flow through a circular tube of diameter $d$ and length $L$ obeys $q = k P^n$ (Eq. 8) with

$$
\mu\,k = \frac{\pi}{(n + 3)\,2^{2n + 3}}\left(\frac{g}{L}\right)^n d^{n + 3}. \tag{9a}
$$

(In the 1926 German print, the parentheses around $n + 3$ were dropped, producing `$n + 3 \cdot 2^{2n+3}$`.) Yet four paragraphs later, Herschel and Bulkley grouped capillary geometry using the Newtonian Poiseuille factor $d^4/L$:

$$
\frac{d^4}{L}\cdot\frac{(P - K)^n}{q} = I, \tag{12}
$$

tentatively assuming $I$ to be independent of capillary dimensions. In this chapter we derive Dryden's Eq. (9a) symbolically and analytically, prove that $I$ retains an uncompensated aspect-ratio factor $(L/d)^{n-1}$, and show across all four 1926 viscometers (`O1`, `O2`, `B3`, `B2`) how transforming $I$ into true power-law material properties collapses the multi-capillary spread.

## Learning Objectives

After completing this chapter, you will be able to:

1. **Conceptual & Mathematical:** Derive Dryden's Eq. (9a) from the exact axial momentum balance $\tau(r) = \tau_w (r / R)$ and integration by parts of the volumetric flux $q = \pi \int_0^R r^2 \dot\gamma(r)\,\mathrm{d}r$.
2. **Algorithmic:** Prove algebraically and symbolically in `SymPy` that Herschel and Bulkley's empirical parameter $I$ scales with capillary aspect ratio as $I \propto \mu\,(L/d)^{n-1}$, becoming geometry-invariant only in the Newtonian limit $n = 1$.
3. **Verification:** Demonstrate across the 20 zero-$K$ series of Table IV that converting $(n, I)$ into true power-law consistency $K_{\mathrm{PL}}$ (at matched $n$) and steady shear viscosity $\eta(\dot\gamma_{\mathrm{ref}} = 1000\ \mathrm{s^{-1}})$ ($\mathrm{mPa\cdot s}$) removes the $(L/d)^{n-1}$ offset between wide (`B3`, $L/d = 98.2$) and narrow (`B2`, $L/d = 211.9$) capillaries.
"""
    ),
    md(
        r"""
## Physical Principles: Exact Power-Law Tube Integration vs Eq. (12)

For steady, axisymmetric, fully developed laminar flow driven by effective pressure $P$ (in $\mathrm{gf/cm^2}$, so $\Delta p = g P$ in $\mathrm{dyn/cm^2}$) through a tube of radius $R = d/2$ and length $L$, balancing pressure force $\pi r^2 g P$ against shear force $2\pi r L \tau(r)$ on any coaxial cylinder of radius $r \leq R$ gives the constitutive-independent stress distribution:

$$
\tau(r) = \frac{g P r}{2 L} = \tau_w\,\frac{r}{R}, \qquad \tau_w = \frac{g P d}{4 L}.
$$

Under no-slip at the wall ($u_z(R) = 0$), integration by parts relates volumetric flow rate $q$ directly to the local shear rate $\dot\gamma(r) = -\mathrm{d}u_z/\mathrm{d}r$:

$$
q = \int_0^R 2\pi r\,u_z(r)\,\mathrm{d}r = \pi \int_0^R r^2\,\dot\gamma(r)\,\mathrm{d}r = \frac{\pi R^3}{\tau_w^3}\int_0^{\tau_w} \tau^2\,\dot\gamma(\tau)\,\mathrm{d}\tau.
$$

Substituting Dryden's power-law assumption $\dot\gamma(\tau) = \tau^n / \mu$ yields

$$
q = \frac{\pi R^3}{\mu\,(n + 3)}\,\tau_w^n = \frac{\pi}{(n + 3)\,2^{2n + 3}\,\mu}\left(\frac{g}{L}\right)^n d^{n + 3}\,P^n,
$$

which is $q = k P^n$ with Eq. (9a). Comparing $k = q / P^n = (d^4 / L) / I$ from Eq. (12) (for $K = 0$) with Eq. (9a) cancels $d^4 / L$ and isolates what sits inside $I$:

$$
I = \frac{d^4 / L}{k} = \frac{(n + 3)\,2^{2n + 3}}{\pi g^n}\,\mu\,\left(\frac{L}{d}\right)^{n - 1}.
$$

In modern Ostwald–de Waele notation (de Waele, 1923; Ostwald, 1925), $\tau = K_{\mathrm{PL}}\dot\gamma^m$ with flow-behaviour index $m = 1/n$ and consistency index $K_{\mathrm{PL}} = \mu^{1/n}$ in $\mathrm{dyn\cdot s^m/cm^2}$ (or $0.1\,\mu^{1/n}$ in $\mathrm{Pa\cdot s^m}$). Even for an ideal power-law liquid with zero wall slip and zero end error, two capillaries $1$ and $2$ with different aspect ratios $L/d$ must produce different values of $I$:

$$
\frac{I_2}{I_1} = \left(\frac{L_2 / d_2}{L_1 / d_1}\right)^{n - 1}.
$$

## Inside the Algorithm: Symbolic Verification & Four-Capillary Test

1. **Symbolic verification (`SymPy`):** Integrate $\frac{\pi R^3}{\tau_w^3}\int_0^{\tau_w} \tau^2 (\tau^n / \mu)\,\mathrm{d}\tau$ symbolically for $n > 0$, substitute $R = d/2$, and verify algebraic identity with Eq. (9a) and the Newtonian Hagen–Poiseuille limit at $n = 1$.
2. **All-capillary aspect-ratio audit (`O1`, `O2`, `B3`, `B2`):** Comparing `B3` ($L/d = 98.2$) against `B2` ($L/d = 211.9$, ratio $2.157$) provides a $2.16\times$ aspect-ratio lever arm. At $c \approx 0.69\%$ ($n = 1.23, K = 0$ in both `B3` and `B2`), Eq. (9a) predicts $I_{\mathrm{B2}} / I_{\mathrm{B3}} = 2.157^{0.23} = 1.193$ ($+19.3\%$), explaining almost the entire $+13.7\%$ excess of $I_{\mathrm{B2}} = 0.00755$ over $I_{\mathrm{B3}} = 0.00664$ in Table IV.

> **Numerical Watch-Outs:**
> - **Exponent-dependent units of $K_{\mathrm{PL}}$ ($\mathrm{Pa\cdot s^m}$):** Numerically, $K_{\mathrm{PL}}$ equals the shear stress $\tau$ evaluated at $\dot\gamma = 1\ \mathrm{s^{-1}}$ — more than three decades below the actual operating shear rates of Table III ($\dot\gamma_w \sim 500$ to $6000\ \mathrm{s^{-1}}$). If two instruments report slightly different rounded exponents (e.g. $n = 1.15$ vs $1.14$ at $c \approx 0.40\%$, or $1.27$ vs $1.28$ at $c \approx 0.80\%$), their $K_{\mathrm{PL}}$ values carry different fractional time units $\mathrm{s^m}$ and diverge upon 3-decade extrapolation to $1\ \mathrm{s^{-1}}$. Evaluating steady shear viscosity $\eta(\dot\gamma_{\mathrm{ref}}) = K_{\mathrm{PL}}\dot\gamma_{\mathrm{ref}}^{m-1}$ at a representative operating shear rate $\dot\gamma_{\mathrm{ref}} = 1000\ \mathrm{s^{-1}}$ compares all four viscometers in identical physical units ($\mathrm{mPa\cdot s}$) without extrapolation leverage.
"""
    ),
    code(BOOTSTRAP_CELL),
    code(
        r"""
# Symbolic verification of Dryden's Eq. (9a) and the residual (L/d)^(n-1) factor in I
import sympy as sp

R, d, L, g_sym, P, mu, n_sym, tau = sp.symbols("R d L g P mu n tau", positive=True)
tau_w_sym = g_sym * P * R / (2 * L)
q_sym = sp.simplify(
    (sp.pi * R ** 3 / tau_w_sym ** 3) * sp.integrate((tau ** 2) * (tau ** n_sym / mu), (tau, 0, tau_w_sym))
)
k_sym = sp.simplify((q_sym / (P ** n_sym)).subs(R, d / 2))
mu_k_eq9a = sp.pi / ((n_sym + 3) * (2 ** (2 * n_sym + 3))) * ((g_sym / L) ** n_sym) * (d ** (n_sym + 3))

ratio_check = sp.simplify((mu * k_sym) / mu_k_eq9a)
poiseuille_limit = sp.simplify((mu * k_sym).subs(n_sym, 1))
i_expr = sp.simplify(((d ** 4 / L) / k_sym))

print("Derived mu * k     :", sp.simplify(mu * k_sym))
print("n = 1 limit (mu*k) :", poiseuille_limit)
print("Implied I(mu, L/d) :", i_expr)

assert ratio_check == 1
assert sp.simplify(poiseuille_limit - sp.pi * g_sym * (d ** 4) / (128 * L)) == 0
"""
    ),
    code(
        r"""
# Quantitative test across all 20 K = 0 series in Table IV (O1, O2, B3, B2)
visc = hb1926.load_viscometers()
t4 = hb1926.load_table4(as_dataframe=True)

gd_ref = 1000.0  # representative operating shear rate (s^-1)
records = []
for _, r in t4[t4["K_g_per_cm2"] == 0].iterrows():
    v = str(r["viscometer"])
    vd = visc[v]
    dry = hb1926.dryden_power_law_parameters(
        float(r["I"]),
        float(r["n"]),
        float(vd["d_cm"]),
        float(vd["l_cm"]),
        g=hb1926.G_HB1926,
        d4_over_l_cm3=float(vd["d4_over_l_cm3_printed"]),
    )
    m_val = float(dry["m"])
    k_pl = float(dry["K_PL_pa_s_m"])
    eta_1000_mpas = 1.0e3 * k_pl * (gd_ref ** (m_val - 1.0))
    records.append(
        {
            "viscometer": v,
            "L_over_d": float(vd["L_over_d"]),
            "conc_pct": float(r["conc_pct"]),
            "n": float(r["n"]),
            "m": m_val,
            "I": float(r["I"]),
            "L_d_factor": float(dry["L_over_d_power_n_minus_1"]),
            "mu_cgs": float(dry["mu_dryden_cgs"]),
            "K_PL_pa_s_m": k_pl,
            "eta_1000_mpas": eta_1000_mpas,
        }
    )

df_dry = pd.DataFrame(records)

# Matched-concentration multi-capillary comparisons (reporting full-range spread (max-min)/mean):
comp_rows = []
for label_grp, mask in (
    ("c ≈ 0.40% (O1, O2, B2; n=1.14–1.15)", (df_dry["conc_pct"] > 0.39) & (df_dry["conc_pct"] < 0.41)),
    ("c ≈ 0.59% (O1, O2, B3; n=1.18–1.19)", (df_dry["conc_pct"] > 0.58) & (df_dry["conc_pct"] < 0.61)),
    ("c ≈ 0.69% (B3 vs B2; same n=1.23)", (df_dry["conc_pct"] > 0.68) & (df_dry["conc_pct"] < 0.70)),
    ("c = 0.793% (O1 vs O2; same n=1.27)", (df_dry["viscometer"].isin(["O1", "O2"])) & np.isclose(df_dry["conc_pct"], 0.793)),
):
    sub = df_dry[mask]
    i_spread = 100.0 * (sub["I"].max() - sub["I"].min()) / sub["I"].mean()
    k_spread = 100.0 * (sub["K_PL_pa_s_m"].max() - sub["K_PL_pa_s_m"].min()) / sub["K_PL_pa_s_m"].mean()
    eta_spread = 100.0 * (sub["eta_1000_mpas"].max() - sub["eta_1000_mpas"].min()) / sub["eta_1000_mpas"].mean()
    comp_rows.append(
        {
            "Concentration group": label_grp,
            "L/d span": f"{sub['L_over_d'].min():.1f}–{sub['L_over_d'].max():.1f}",
            "Raw I spread (%)": f"{i_spread:.2f}",
            "K_PL spread (%)": f"{k_spread:.2f}",
            "η(1000 s^-1) spread (%)": f"{eta_spread:.2f}",
            "η spread reduction": f"{i_spread / eta_spread:.1f}x",
        }
    )

df_comp = pd.DataFrame(comp_rows).set_index("Concentration group")
assert float(df_comp.loc["c ≈ 0.59% (O1, O2, B3; n=1.18–1.19)", "K_PL spread (%)"]) < 0.6
assert float(df_comp.loc["c ≈ 0.69% (B3 vs B2; same n=1.23)", "η(1000 s^-1) spread (%)"]) < 3.6
assert float(df_comp.loc["c = 0.793% (O1 vs O2; same n=1.27)", "η(1000 s^-1) spread (%)"]) < 1.5
df_comp
"""
    ),
    code(
        r"""
# Two-panel publication visualization:
# (a) Dryden consistency K_PL across all 4 viscometers (log scale vs concentration)
# (b) Direct aspect-ratio collapse at matched concentrations (normalised to group mean)
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.3, 3.7))

c_grid = np.linspace(0.18, 1.23, 200)
slope_k, int_k = np.polyfit(df_dry["conc_pct"], np.log(df_dry["K_PL_pa_s_m"]), 1)
ax1.plot(c_grid, np.exp(slope_k * c_grid + int_k), color=INK2, lw=1.1, label="Exponential trend")

for v in ("O1", "O2", "B3", "B2"):
    sub = df_dry[df_dry["viscometer"] == v]
    mark_viscometer(
        ax1,
        sub["conc_pct"],
        sub["K_PL_pa_s_m"],
        v,
        label=f"{INSTR[v]['label']} ($L/d = {visc[v]['L_over_d']:.0f}$)",
    )

ax1.set_yscale("log")
ax1.set_xlim(0.14, 1.26)
ax1.set_xlabel("Rubber concentration (wt %)")
ax1.set_ylabel(r"Dryden power-law consistency $K_{\mathrm{PL}}$ ($\mathrm{Pa\cdot s^m}$)")
ax1.set_title(r"(a) True power-law consistency $K_{\mathrm{PL}} = 0.1\,\mu^{1/n}$")
ax1.legend(loc="lower right", fontsize=7.8)

# Panel (b): Normalised I / <I> vs K_PL / <K_PL> against aspect ratio L/d for c ≈ 0.59% and c ≈ 0.69%
sub_69 = df_dry[(df_dry["conc_pct"] > 0.68) & (df_dry["conc_pct"] < 0.70)].sort_values("L_over_d")
ld_curve = np.linspace(90.0, 225.0, 100)
n_69 = 1.23
ld_ref = float(np.sqrt(sub_69["L_over_d"].iloc[0] * sub_69["L_over_d"].iloc[1]))
ax2.plot(
    ld_curve,
    (ld_curve / ld_ref) ** (n_69 - 1.0),
    ls="--",
    color=INK2,
    lw=1.1,
    label=r"Predicted $(L/d)^{n-1}$ drift ($n=1.23$)",
)
ax2.axhline(1.0, color=INK, lw=0.9)

ax2.plot(
    sub_69["L_over_d"],
    sub_69["I"] / sub_69["I"].mean(),
    "o-",
    color=COLORS["cobalt"],
    mfc="white",
    lw=1.3,
    label=r"1926 empirical $I / \bar{I}$ ($c \approx 0.69\%$)",
)
ax2.plot(
    sub_69["L_over_d"],
    sub_69["K_PL_pa_s_m"] / sub_69["K_PL_pa_s_m"].mean(),
    "s-",
    color=COLORS["carmine"],
    lw=1.3,
    label=r"Dryden $K_{\mathrm{PL}} / \bar{K}_{\mathrm{PL}}$ ($c \approx 0.69\%$)",
)

sub_59 = df_dry[(df_dry["conc_pct"] > 0.58) & (df_dry["conc_pct"] < 0.61)].sort_values("L_over_d")
ax2.plot(
    sub_59["L_over_d"],
    sub_59["K_PL_pa_s_m"] / sub_59["K_PL_pa_s_m"].mean(),
    "^-",
    color=COLORS["plum"],
    mfc="white",
    lw=1.1,
    label=r"Dryden $K_{\mathrm{PL}} / \bar{K}_{\mathrm{PL}}$ ($c \approx 0.59\%$)",
)

ax2.set_xlim(88.0, 225.0)
ax2.set_ylim(0.88, 1.13)
ax2.set_xlabel("Capillary aspect ratio $L / d$")
ax2.set_ylabel("Value normalised by group mean")
ax2.set_title("(b) Removal of $(L/d)^{n-1}$ instrument bias")
ax2.legend(loc="upper left", fontsize=7.6)

fig.tight_layout()
plt.show()
"""
    ),
    md(
        r"""
### How to Read This Figure

- **Panel (a)** converts all 20 zero-$K$ entries of Table IV from the empirical instrument-dependent parameter $I$ into the modern SI power-law consistency index $K_{\mathrm{PL}} = 0.1\,\mu^{1/n}$ ($\mathrm{Pa\cdot s^m}$, with $m = 1/n$). From $0.20\%$ to $0.80\%$ rubber concentration, all four viscometers—spanning aspect ratios from $L/d = 98$ (`B3`) to $L/d = 212$ (`B2`)—fall onto a single exponential trend across nearly two decades of consistency. Above $1.0\%$, the open-top Ostwald points (`O1`, `O2`) sit systematically above `B3`, reflecting benzene evaporation during high-pressure air blow-through noted on p. 295.
- **Panel (b)** isolates the pure geometric test at $c \approx 0.69\%$ (`B3` at $0.693\%$ vs `B2` at $0.692\%$, both with $n = 1.23$ and $K = 0$) and at $c \approx 0.59\%$ (`B3`, `O2`, `O1`). On raw $I$, moving from $L/d = 98.2$ (`B3`) to $L/d = 211.9$ (`B2`) produces a $+13.70\%$ relative jump ($12.83\%$ mean-normalised spread) along the dashed $(L/d)^{n-1}$ drift line; transforming via Dryden's Eq. (9a) reduces that relative jump by $4\times$ to $3.46\%$ ($3.52\%$ mean-normalised spread), and reduces the `O1` vs `O2` gap at $0.793\%$ ($n = 1.27$) by $5.6\times$ from $7.55\%$ to $1.36\%$.

## Conceptual Exploration & Self-Check Questions

<details>
<summary><b>Self-Check 1:</b> Why did Farrow and Lowe (1923) and Herschel and Bulkley (1926) miss the (L/d)^(n-1) factor in Eq. (9) and Eq. (12)?</summary>

In Newtonian Hagen–Poiseuille flow ($n = 1$), $q = \frac{\pi g d^4}{128 L \mu} P$, so capillary geometry enters solely through $d^4 / L$. Farrow and Lowe simply replaced $g P$ by $(g P)^n$ outside $d^4 / L$, overlooking that the wall shear stress $\tau_w = g P d / (4 L)$ raises $(d / L)$ to the power $n$, while integrating across the cross-section contributes $\pi R^3 \propto d^3$, giving $d^{n+3} / L^n = (d^4 / L)(d / L)^{n-1}$. Because `O1` and `O2` had very similar aspect ratios ($L/d = 151.7$ vs $122.6$, where $1.237^{n-1} \approx 1.02$ to $1.06$), the missing $(L/d)^{n-1}$ factor remained small until narrow `B2` ($L/d = 211.9$) was compared against wide `B3` ($L/d = 98.2$).
</details>

<details>
<summary><b>Self-Check 2:</b> Why can K_PL appear more scattered than η(1000 s⁻¹) when comparing two series with n = 1.15 and n = 1.14?</summary>

Because $K_{\mathrm{PL}} = \tau(\dot\gamma = 1\ \mathrm{s^{-1}})$ extrapolates a curve measured near $\dot\gamma \approx 10^3\ \mathrm{s^{-1}}$ back by three decades to $1\ \mathrm{s^{-1}}$: changing $m = 1/n$ by $\Delta m = 1/1.14 - 1/1.15 = +0.0076$ shifts $K_{\mathrm{PL}} = \eta(10^3)\cdot(10^3)^{1 - m}$ by $1000^{-0.0076} \approx -5.1\%$ even when both instruments measure the exact same viscosity at $1000\ \mathrm{s^{-1}}$.
</details>

## Exercises

1. **Direct raw-data power-law fit on `B3` vs `B2` at $c \approx 0.69\%$:** Fit $K_{\mathrm{PL}}$ directly to the raw Table III $(P, q)$ points of `B3` ($0.693\%$) and `B2` ($0.692\%$) with common exponent $m = 1 / 1.23$, apply the concentration-trend adjustment for $\Delta c = 0.001\%$, and verify the residual inter-capillary discrepancy.
2. **Magnitude of $(L/d)^{n-1}$ bias between a short extrusion die and a long viscometer:** For a strongly shear-thinning polymer solution with $n = 2.5$ ($m = 0.40$), compute $I_{\mathrm{long}} / I_{\mathrm{short}}$ predicted by Eq. (9a) between a short capillary die ($L/d = 10$) and Bingham No. 2 ($L/d = 211.9$), and verify your analytical ratio by simulating both tubes with `hb1926.herschel_bulkley_capillary_flow` at $\tau_y = 0$.
3. **Eliminating unit-extrapolation leverage via reference shear-rate viscosity $\eta(\dot\gamma_{\mathrm{ref}})$:** Across the $c \approx 0.40\%$ (`O1, O2, B2`) and $c \approx 0.80\%$ (`O1, O2, B3`) groups where Table IV prints slightly different rounded $n$ values, sweep $\dot\gamma_{\mathrm{ref}} \in [1, 10^4]\ \mathrm{s^{-1}}$ and determine the shear-rate band where inter-instrument viscosity spread $\eta(\dot\gamma_{\mathrm{ref}}) = K_{\mathrm{PL}}\dot\gamma_{\mathrm{ref}}^{m-1}$ reaches its minimum.
"""
    ),
]
