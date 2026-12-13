"""Chapter 05: Exact Herschel-Bulkley Capillary Plug-Flow Law vs the 1926 Pipe Formula."""
from __future__ import annotations

from lessons._preamble import BOOTSTRAP_CELL, code, md, nav_header

CELLS: list[tuple[str, str]] = [
    md(
        nav_header(5, prereqs="Chapters 1–4, beta-type integrals, nonlinear least squares", study_time="60 min")
        + r"""

# 5. Exact Herschel–Bulkley Capillary Plug-Flow Law vs the 1926 Empirical Pipe Formula

A recurring historical irony surrounds the 1926 papers of Winslow H. Herschel and Ronald Bulkley. Today, rheology textbooks write the **Herschel–Bulkley constitutive equation** in simple shear as a three-parameter local relation between shear stress $\tau$ ($\mathrm{Pa}$) and shear rate $\dot\gamma$ ($\mathrm{s^{-1}}$):

$$
\tau = \tau_y + K_{\mathrm{HB}}\,\dot\gamma^m \quad (\tau > \tau_y), \qquad \dot\gamma = 0 \quad (\tau \leq \tau_y),
$$

with true yield stress $\tau_y \geq 0$ ($\mathrm{Pa}$), consistency index $K_{\mathrm{HB}} > 0$ ($\mathrm{Pa\cdot s^m}$), and flow-behaviour index $m > 0$ ($m < 1$ for shear thinning). Yet neither 1926 paper ever writes this local stress–shear-rate equation. Instead, Herschel and Bulkley wrote an **empirical tube-flow relation**, Eq. (12) (ASTM Eq. 6):

$$
\frac{d^4}{L}\cdot\frac{(P - K)^n}{q} = I \qquad \Longleftrightarrow \qquad q = \frac{d^4}{L\,I}\,(P - K)^n.
$$

Two foundational questions immediately arise for a centenary computational analysis:

1. **Exact tube integration:** If a material obeys the modern local constitutive law $\tau = \tau_y + K_{\mathrm{HB}}\dot\gamma^m$, what is its **exact** laminar Poiseuille flow curve $q(\Delta p)$ and radial velocity profile $u_z(r)$ in a circular capillary—and does it reduce to $(P - K)^n$?
2. **Physical nature of the 1926 rubber solutions and $K$ in Bingham No. 2:** Why did Herschel and Bulkley find $K = 0$ across all runs in the wider capillaries (`B3`, `O1`, `O2`) and at low concentrations in `B2`, yet report $K = 10$ and $15\ \mathrm{gf/cm^2}$ at `1.004%` and `1.190%` in narrow, long `B2` ($d = 0.0689\ \mathrm{cm}, L = 14.6\ \mathrm{cm}$), leading to Summary 6 (*"a third constant can be calculated from it"*) and their ASTM Closure (p. 633) contrasting polymer emulsoids against concentrated suspensions?

## Learning Objectives

After completing this chapter, you will be able to:

1. **Conceptual & Mathematical:** Derive the exact closed-form volumetric flow rate $q(\Delta p)$ and plug-core velocity profile $u_z(r)$ of a Herschel–Bulkley fluid ($\tau = \tau_y + K_{\mathrm{HB}}\dot\gamma^m$) in a circular tube, unifying Hagen–Poiseuille ($\tau_y = 0, m = 1$), Buckingham–Reiner ($\tau_y > 0, m = 1$), and Dryden's Eq. (9a) ($\tau_y = 0, m = 1/n$).
2. **Algorithmic:** Verify the closed-form solver to machine precision against 64-point endpoint-regularised Gauss–Legendre quadrature and second-order $O(h^2)$ radial midpoint ODE integration, and prove why the evolving plug radius $r_p = (\tau_y / \tau_w) R$ produces an asymptotic apparent pressure offset $K_{\mathrm{eff}} = \frac{a + 3}{a + 2} P_y > P_y$ ($a = 1/m$).
3. **Verification:** Fit the exact constitutive law to both single-batch `B2` and joint `B3 + B2` data, demonstrating honestly that $0.4\%$ to $1.2\ \mathrm{wt\%}$ rubber–benzene solutions are predominantly power-law polymer solutions with at most a weak $\tau_y \lesssim 1.6\ \mathrm{Pa}$ threshold amplified $2.16\times$ by `B2`'s high aspect ratio $L/d = 211.9$.
"""
    ),
    md(
        r"""
## Physical Principles: Exact Herschel–Bulkley Capillary Poiseuille Mechanics

Consider steady laminar no-slip flow of a Herschel–Bulkley fluid ($\tau = \tau_y + K_{\mathrm{HB}}\dot\gamma^m$, with $a = 1/m > 0$) in a tube of radius $R = d/2$ and length $L$ under pressure drop $\Delta p > 0$, producing wall stress $\tau_w = \Delta p\,R / (2L)$ and radial stress $\tau(r) = \tau_w (r / R)$.

When $\tau_w \leq \tau_y$ ($\Delta p \leq \Delta p_y = 4 L \tau_y / d$), the shear stress nowhere exceeds $\tau_y$ and $q = 0$. When $\tau_w > \tau_y$, let $\xi = \tau_y / \tau_w = \Delta p_y / \Delta p \in [0, 1)$ denote the **dimensionless plug radius** $r_p / R = \xi$:

- **Inner solid plug core ($0 \leq r \leq \xi R$):** $\tau(r) \leq \tau_y$, so $\dot\gamma(r) = 0$ and the core translates rigidly at uniform velocity $u_{\mathrm{plug}}$.
- **Outer sheared annulus ($\xi R < r \leq R$):** $\dot\gamma(r) = -\mathrm{d}u_z/\mathrm{d}r = \left[\frac{\tau_w}{K_{\mathrm{HB}}}\left(\frac{r}{R} - \xi\right)\right]^a$. Integrating inward from $u_z(R) = 0$ yields the **exact radial velocity profile**:

$$
u_z(r) = \frac{R}{a + 1}\left(\frac{\tau_w}{K_{\mathrm{HB}}}\right)^a \left[(1 - \xi)^{a + 1} - \max\!\left(\frac{r}{R} - \xi,\,0\right)^{a + 1}\right].
$$

Substituting $\dot\gamma(\tau) = [(\tau - \tau_y)/K_{\mathrm{HB}}]^a$ into $q = (\pi R^3 / \tau_w^3)\int_{\tau_y}^{\tau_w} \tau^2 \dot\gamma(\tau)\,\mathrm{d}\tau$ and expanding $\tau^2 = [(\tau - \tau_y) + \tau_y]^2$ produces a three-term beta-type integral that evaluates in closed form to the **exact Herschel–Bulkley capillary flow law**:

$$
q = \pi R^3 \left(\frac{\tau_w}{K_{\mathrm{HB}}}\right)^a (1 - \xi)^{a + 1} \left[\frac{(1 - \xi)^2}{a + 3} + \frac{2\xi(1 - \xi)}{a + 2} + \frac{\xi^2}{a + 1}\right].
$$

### Why Eq. (12) Differs from the Exact Capillary Integral

Factoring $\tau_w^a (1 - \xi)^a = (\tau_w - \tau_y)^a \propto (P - P_y)^a$ out of the exact flow equation isolates the **evolving-plug geometry polynomial** $\mathcal{G}(\xi; a)$:

$$
q = \frac{\pi R^3}{a + 3}\left(\frac{\tau_w - \tau_y}{K_{\mathrm{HB}}}\right)^a \mathcal{G}(\xi; a),
$$

where algebraic simplification gives the exact cubic polynomial

$$
\mathcal{G}(\xi; a) = (a + 3)(1 - \xi)\left[\frac{(1 - \xi)^2}{a + 3} + \frac{2\xi(1 - \xi)}{a + 2} + \frac{\xi^2}{a + 1}\right] = (1 - \xi)\left[1 + \frac{2}{a + 2}\,\xi + \frac{2}{(a + 1)(a + 2)}\,\xi^2\right].
$$

Three exact limiting identities follow directly from this closed polynomial:

- **High-pressure asymptote ($\xi \to 0, \tau_w \gg \tau_y$):** Expanding $(1 - \xi)[1 + \frac{2}{a+2}\xi + O(\xi^2)] = 1 - \frac{a}{a + 2}\xi + O(\xi^2)$ gives $(P - P_y)^a \mathcal{G}(\xi; a) = P^a [1 - a \frac{a + 3}{a + 2}\frac{P_y}{P} + O(\xi^2)] \approx \bigl(P - \frac{a + 3}{a + 2}P_y\bigr)^a$. Thus fitting an empirical shifted power law $(P - K)^a$ at high pressure estimates an effective offset $K_{\mathrm{eff}} \approx \frac{a + 3}{a + 2} P_y > P_y$.
  - For $m = 1$ ($a = 1$, Bingham plastic), $\frac{a + 3}{a + 2} = \frac{4}{3}$, recovering **Buckingham–Reiner's $\frac{4}{3}P_y$ intercept**.
  - For $\tau_y = 0$ ($\xi = 0$), $\mathcal{G}(0; a) = 1$, recovering **Dryden's 1926 Eq. (9a)** with $a = n$ and $K_{\mathrm{HB}}^n = \mu$.
- **Near-yield onset ($\xi \to 1^-$):** $\mathcal{G}(\xi; a) \sim \frac{a + 3}{a + 1}(1 - \xi) \propto (P - P_y)^1$, so just above yield $q \propto (P - P_y)^{a + 1}$, one full power steeper than $(P - P_y)^a$.

## Inside the Algorithm

1. **Solver verification:** Cross-check `hb1926.herschel_bulkley_capillary_flow` against 64-point endpoint-regularised Gauss–Legendre quadrature and verify $O(h^2)$ convergence (`p ≈ 2.00`) of the independent radial midpoint ODE solver across $N = 32, 64, 128, 256, 512$ cells.
2. **Constitutive fitting (`B2` single batch & `B3 + B2` joint bands):** Fit $(\tau_y, K_{\mathrm{HB}}, m)$ in SI units and examine both the $2.16\times$ yield-pressure amplification $P_y / \tau_y = 4 L / (g_n \cdot 0.1 \cdot d)$ of `B2` vs `B3` ($8.64$ vs $4.01\ (\mathrm{gf/cm^2})/\mathrm{Pa}$) and why unconstrained multi-capillary fits on $0.4\%$ to $1.2\ \mathrm{wt\%}$ rubber solutions settle at $\tau_y = 0\ \mathrm{Pa}$.

> **Numerical Watch-Outs:**
> - **Algebraic branch point at the plug boundary $r = r_p$:** For $m < 1$ ($a = 1/m > 1$ non-integer), $\dot\gamma(r) \propto (r - r_p)^a$ has unbounded second or third derivatives at $r = r_p^+$, degrading raw polynomial Gauss–Legendre quadrature on $[r_p, R]$ to $\sim 10^{-11}$. Applying the quadratic coordinate map $r = r_p + (R - r_p) u^2$ ($u \in [0, 1]$, Jacobian $2(R - r_p) u$) regularises the integrand to $u^{2a + 1}$ and restores machine precision ($< 10^{-14}$).
> - **Weak yield identifiability when $\tau_{w,\min} \gg \tau_y$:** In `B2`, the lowest measured wall stresses are $24.6\ \mathrm{Pa}$ (`1.004%`) and $14.4\ \mathrm{Pa}$ (`1.190%`) — ten times larger than $\tau_y \sim 1.3$ to $1.6\ \mathrm{Pa}$. Consequently, the log-flow objective surface is very shallow along $\tau_y$, and pooling two separately weighed solution batches (`1.210%` in `B3` vs `1.190%` in `B2`, differing by $\sim 9\%$ in viscosity) overwhelms a sub-2 Pa yield signal unless batch concentration scaling is accounted for.
"""
    ),
    code(BOOTSTRAP_CELL),
    code(
        r"""
# 1. Verify exact closed-form Herschel-Bulkley solver against 64-pt Gauss-Legendre & O(h^2) radial ODE refinement
dp_test, ty_test, khb_test, m_test = 3200.0, 2.2, 0.85, 0.72
r_test, l_test = 5.0e-4, 0.12

q_closed = float(
    hb1926.herschel_bulkley_capillary_flow(dp_test, ty_test, khb_test, m_test, r_test, l_test)
)
q_gauss = hb1926.herschel_bulkley_capillary_flow_numerical(
    dp_test, ty_test, khb_test, m_test, r_test, l_test, n_cells=64, method="gauss_legendre"
)
rel_err_gl = abs(q_gauss - q_closed) / q_closed

conv_rows = []
prev_err = None
for n_cells in (32, 64, 128, 256, 512):
    q_ode = hb1926.herschel_bulkley_capillary_flow_numerical(
        dp_test, ty_test, khb_test, m_test, r_test, l_test, n_cells=n_cells, method="midpoint_ode"
    )
    err = abs(q_ode - q_closed) / q_closed
    order_p = np.nan if prev_err is None else np.log(prev_err / err) / np.log(2.0)
    conv_rows.append(
        {
            "Radial cells N": n_cells,
            "q_ODE (cm^3/s)": f"{1e6 * q_ode:.8f}",
            "Rel. error vs closed form": f"{err:.3e}",
            "Observed order p": "—" if np.isnan(order_p) else f"{order_p:.4f}",
        }
    )
    prev_err = err

print(f"Closed-form vs 64-pt regularised Gauss-Legendre relative error: {rel_err_gl:.2e}")
assert rel_err_gl < 1.0e-13
assert 1.98 < float(conv_rows[-1]["Observed order p"]) < 2.02
pd.DataFrame(conv_rows).set_index("Radial cells N")
"""
    ),
    code(
        r"""
# 2. Fit modern SI Herschel-Bulkley constitutive model (tau_y, K_HB, m) to single-batch B2 & joint B3+B2 series
visc = hb1926.load_viscometers()
t3 = hb1926.load_table3(as_dataframe=True)

amp_b3 = (4.0 * float(visc["B3"]["l_cm"])) / (hb1926.G_STD * 0.1 * float(visc["B3"]["d_cm"]))
amp_b2 = (4.0 * float(visc["B2"]["l_cm"])) / (hb1926.G_STD * 0.1 * float(visc["B2"]["d_cm"]))
print(
    f"Yield-pressure amplification P_y / tau_y: B3 = {amp_b3:.2f} (gf/cm^2)/Pa vs "
    f"B2 = {amp_b2:.2f} (gf/cm^2)/Pa ({amp_b2 / amp_b3:.2f}x larger in B2)"
)
assert amp_b2 / amp_b3 > 2.15

fit_summary = []
fitted_models = {}
for label_band, pairs, k1926_b2 in (
    ("B2 single batch (1.004%)", [("B2", 1.004)], 10.0),
    ("c ≈ 0.69% (B3 0.693% + B2 0.692%)", [("B3", 0.693), ("B2", 0.692)], 0.0),
    ("c ≈ 1.00% (B3 0.993% + B2 1.004%)", [("B3", 0.993), ("B2", 1.004)], 10.0),
    ("c ≈ 1.20% (B3 1.210% + B2 1.190%)", [("B3", 1.210), ("B2", 1.190)], 15.0),
):
    p_all, q_all, d_all, l_all = [], [], [], []
    for vc, cc in pairs:
        sub = t3[(t3["viscometer"] == vc) & np.isclose(t3["conc_pct"], cc)]
        p_all.extend(sub["P_g_per_cm2"].tolist())
        q_all.extend(sub["q_cm3_per_s"].tolist())
        d_all.extend([float(visc[vc]["d_cm"])] * len(sub))
        l_all.extend([float(visc[vc]["l_cm"])] * len(sub))

    hb_fit = hb1926.fit_herschel_bulkley_capillary(p_all, q_all, d_all, l_all)
    fitted_models[label_band] = hb_fit
    ty_pa = hb_fit["tau_y_pa"]
    a_exp = hb_fit["n_equiv_1926"]
    asymp_mult = (a_exp + 3.0) / (a_exp + 2.0)
    py_b3 = amp_b3 * ty_pa
    py_b2 = amp_b2 * ty_pa

    fit_summary.append(
        {
            "Dataset": label_band,
            "tau_y (Pa)": f"{ty_pa:.3f}",
            "K_HB (Pa*s^m)": f"{hb_fit['K_HB_pa_s_m']:.4f}",
            "m = 1/n": f"{hb_fit['m']:.3f}",
            "1/m": f"{a_exp:.2f}",
            "P_y in B3 (gf/cm^2)": f"{py_b3:.2f}",
            "Asymp. K in B2 (gf/cm^2)": f"{asymp_mult * py_b2:.1f}",
            "1926 K in B2 (gf/cm^2)": f"{k1926_b2:.0f}",
            "Flow RMSE (%)": f"{hb_fit['rel_rmse_q_pct']:.2f}",
        }
    )
    assert hb_fit["rel_rmse_q_pct"] < 5.5

assert fitted_models["B2 single batch (1.004%)"]["tau_y_pa"] > 1.4
pd.DataFrame(fit_summary).set_index("Dataset")
"""
    ),
    code(
        r"""
# Two-panel capstone visualization:
# (a) Joint B3 + B2 capillary flow curves across c ≈ 0.69, 1.00, 1.20% (with high-contrast palette)
# (b) Radial velocity profiles u_z(r)/u_plug in B2 for the yield stress implied by HB's K = 15 gf/cm^2
from matplotlib.ticker import NullFormatter, ScalarFormatter

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.5, 3.9))

band_styles = [
    ("c ≈ 0.69% (B3 0.693% + B2 0.692%)", [("B3", 0.693), ("B2", 0.692)], COLORS["cobalt"], "0.69%"),
    ("c ≈ 1.00% (B3 0.993% + B2 1.004%)", [("B3", 0.993), ("B2", 1.004)], COLORS["plum"], "1.00%"),
    ("c ≈ 1.20% (B3 1.210% + B2 1.190%)", [("B3", 1.210), ("B2", 1.190)], COLORS["carmine"], "1.20%"),
]

for band_key, pairs, col, short_lbl in band_styles:
    mdl = fitted_models[band_key]
    for vc, cc in pairs:
        sub = t3[(t3["viscometer"] == vc) & np.isclose(t3["conc_pct"], cc)].sort_values("P_g_per_cm2")
        dv, lv = float(visc[vc]["d_cm"]), float(visc[vc]["l_cm"])
        p_grid_gf = np.geomspace(sub["P_g_per_cm2"].min() * 0.85, sub["P_g_per_cm2"].max() * 1.05, 120)
        p_grid_pa = hb1926.gf_cm2_to_pa(p_grid_gf, g=hb1926.G_STD)
        q_grid_cm3 = hb1926.m3_s_to_cm3_s(
            hb1926.herschel_bulkley_capillary_flow(
                p_grid_pa, mdl["tau_y_pa"], mdl["K_HB_pa_s_m"], mdl["m"], 0.5e-2 * dv, 1e-2 * lv
            )
        )
        ls_v = "-" if vc == "B3" else "--"
        ax1.plot(p_grid_gf, q_grid_cm3, color=col, ls=ls_v, lw=1.3)
        ax1.plot(
            sub["P_g_per_cm2"],
            sub["q_cm3_per_s"],
            ls="none",
            marker="^" if vc == "B3" else "s",
            mfc="white",
            mec=col,
            ms=4.6,
            zorder=3,
            label=f"{vc} ({short_lbl})",
        )

ax1.set_xscale("log")
ax1.set_yscale("log")
ax1.set_xlim(16.0, 740.0)
ax1.set_ylim(8.0e-3, 0.60)
ax1.set_xticks([20, 50, 100, 200, 500])
ax1.xaxis.set_major_formatter(ScalarFormatter())
ax1.xaxis.set_minor_formatter(NullFormatter())
ax1.set_xlabel(r"Driving pressure $P$ ($\mathrm{gf/cm^2}$, unshifted)")
ax1.set_ylabel(r"Volumetric flow rate $q$ ($\mathrm{cm^3/s}$)")
ax1.set_title("(a) Joint B3 + B2 constitutive fits")
ax1.legend(loc="lower right", fontsize=7.0, ncol=2)

# Panel (b): Radial plug-core velocity profiles in B2 for tau_y implied by HB's K = 15 gf/cm^2 (1.19%)
mdl_120 = fitted_models["c ≈ 1.20% (B3 1.210% + B2 1.190%)"]
r_b2_m = 0.5e-2 * float(visc["B2"]["d_cm"])
l_b2_m = 1.0e-2 * float(visc["B2"]["l_cm"])
r_norm = np.linspace(-1.0, 1.0, 401)
r_abs = np.abs(r_norm) * r_b2_m

a_120 = 1.42
py_from_K15 = ((a_120 + 2.0) / (a_120 + 3.0)) * 15.0  # 11.61 gf/cm^2
ty_from_K15 = float(
    hb1926.wall_shear_stress_pa(py_from_K15, float(visc["B2"]["d_cm"]), float(visc["B2"]["l_cm"]))
)

for p_case, col_p, lbl_p in (
    (25.0, COLORS["plum"], r"$P = 25\ \mathrm{gf/cm^2}$ (near onset)"),
    (124.4, COLORS["carmine"], r"$P = 124.4\ \mathrm{gf/cm^2}$ (lowest B2 pt)"),
    (620.7, COLORS["cobalt"], r"$P = 620.7\ \mathrm{gf/cm^2}$ (highest B2 pt)"),
):
    prof = hb1926.herschel_bulkley_velocity_profile(
        r_abs,
        float(hb1926.gf_cm2_to_pa(p_case, g=hb1926.G_STD)),
        ty_from_K15,
        mdl_120["K_HB_pa_s_m"],
        1.0 / a_120,
        r_b2_m,
        l_b2_m,
    )
    u_norm = prof["u_z"] / prof["u_plug"]
    xi_p = prof["xi_plug"]
    ax2.plot(u_norm, r_norm, color=col_p, lw=1.5, label=f"{lbl_p}, $r_p/R = {xi_p:.2f}$")
    ax2.plot([1.0, 1.0], [-xi_p, xi_p], color=col_p, lw=2.6, alpha=0.35)

ax2.plot(1.0 - r_norm ** 2, r_norm, ls=":", color=INK2, lw=1.1, label="Newtonian parabola ($m=1, \\tau_y=0$)")
ax2.set_xlim(0.0, 1.06)
ax2.set_ylim(-1.02, 1.02)
ax2.set_xlabel(r"Normalised axial velocity $u_z(r) / u_{\mathrm{plug}}$")
ax2.set_ylabel(r"Dimensionless radial coordinate $r / R$")
ax2.set_title(r"(b) Plug-core & shear-thinning profiles in B2 ($1.19\%$)")
ax2.legend(
    loc="center left",
    fontsize=7.0,
    frameon=True,
    facecolor="white",
    framealpha=0.88,
    edgecolor="none",
)

fig.tight_layout()
plt.show()

assert 1.30 < ty_from_K15 < 1.40
"""
    ),
    md(
        r"""
### How to Read This Figure

- **Panel (a)** plots the unshifted logarithmic flow–pressure curves ($\log_{10} q$ vs $\log_{10} P$) simultaneously across wide Bingham No. 3 ($\triangle$, solid curves, $4L/d = 393$) and narrow Bingham No. 2 ($\square$, dashed curves, $4L/d = 848$) at `0.69%`, `1.00%`, and `1.20%`. Look honestly at the fitted table above: all three unconstrained joint `B3 + B2` fits settle at $\tau_y = 0.000\ \mathrm{Pa}$ (`Flow RMSE = 2.36%` at `0.69%`, `3.34%` at `1.00%`, and `5.10%` at `1.20%` where `B3` was prepared at `1.210 wt%` vs `1.190 wt%` in `B2`), whereas fitting the single `B2, 1.004%` batch alone resolves a weak threshold $\tau_y = 1.594\ \mathrm{Pa}$ (`Flow RMSE = 0.71%`, corresponding to an asymptotic offset $K_{\mathrm{eff}} = 17.8\ \mathrm{gf/cm^2}$ vs Table IV's graphical $K = 10\ \mathrm{gf/cm^2}$). Physically, $0.4\%$ to $1.2\ \mathrm{wt\%}$ unvulcanized crepe rubber in benzene is a **semidilute shear-thinning polymer solution**, not a true yield-stress solid; any apparent threshold $\tau_y \lesssim 1.6\ \mathrm{Pa}$ becomes detectable only in narrow `B2` because $P_y / \tau_y = 4 L / (g d)$ is $2.16\times$ larger in `B2` than in `B3` ($8.64$ vs $4.01\ (\mathrm{gf/cm^2})/\mathrm{Pa}$). This directly confirms Herschel and Bulkley's cautious ASTM Closure (p. 633), where they noted that true yield stresses belong to concentrated suspensions and stiff pastes rather than dilute rubber emulsoids.
- **Panel (b)** displays the exact dimensionless velocity profiles $u_z(r) / u_{\mathrm{plug}}$ inside Bingham No. 2 for the yield stress $\tau_y = 1.34\ \mathrm{Pa}$ ($P_y = 11.61\ \mathrm{gf/cm^2}$) implied by $K = 15\ \mathrm{gf/cm^2}$ via $P_y = \frac{a + 2}{a + 3} K$ ($a = 1.42$). Near onset ($P = 25\ \mathrm{gf/cm^2}$), the unyielded solid plug occupies nearly half the capillary diameter ($r_p / R = 0.46$, shaded vertical core). Across Herschel and Bulkley's actual measured `B2` pressures ($124.4$ to $620.7\ \mathrm{gf/cm^2}$), the plug shrinks to $r_p / R = 0.09$ down to $0.02$, while bulk shear thinning ($m = 0.704 < 1$) blunts the entire profile relative to the dotted Newtonian parabola.

## Conceptual Exploration & Self-Check Questions

<details>
<summary><b>Self-Check 1:</b> Why does fitting q = k(P - K)^n to an exact Herschel–Bulkley fluid at high pressure estimate K ≈ ((a + 3)/(a + 2)) P_y rather than P_y itself?</summary>

In a circular tube, yield onset occurs at the wall when $P = P_y$ ($r_p = R$), where flow is zero. Above $P_y$, the central plug radius $r_p = (P_y / P) R$ shrinks continuously as $P$ rises rather than vanishing abruptly at $P = P_y$. That residual unyielded core reduces volumetric flux by the factor $\mathcal{G}(P_y / P; a) = 1 - \frac{a}{a + 2}\frac{P_y}{P} + O((P_y/P)^2)$, which to first order shifts $(P - P_y)^a$ to $\bigl(P - \frac{a + 3}{a + 2} P_y\bigr)^a$.
</details>

<details>
<summary><b>Self-Check 2:</b> What is the true power-law scaling of volumetric flow rate q just above the yield pressure (0 < P - P_y ≪ P_y)?</summary>

As $\epsilon = 1 - P_y / P = (P - P_y) / P \to 0^+$, shearing is confined to a thin wall layer of thickness $R - r_p = \epsilon R$ across which shear stress exceeds $\tau_y$ by at most $\epsilon \tau_y$, so velocity scales as $\epsilon \cdot \epsilon^a = \epsilon^{a + 1}$ and volumetric flux scales as $q \propto (P - P_y)^{a + 1}$ — one full power steeper than the high-pressure $(P - K)^a$ scaling (for a Bingham plastic $a = 1$, onset is quadratic $q \propto (P - P_y)^2$).
</details>

## Exercises

1. **Verifying the asymptotic offset formula $K_{\mathrm{eff}} \approx \frac{a + 3}{a + 2} P_y$:** Generate synthetic exact Herschel–Bulkley capillary data in Bingham No. 2 over $P \in [120, 620]\ \mathrm{gf/cm^2}$ with known $\tau_y = 1.50\ \mathrm{Pa}$, $K_{\mathrm{HB}} = 0.060\ \mathrm{Pa\cdot s^m}$, and $m = 0.75$ ($a = 1/m = 1.3333$). Fit Herschel and Bulkley's empirical shifted power law $q = k(P - K)^n$ by nonlinear least squares in $\log_{10} q$ and compare the fitted $K$ against both $P_y$ and $\frac{a + 3}{a + 2} P_y$.
2. **Identifiability of $\tau_y$ from single-capillary vs two-capillary experiments:** Using the `1.00%` data (`B3` at $0.993\%$ and `B2` at $1.004\%$), compare the flow relative residual profile $\mathrm{RMSE}(\tau_y)$ across trial yield stresses $\tau_y \in [0, 2.8]\ \mathrm{Pa}$ when fitting `B3` alone, `B2` alone, and `B3 + B2` jointly, using a zoomed inset to inspect `B2`'s shallow minimum at $\tau_y \approx 1.6\ \mathrm{Pa}$.
3. **Uniform $O(h^2)$ ODE convergence & endpoint branch-point quadrature across $m \in \{0.45, 0.72, 1.0\}$:** Verify that the radial midpoint ODE solver maintains second-order $O(h^2)$ convergence across strongly shear-thinning ($m = 0.45$), moderate ($m = 0.72$), and Bingham ($m = 1.0$) regimes, and compare raw unmapped Gauss–Legendre quadrature on $[r_p, R]$ against the $r = r_p + (R - r_p) u^2$ regularised map at $m = 0.45$.
"""
    ),
]
