"""Chapter 05: Centenary Capstone — From the 1926 Empirical Pipe Formula to the Herschel-Bulkley Constitutive Law."""
from __future__ import annotations

from lessons._preamble import BOOTSTRAP_CELL, code, md

CELLS: list[tuple[str, str]] = [
    md(
        r"""
# 5. Centenary Capstone: From the 1926 Empirical Pipe Formula to the Modern Herschel–Bulkley Law

A recurring historical irony surrounds the 1926 papers of Winslow H. Herschel and Ronald Bulkley. Today, every rheology textbook writes the **Herschel–Bulkley constitutive equation** in simple shear as a three-parameter tensorial/viscometric relation between local shear stress $\tau$ ($\mathrm{Pa}$) and local shear rate $\dot{\gamma}$ ($\mathrm{s^{-1}}$):

$$
\tau = \tau_y + K_{\mathrm{HB}}\,\dot{\gamma}^m \quad (\tau > \tau_y), \qquad \dot{\gamma} = 0 \quad (\tau \leq \tau_y),
$$

with true yield stress $\tau_y \geq 0$ ($\mathrm{Pa}$), consistency index $K_{\mathrm{HB}} > 0$ ($\mathrm{Pa\cdot s^m}$), and shear-thinning flow index $m > 0$ ($m < 1$). Yet neither paper of 1926 ever writes this local stress–shear-rate equation. Instead, Herschel and Bulkley wrote an **empirical tube-flow relation**, Eq. (12) (ASTM Eq. 6):

$$
\frac{d^4}{L}\cdot\frac{(P - K)^n}{q} = I \qquad \Longleftrightarrow \qquad q = \frac{d^4}{L\,I}\,(P - K)^n.
$$

Two foundational questions immediately arise for a centenary computational analysis:

1. **Exact tube integration:** If a material genuinely obeys the modern local constitutive law $\tau = \tau_y + K_{\mathrm{HB}}\dot{\gamma}^m$, what is its **exact** laminar Poiseuille flow curve $q(\Delta p)$ and radial velocity profile $u_z(r)$ in a circular capillary—and does it reduce to $(P - K)^n$?
2. **Physical origin of $K$ in Bingham No. 2:** Why did Herschel and Bulkley find $K = 0$ across all runs in the wider capillaries (`B3`, `O1`, `O2`) and at low concentrations in `B2`, yet find $K = 10$ and $15\ \mathrm{gf/cm^2}$ at `1.004%` and `1.190%` in narrow, long `B2` ($d = 0.0689\ \mathrm{cm}, L = 14.6\ \mathrm{cm}$), leading to their concluding conjecture (Summary 6) that *"a third constant can be calculated from it"*?

In this capstone chapter we derive and verify the exact closed-form Herschel–Bulkley capillary equation, prove why it unifies Dryden's Eq. (9a) ($\tau_y = 0$) and Buckingham–Reiner ($m = 1$) while differing structurally from $(P - K)^n$, fit the multi-capillary 1926 datasets directly to the exact constitutive theory, and explain quantitatively how capillary geometry $4L/d$ maps a weak yield stress $\tau_y \sim 1.0\text{–}1.6\ \mathrm{Pa}$ ($10\text{–}16\ \mathrm{dyn/cm^2}$) into $K \sim 10\text{–}15\ \mathrm{gf/cm^2}$ in `B2` while remaining $< 7\ \mathrm{gf/cm^2}$ in `B3`.

> **Companion worked solutions:** [Chapter 5 Worked Solutions](../solutions/05_solutions.ipynb)

## Learning Objectives

After completing this chapter, you will be able to:

1. Derive the exact closed-form volumetric flow rate $q(\Delta p)$ and plug-core velocity profile $u_z(r)$ of a Herschel–Bulkley fluid ($\tau = \tau_y + K_{\mathrm{HB}}\dot{\gamma}^m$) in a circular tube, and verify them to machine precision against 64-point regularised Gauss–Legendre quadrature and $O(h^2)$ radial midpoint ODE integration.
2. Prove analytically why the exact capillary integral of $\tau = \tau_y + K_{\mathrm{HB}}\dot{\gamma}^m$ does **not** have the pure shifted-power form $q \propto (P - P_y)^{1/m}$, because the unyielded plug radius $r_p = (\tau_y / \tau_w) R$ varies continuously with driving pressure.
3. Perform joint multi-capillary nonlinear parameter estimation (`B3 + B2`) on Herschel and Bulkley's concentrated rubber–benzene data, compute the resulting plug-flow velocity profiles, and verify their 1926 conjecture $P_y = \frac{4 L}{g d}\tau_y$ linking $K$ to a third material constant $\tau_y$.
"""
    ),
    md(
        r"""
## Physical Principles: Exact Herschel–Bulkley Capillary Poiseuille Mechanics

Consider steady laminar no-slip flow of a Herschel–Bulkley fluid ($\tau = \tau_y + K_{\mathrm{HB}}\dot{\gamma}^m$, with $a = 1/m > 0$) in a tube of radius $R = d/2$ and length $L$ under pressure drop $\Delta p > 0$, producing wall stress $\tau_w = \Delta p\,R / (2L)$ and radial stress $\tau(r) = \tau_w (r / R)$.

When $\tau_w \leq \tau_y$ ($\Delta p \leq \Delta p_y = 4 L \tau_y / d$), the shear stress nowhere exceeds $\tau_y$ and $q = 0$. When $\tau_w > \tau_y$, let $\xi = \tau_y / \tau_w = \Delta p_y / \Delta p \in [0, 1)$ denote the **dimensionless plug radius** $r_p / R = \xi$:

- **Inner solid plug core ($0 \leq r \leq \xi R$):** $\tau(r) \leq \tau_y$, so $\dot{\gamma}(r) = 0$ and the core translates rigidly at uniform velocity $u_{\mathrm{plug}}$.
- **Outer sheared annulus ($\xi R < r \leq R$):** $\dot{\gamma}(r) = -\mathrm{d}u_z/\mathrm{d}r = \left[\frac{\tau_w}{K_{\mathrm{HB}}}\left(\frac{r}{R} - \xi\right)\right]^a$. Integrating inward from $u_z(R) = 0$ yields the **exact radial velocity profile**:

$$
u_z(r) = \frac{R}{a + 1}\left(\frac{\tau_w}{K_{\mathrm{HB}}}\right)^a \left[(1 - \xi)^{a + 1} - \max\!\left(\frac{r}{R} - \xi,\,0\right)^{a + 1}\right].
$$

Substituting $\dot{\gamma}(\tau) = [(\tau - \tau_y)/K_{\mathrm{HB}}]^a$ into $q = (\pi R^3 / \tau_w^3)\int_{\tau_y}^{\tau_w} \tau^2 \dot{\gamma}(\tau)\,\mathrm{d}\tau$ and expanding $\tau^2 = [(\tau - \tau_y) + \tau_y]^2$ produces a three-term beta-type integral that evaluates in closed form to the **exact Herschel–Bulkley capillary flow law**:

$$
q = \pi R^3 \left(\frac{\tau_w}{K_{\mathrm{HB}}}\right)^a (1 - \xi)^{a + 1} \left[\frac{(1 - \xi)^2}{a + 3} + \frac{2\xi(1 - \xi)}{a + 2} + \frac{\xi^2}{a + 1}\right].
$$

### Why Eq. (12) Differs from the Exact Capillary Integral

Factoring $\tau_w^a (1 - \xi)^a = (\tau_w - \tau_y)^a \propto (P - P_y)^a$ out of the exact flow equation reveals an extra **evolving-plug geometry factor** $\mathcal{G}(\xi; a)$:

$$
q = \frac{\pi R^3}{a + 3}\left(\frac{\tau_w - \tau_y}{K_{\mathrm{HB}}}\right)^a \mathcal{G}(\xi; a), \qquad \mathcal{G}(\xi; a) = (1 - \xi)\left[1 - \xi\,\frac{2}{a + 2}\text{...}\right] \equiv (a + 3)(1 - \xi)\left[\frac{(1 - \xi)^2}{a + 3} + \frac{2\xi(1 - \xi)}{a + 2} + \frac{\xi^2}{a + 1}\right].
$$

- As $\xi \to 0$ ($\tau_w \gg \tau_y$), $\mathcal{G}(\xi; a) = 1 - \frac{a}{a + 2}\xi + O(\xi^2)$: therefore to first order at high pressure, $(P - P_y)^a [1 - \frac{a}{a + 2}\frac{P_y}{P}] \approx \bigl(P - \frac{a + 3}{a + 2}P_y\bigr)^a$.
- Consider that exact asymptotic coefficient $\frac{a + 3}{a + 2}$:
  - When $m = 1$ ($a = 1$, Bingham plastic), $\frac{a + 3}{a + 2} = \frac{4}{3}$, recovering **Buckingham–Reiner's $\frac{4}{3}P_y$ intercept**.
  - When $\tau_y = 0$ ($\xi = 0$), $\mathcal{G}(0; a) = 1$, recovering **Dryden's 1926 Eq. (9a)** with $a = n$ and $K_{\mathrm{HB}}^n = \mu$.
  - Near onset ($\xi \to 1^-$), $\mathcal{G}(\xi; a) \sim \frac{a + 3}{a + 1}(1 - \xi) \propto (P - P_y)^1$, so the true threshold scaling of $q$ just above $P_y$ is $(P - P_y)^{a + 1}$, one full power steeper than $(P - P_y)^a$.

## Inside the Algorithm

1. **Solver verification:** Cross-check `hb1926.herschel_bulkley_capillary_flow` against 64-point regularised Gauss–Legendre quadrature and verify $O(h^2)$ convergence (`p ≈ 2.00`) of the independent radial midpoint ODE solver across $N = 32, 128, 512$ cells.
2. **Multi-capillary and single-batch constitutive fitting (`B3` and `B2`):** Fit $(\tau_y, K_{\mathrm{HB}}, m)$ in SI units to the concentrated rubber–benzene data (`B2 1.004%` single batch plus joint `B3 + B2` bands at `0.69%`, `1.00%`, and `1.20%`) and explain quantitatively how the $2.16\times$ larger geometric pressure multiplier $4L / (g d)$ of `B2` vs `B3` ($8.64$ vs $4.01\ (\mathrm{gf/cm^2})/\mathrm{Pa}$) converts a weak yield stress $\tau_y \approx 1.3\text{–}1.6\ \mathrm{Pa}$ into an observable $K \sim 10\text{–}15\ \mathrm{gf/cm^2}$ in `B2`.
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
# 2. Fit modern SI Herschel-Bulkley constitutive model (tau_y, K_HB, m) to the concentrated B2 & B3+B2 series
visc = hb1926.load_viscometers()
t3 = hb1926.load_table3(as_dataframe=True)

# Note the capillary pressure-amplification factor P_y / tau_y = 4 * L / (g_n * 0.1 * d) [in (gf/cm^2) / Pa]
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
    # Asymptotic apparent pressure offset K_eff = ((a + 3)/(a + 2)) * P_y in each tube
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
# (a) Exact Herschel-Bulkley flow predictions vs raw Table III (P, q) across BOTH B3 and B2 at c ≈ 0.69, 1.00, 1.20%
# (b) Radial velocity profiles u_z(r)/u_max in B2 at 1.190% showing the shrinking unyielded plug core as P rises
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.5, 3.9))

band_styles = [
    ("c ≈ 0.69% (B3 0.693% + B2 0.692%)", [("B3", 0.693), ("B2", 0.692)], COLORS["cobalt"], "0.69%"),
    ("c ≈ 1.00% (B3 0.993% + B2 1.004%)", [("B3", 0.993), ("B2", 1.004)], COLORS["vermilion"], "1.00%"),
    ("c ≈ 1.20% (B3 1.210% + B2 1.190%)", [("B3", 1.210), ("B2", 1.190)], COLORS["crimson"], "1.20%"),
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
        ax1.plot(p_grid_gf, q_grid_cm3, color=col, ls=ls_v, lw=1.25)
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

from matplotlib.ticker import NullFormatter, ScalarFormatter

ax1.set_xscale("log")
ax1.set_yscale("log")
ax1.set_xlim(16.0, 740.0)
ax1.set_ylim(8.0e-3, 0.60)
ax1.set_xticks([20, 50, 100, 200, 500])
ax1.xaxis.set_major_formatter(ScalarFormatter())
ax1.xaxis.set_minor_formatter(NullFormatter())
ax1.set_xlabel(r"Driving pressure $P$ ($\mathrm{gf/cm^2}$, unshifted)")
ax1.set_ylabel(r"Volumetric flow rate $q$ ($\mathrm{cm^3/s}$)")
ax1.set_title("(a) Joint B3 + B2 exact Herschel–Bulkley fits")
ax1.legend(loc="lower right", fontsize=7.0, ncol=2)

# Panel (b): Radial plug-core velocity profiles in B2 for the 1.20% Herschel-Bulkley fluid at three pressures
mdl_120 = fitted_models["c ≈ 1.20% (B3 1.210% + B2 1.190%)"]
r_b2_m = 0.5e-2 * float(visc["B2"]["d_cm"])
l_b2_m = 1.0e-2 * float(visc["B2"]["l_cm"])
r_norm = np.linspace(-1.0, 1.0, 401)
r_abs = np.abs(r_norm) * r_b2_m

# Derive tau_y directly from HB's K = 15 gf/cm^2 via P_y = ((a+2)/(a+3)) * K to display the plug implied by K = 15 gf/cm^2
a_120 = 1.42
py_from_K15 = ((a_120 + 2.0) / (a_120 + 3.0)) * 15.0  # 11.64 gf/cm^2
ty_from_K15 = float(hb1926.wall_shear_stress_pa(py_from_K15, float(visc["B2"]["d_cm"]), float(visc["B2"]["l_cm"])))

for p_case, col_p, lbl_p in (
    (25.0, COLORS["plum"], r"$P = 25\ \mathrm{gf/cm^2}$ (near onset)"),
    (124.4, COLORS["crimson"], r"$P = 124.4\ \mathrm{gf/cm^2}$ (lowest B2 pt)"),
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

# Reference Newtonian parabola u/u_max = 1 - (r/R)^2
ax2.plot(1.0 - r_norm ** 2, r_norm, ls=":", color=INK2, lw=1.1, label="Newtonian parabola ($m=1, \\tau_y=0$)")
ax2.set_xlim(0.0, 1.06)
ax2.set_ylim(-1.02, 1.02)
ax2.set_xlabel(r"Normalised axial velocity $u_z(r) / u_{\mathrm{plug}}$")
ax2.set_ylabel(r"Dimensionless radial coordinate $r / R$")
ax2.set_title(r"(b) Plug-core & shear-thinning profiles in B2 ($1.19\%$)")
ax2.legend(loc="center left", fontsize=7.0)

fig.tight_layout()
plt.show()

assert 1.30 < ty_from_K15 < 1.40
"""
    ),
    md(
        r"""
### How to Read This Figure

- **Panel (a)** plots the **unshifted** logarithmic flow–pressure curves ($\log_{10} q$ vs $\log_{10} P$) simultaneously across wide Bingham No. 3 (`^`, solid curves, $4L/d = 393$) and narrow Bingham No. 2 (`s`, dashed curves, $4L/d = 848$) at `0.69%`, `1.00%`, and `1.20%` (`Flow RMSE = 2.36%–5.10%` across separately prepared batches, and `0.71%` on the single `B2 1.004%` batch with $\tau_y = 1.594\ \mathrm{Pa}$). Notice why Herschel and Bulkley observed $K = 0$ in `B3` yet $K = 10$ and $15\ \mathrm{gf/cm^2}$ in `B2`: because $P_y = \frac{4 L}{g d}\tau_y$ is **$2.16\times$ larger** in `B2` than in `B3` ($8.64$ vs $4.01\ (\mathrm{gf/cm^2})/\mathrm{Pa}$), and multiplying by the asymptotic evolving-plug factor $\frac{a + 3}{a + 2} \approx 1.29$ maps a small yield stress $\tau_y \approx 1.35\ \mathrm{Pa}$ ($13.5\ \mathrm{dyn/cm^2}$) into an effective offset $K_{\mathrm{eff}} \approx 15\ \mathrm{gf/cm^2}$ in `B2`, whereas in `B3` the corresponding yield pressure is only $P_y \approx 5.4\ \mathrm{gf/cm^2}$ (well within low-flow scatter at $P = 63\text{–}234\ \mathrm{gf/cm^2}$, and masked when pooling separate solution preparations such as `1.210%` and `1.190%`). This quantitatively explains both Summary 6 and the ASTM Closure (p. 633): $0.4\text{–}1.2\ \mathrm{wt\%}$ rubber–benzene solutions are predominantly shear-thinning polymer solutions with at most a ~1–1.6 Pa threshold, while in genuinely stiff pastes $K$ determines the third material constant $\tau_y \approx \frac{a + 2}{a + 3}\frac{g d}{4 L} K$.
- **Panel (b)** shows the exact dimensionless axial velocity profiles $u_z(r) / u_{\mathrm{plug}}$ inside Bingham No. 2 for the `1.19%` solution ($\tau_y = 1.35\ \mathrm{Pa}$ implied by $K = 15\ \mathrm{gf/cm^2}$, $m = 1/1.42 = 0.704$). Near onset ($P = 25\ \mathrm{gf/cm^2}$), the unyielded solid plug occupies nearly half the tube diameter ($r_p / R = 0.47$, thick shaded core). Across Herschel and Bulkley's measured `B2` window ($P = 124.4 \to 620.7\ \mathrm{gf/cm^2}$), the plug shrinks from $r_p / R = 0.09$ down to $0.02$, while bulk shear thinning ($m = 0.704 < 1$) flattens the entire profile relative to the dotted Newtonian parabola.

## Exercises

1. **Verifying the asymptotic offset formula $K_{\mathrm{eff}} \approx \frac{a + 3}{a + 2} P_y$:** Generate synthetic exact Herschel–Bulkley capillary data in Bingham No. 2 over $P \in [120, 620]\ \mathrm{gf/cm^2}$ with known $\tau_y = 1.50\ \mathrm{Pa}$, $K_{\mathrm{HB}} = 0.060\ \mathrm{Pa\cdot s^m}$, and $m = 0.75$ ($a = 1/m = 1.3333$, matching the `1.004%` regime). Fit Herschel and Bulkley's empirical shifted power law $q = k(P - K)^n$ by nonlinear least squares in $\log_{10} q$ and compare the fitted $K$ against both $P_y$ and $\frac{a + 3}{a + 2} P_y$.
2. **Identifiability of $\tau_y$ from single-capillary vs two-capillary experiments:** Using the `1.00%` data (`B3` at $0.993\%$ and `B2` at $1.004\%$), compare the flow relative residual profile $\mathrm{RMSE}(\tau_y)$ as a function of trial yield stress $\tau_y \in [0, 2.8]\ \mathrm{Pa}$ when fitting `B3` alone versus `B2` alone versus `B3 + B2` jointly, illustrating why narrow `B2` resolves $\tau_y \approx 1.6\ \mathrm{Pa}$ while wide `B3` (and unscaled pooling across `0.993%` vs `1.004%`) peaks at $\tau_y = 0$.
"""
    ),
]
