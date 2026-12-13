"""Chapter 06: Gravity Efflux (Table I & Fig. 1) and Regularised Viscoplastic PDE Solvers."""
from __future__ import annotations

from lessons._preamble import BOOTSTRAP_CELL, code, md, nav_header

CELLS: list[tuple[str, str]] = [
    md(
        nav_header(
            6,
            prereqs="Chapters 1–5, Finite-Volume discretization, Newton–Raphson tridiagonal solvers",
            study_time="60 min",
        )
        + r"""

# 6. From 1926 Gravity Efflux (Table I & Fig. 1) to Regularised Viscoplastic PDE Solvers

Two threads remain to complete the bridge from Herschel and Bulkley's 1926 laboratory to 21st-century computational rheology:

1. **Section II of the 1926 papers (`Table I` and `Fig. 1`):** Before applying external air pressure, Herschel and Bulkley first measured all six rubber–benzene solutions in Ostwald viscometers Nos. 1 and 2 *"under the head of the liquid column alone, according to the usual method of using this type of instrument"*, comparing their relative efflux times $t / t_{\mathrm{benzene}}$ against van Rossem (1918–19) and Kirchhof (1914). Why did Herschel and Bulkley conclude that single-head gravity efflux curves are fundamentally inadequate for characterising non-Newtonian fluids—and what happens when we forward-predict `Table I` from the `Table IV` power-law parameters?
2. **Solving viscoplastic flows on fixed Eulerian meshes (Bingham number & Papanastasiou regularisation):** In Chapter 5 we integrated the 1D tube velocity profile analytically by tracking the exact yield surface $r = r_p$. In general 2D and 3D industrial geometries (extrusion dies, contractions, coating flows, print nozzles), the yield surface $\tau(\mathbf{x}) = \tau_y$ is unknown *a priori* and the exact Herschel–Bulkley viscosity $\eta(\dot\gamma) = K_{\mathrm{HB}}\dot\gamma^{m-1} + \tau_y / \dot\gamma$ diverges to infinity inside unyielded zones ($\dot\gamma = 0$). Modern CFD/FEM/FVM codes resolve this singularity using **Papanastasiou (1987) exponential regularisation** controlled by the dimensionless **Bingham number** $Bn$.

## Learning Objectives

After completing this chapter, you will be able to:

1. **Conceptual & Historical:** Reconstruct the hydrostatic gravity head $P_0 = h_0 \rho$ of Ostwald viscometers `O1` and `O2` linking **Table I** (`31` rows) and **Fig. 1** to **Table IV**, demonstrating why gravity efflux confounds concentration thickening with a $> 50\times$ drop in wall shear rate and reveals low-shear plateau rollover above $0.8\ \mathrm{wt\%}$.
2. **Algorithmic:** Formulate the dimensionless **Bingham number** $Bn = \tau_y / [K_{\mathrm{HB}}(\bar{U}/R)^m]$ and discretize the 1D cylindrical momentum PDE $\frac{1}{r}\frac{\mathrm{d}}{\mathrm{d}r}(r\,\tau_{rz}) = -\frac{\Delta p}{L}$ on a fixed Eulerian grid using Conservative Finite Volumes, Papanastasiou (1987) exponential regularisation, and exact tridiagonal Newton–Raphson continuation without tracking $r_p$.
3. **Verification:** Verify first-order $O(\dot\gamma_0^1)$ regularisation convergence and second-order $O(h^2)$ spatial grid convergence of the fixed-mesh PDE solver against Chapter 5's exact analytical plug-flow velocity profile (Tier 1 verification).
"""
    ),
    md(
        r"""
## Physical Principles: Single-Head Efflux Bias and Regularised Viscoplastic PDEs

### 1. Why Single-Head Gravity Efflux (`Table I`) Confounds Concentration and Shear Rate

In a gravity-driven Ostwald viscometer ($P_m = 0$), the driving pressure $P_0 = h_0 \rho$ is fixed by the mean liquid head $h_0$ ($\approx L + 2.5\ \mathrm{cm}$) and fluid density $\rho \approx 0.868\ \mathrm{g/cm^3}$ (benzene at $30\ ^\circ\mathrm{C}$, viscosity $\mu_{\mathrm{bz}} \approx 0.562\ \mathrm{mPa\cdot s}$). Because wall shear stress $\tau_{w,0} = g P_0 d / (4 L)$ is nearly constant across all concentrations ($\sim 1.6\ \mathrm{Pa}$ in `O1`), whereas efflux time $t(c)$ increases by $58\times$ from pure benzene to $1.19\ \mathrm{wt\%}$ rubber, the wall shear rate $\dot\gamma_w \propto 1 / t(c)$ **plummets by more than fifty-fold** along a single `Table I` curve. Moreover, extrapolating a high-pressure power law ($\tau_w \sim 10$ to $40\ \mathrm{Pa}$) down to $\tau_{w,0} \approx 1.6\ \mathrm{Pa}$ overpredicts efflux time at $1.0\%$ to $1.2\ \mathrm{wt\%}$ because real entangled polymer solutions bend toward a finite **zero-shear Newtonian viscosity $\eta_0$** (and did not suffer the high-pressure air-blow evaporation of Fig. 2).

### 2. Bingham Number & Papanastasiou (1987) Fixed-Mesh Viscoplastic PDE

For flow with characteristic mean velocity $\bar{U} = q / (\pi R^2)$ in a channel or tube of radius $R$, the ratio of yield stress to viscous power-law stress defines the dimensionless **Bingham (or Oldroyd) number**:

$$
Bn = \frac{\tau_y}{K_{\mathrm{HB}}\,(\bar{U} / R)^m}.
$$

To solve the cylindrical momentum conservation PDE

$$
\frac{1}{r}\frac{\mathrm{d}}{\mathrm{d}r}\!\left(r\,\tau_{rz}\right) = -\frac{\Delta p}{L}, \qquad \left.\frac{\mathrm{d}u_z}{\mathrm{d}r}\right|_{r=0} = 0, \qquad u_z(R) = 0
$$

on a fixed grid $r_i = i h$ ($i = 0, \dots, N$, $h = R / N$) without locating the free boundary $r_p$ in advance, we combine **Papanastasiou (1987) exponential yield regularisation** with zero-rate Carreau–Bercovier smoothing at small shear-rate scale $\dot\gamma_0 > 0$ ($\mathrm{s^{-1}}$, corresponding to dimensionless Papanastasiou number $M_{\mathrm{reg}} = (\bar{U}/R) / \dot\gamma_0 \gg 1$):

$$
\tilde\tau(g) = K_{\mathrm{HB}}\left(g^2 + \dot\gamma_0^2\right)^{(m - 1)/2} g + \tau_y\,\operatorname{sgn}(g)\left(1 - e^{-|g| / \dot\gamma_0}\right), \qquad g = -\frac{\mathrm{d}u_z}{\mathrm{d}r}.
$$

| Quantity | Formula / Definition | Physical Role |
|:--|:--|:--|
| Hydrostatic head $P_0$ | $h_0 \rho$ ($\mathrm{gf/cm^2}$) | Fixed gravity driving pressure in Ostwald efflux (`Table I`) |
| Bingham number $Bn$ | $\tau_y / [K_{\mathrm{HB}}(\bar{U}/R)^m]$ | Ratio of yield stress to characteristic power-law viscous stress |
| Regularisation rate $\dot\gamma_0$ | $1 / t_{\mathrm{reg}}$ ($\mathrm{s^{-1}}$) | Smooths the $\dot\gamma = 0$ yield kink into a high-viscosity core $\eta(0) \approx \tau_y / \dot\gamma_0$ |
| Face balance $R_i(\mathbf{u}) = 0$ | $r_{i+1/2}\tilde\tau_{i+1/2} - r_{i-1/2}\tilde\tau_{i-1/2} = \frac{\Delta p}{2L}(r_{i+1/2}^2 - r_{i-1/2}^2)$ | Conservative Finite-Volume momentum balance on cell $i$ |

## Inside the Algorithm: Conservative Finite-Volume Newton–Homotopy Solver

1. **Staggered conservative discretization:** Nodal velocities $u_0, \dots, u_{N-1}$ (with $u_N = 0$) sit at $r_i = i h$, while velocity gradients $g_{i+1/2} = (u_i - u_{i+1}) / h$ and shear fluxes $r_{i+1/2}\tilde\tau(g_{i+1/2})$ sit at cell midpoints $r_{i+1/2} = (i + \frac{1}{2})h$.
2. **Exact tridiagonal Jacobian & geometric homotopy:** Because $\tilde\tau'(g) > 0$ everywhere, the discrete Jacobian $\mathbf{J} = \partial\mathbf{R}/\partial\mathbf{u}$ is symmetric, strictly diagonally dominant, and tridiagonal (`scipy.linalg.solve_banded`). Stepping $\dot\gamma_0$ geometrically from $0.05\,\dot\gamma_{\mathrm{scale}}$ down to target $\dot\gamma_0$ keeps every Newton–Raphson stage inside its quadratic convergence basin even for stiff $M_{\mathrm{reg}} \ge 10^5$.

> **Numerical Watch-Outs:**
> - **Competing regularisation error $O(\dot\gamma_0)$ vs spatial discretization error $O(h^2)$:** Shrinking $\dot\gamma_0 \to 0$ on a coarse mesh cannot reduce total error below the spatial $O(h^2)$ kink-capturing floor across the cell containing $r_p$; conversely, refining $h \to 0$ at fixed $\dot\gamma_0$ plateaus at the $O(\dot\gamma_0)$ regularisation creep inside the plug. Both must be refined harmoniously ($\dot\gamma_0 \propto h^2$).
"""
    ),
    code(BOOTSTRAP_CELL),
    code(
        r"""
# Part 1: Audit Table I (31 gravity-efflux rows) & Fig. 1 against Table IV Ostwald constants
t1 = hb1926.load_table1(as_dataframe=True)
t4 = hb1926.load_table4(as_dataframe=True)
fig1_dotted = hb1926.load_records("fig1_dotted", as_dataframe=True)
visc = hb1926.load_viscometers()
assert len(t1) == 31 and len(fig1_dotted) == 31

rho_bz, mu_bz = 0.868, 0.00562  # benzene at 30 deg C (g/cm^3, poise)
efflux_rows = []
for vc, src_lbl, h0_cm in (
    ("O1", "Herschel and Bulkley, Ostwald No. 1", 14.8),
    ("O2", "Herschel and Bulkley, Ostwald No. 2", 12.8),
):
    vd = visc[vc]
    dv, lv, qv, d4l_v = (
        float(vd["d_cm"]),
        float(vd["l_cm"]),
        float(vd["Q_cm3"]),
        float(vd["d4_over_l_cm3_printed"]),
    )
    c_inst, b_inst = hb1926.instrument_constants(dv, lv, qv, g=hb1926.G_HB1926)
    aq = c_inst * h0_cm * rho_bz
    t_bz = (mu_bz + float(np.sqrt(mu_bz ** 2 + 4.0 * aq * b_inst * rho_bz))) / (2.0 * aq)
    p_head = h0_cm * rho_bz
    gd_bz = float(hb1926.apparent_wall_shear_rate(qv / t_bz, dv))

    sub1 = t1[t1["source"] == src_lbl].sort_values("rubber_pct")
    for _, r1 in sub1.iterrows():
        c_pct = float(r1["rubber_pct"])
        rel_obs = float(r1["relative_time_of_flow"])
        r4 = t4[(t4["viscometer"] == vc) & np.isclose(t4["conc_pct"], c_pct)].iloc[0]
        n_v, i_v = float(r4["n"]), float(r4["I"])
        t_pl = qv * i_v / (d4l_v * (p_head ** n_v))
        rel_pl = t_pl / t_bz
        q_obs = qv / (rel_obs * t_bz)
        gd_w_obs = float(
            hb1926.weissenberg_rabinowitsch_shear_rate(p_head, q_obs, dv, n_1926=n_v, method="analytical")[
                "gamma_dot_wall_s"
            ]
        )
        efflux_rows.append(
            {
                "Visc.": vc,
                "Conc. (%)": c_pct,
                "Table I t/t_bz": rel_obs,
                "Power-law extrap t/t_bz": round(rel_pl, 2),
                "Extrap / Obs": round(rel_pl / rel_obs, 3),
                "Gravity gd_w (s^-1)": round(gd_w_obs, 1),
                "gd_bz / gd_w": round(gd_bz / gd_w_obs, 1),
            }
        )

df_efflux = pd.DataFrame(efflux_rows)
low_c_mask = df_efflux["Conc. (%)"] < 0.85
med_low_c_err = float(np.median(np.abs(df_efflux.loc[low_c_mask, "Extrap / Obs"] - 1.0)))
max_rate_drop = float(df_efflux["gd_bz / gd_w"].max())
print(
    f"Table I vs Table IV (c <= 0.80%): median |Δ(t/t_bz)| = {100.0 * med_low_c_err:.2f}%; "
    f"wall shear-rate drop from benzene to 1.19%: {max_rate_drop:.1f}x"
)
assert med_low_c_err < 0.035
assert max_rate_drop > 45.0
df_efflux
"""
    ),
    code(
        r"""
# Part 2: Tier-1 verification of fixed-mesh Papanastasiou FVM PDE solver against exact plug-flow profile
dp_pde, ty_pde, khb_pde, m_pde = 3200.0, 2.2, 0.85, 0.72
r_pde, l_pde = 5.0e-4, 0.12
q_exact_pde = float(hb1926.herschel_bulkley_capillary_flow(dp_pde, ty_pde, khb_pde, m_pde, r_pde, l_pde))
u_mean_pde = q_exact_pde / (np.pi * (r_pde ** 2))
bn_val = float(hb1926.bingham_number(ty_pde, khb_pde, m_pde, u_mean_pde, r_pde))

reg_rows = []
prev_u_err = None
r_fine = np.linspace(0.0, r_pde, 513)
ex_fine = hb1926.herschel_bulkley_velocity_profile(r_fine, dp_pde, ty_pde, khb_pde, m_pde, r_pde, l_pde)

for reg_rate in (1.0, 0.1, 0.01, 1.0e-3):
    sol_fvm = hb1926.papanastasiou_capillary_profile(
        dp_pde, ty_pde, khb_pde, m_pde, r_pde, l_pde, n_cells=512, reg_rate=reg_rate
    )
    u_linf = float(np.max(np.abs(sol_fvm["u_z"] - ex_fine["u_z"]))) / float(ex_fine["u_plug"])
    q_err = abs(sol_fvm["q"] - q_exact_pde) / q_exact_pde
    p_reg = np.nan if prev_u_err is None else float(np.log10(prev_u_err / u_linf))
    m_reg_dimless = (u_mean_pde / r_pde) / reg_rate
    reg_rows.append(
        {
            "reg_rate gd_0 (s^-1)": f"{reg_rate:.0e}",
            "M_reg = (U/R)/gd_0": f"{m_reg_dimless:.1e}",
            "Newton steps": sol_fvm["n_iter"],
            "||R||_inf": f"{sol_fvm['residual_inf']:.2e}",
            "Velocity L_inf error": f"{u_linf:.3e}",
            "Flux |Δq|/q": f"{q_err:.3e}",
            "Reg. order p": "—" if np.isnan(p_reg) else f"{p_reg:.3f}",
        }
    )
    prev_u_err = u_linf
    assert sol_fvm["residual_inf"] < 1.0e-9

print(f"Operating Bingham number Bn = {bn_val:.3f} (dimensionless plug radius r_p/R = {ex_fine['xi_plug']:.3f})")
assert 0.95 < float(reg_rows[-1]["Reg. order p"]) < 1.10
pd.DataFrame(reg_rows).set_index("reg_rate gd_0 (s^-1)")
"""
    ),
    code(
        r"""
# Two-panel visualization:
# (a) 1926 Table I & Fig. 1 relative efflux times vs high-pressure power-law extrapolation
# (b) Fixed-mesh Papanastasiou FVM PDE plug emergence vs exact Herschel-Bulkley velocity & shear-rate profile
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.5, 3.9))

for _, grp_d in fig1_dotted.groupby("curve"):
    gd_s = grp_d.sort_values("rubber_pct")
    ax1.plot(gd_s["rubber_pct"], gd_s["relative_time_of_flow"], ls=":", color=INK2, lw=0.9, alpha=0.7)
ax1.plot([], [], ls=":", color=INK2, lw=1.0, label="van Rossem dotted family (Fig. 1)")

vr = t1[t1["source"] == "van Rossem"].sort_values("rubber_pct")
ax1.plot(vr["rubber_pct"], vr["relative_time_of_flow"], "d", color=COLORS["plum"], mfc="white", ms=4.5, label="van Rossem (Table I)")

for vc in ("O1", "O2"):
    sub_e = df_efflux[df_efflux["Visc."] == vc].sort_values("Conc. (%)")
    mark_viscometer(ax1, sub_e["Conc. (%)"], sub_e["Table I t/t_bz"], vc, label=f"{INSTR[vc]['label']} (Table I)")

sub_o1 = df_efflux[df_efflux["Visc."] == "O1"].sort_values("Conc. (%)")
ax1.plot(
    sub_o1["Conc. (%)"],
    sub_o1["Power-law extrap t/t_bz"],
    "--",
    color=COLORS["carmine"],
    lw=1.4,
    label="High-$P$ power-law extrap. (O1)",
)

ax1.set_xlim(0.0, 1.25)
ax1.set_ylim(0.0, 102.0)
ax1.set_xlabel("Rubber concentration (wt %)")
ax1.set_ylabel(r"Relative time of flow $t / t_{\mathrm{benzene}}$")
ax1.set_title("(a) Table I gravity efflux vs power-law extrapolation")
ax1.legend(loc="upper left", fontsize=7.3)

# Panel (b): Fixed-mesh Papanastasiou FVM PDE velocity profiles converging onto the exact flat plug core
ax2.plot(
    ex_fine["u_z"] / ex_fine["u_plug"],
    r_fine / r_pde,
    color=INK,
    lw=2.0,
    label=f"Exact HB plug profile ($r_p/R = {ex_fine['xi_plug']:.2f}$)",
)
ax2.axhline(ex_fine["xi_plug"], color=INK2, ls=":", lw=0.9, label="Exact yield surface $r = r_p$")

for reg_val, col_r, ls_r, lbl_r in (
    (1.2, COLORS["plum"], "--", r"FVM PDE ($\dot\gamma_0 = 1.2\ \mathrm{s^{-1}}$, coarse reg.)"),
    (0.35, COLORS["cerulean"], "-.", r"FVM PDE ($\dot\gamma_0 = 0.35\ \mathrm{s^{-1}}$, medium reg.)"),
    (1.0e-3, COLORS["carmine"], ":", r"FVM PDE ($\dot\gamma_0 = 10^{-3}\ \mathrm{s^{-1}}$, converged)"),
):
    sol_r = hb1926.papanastasiou_capillary_profile(
        dp_pde, ty_pde, khb_pde, m_pde, r_pde, l_pde, n_cells=256, reg_rate=reg_val
    )
    ax2.plot(sol_r["u_z"] / ex_fine["u_plug"], sol_r["r"] / r_pde, color=col_r, ls=ls_r, lw=1.5, label=lbl_r)

ax2.set_xlim(0.0, 1.24)
ax2.set_ylim(0.0, 1.02)
ax2.set_xlabel(r"Normalised axial velocity $u_z(r) / u_{\mathrm{plug,exact}}$")
ax2.set_ylabel(r"Dimensionless radial coordinate $r / R$")
ax2.set_title(f"(b) Fixed-mesh Papanastasiou PDE ($Bn = {bn_val:.2f}$)")
ax2.legend(loc="lower left", fontsize=7.1, frameon=True, facecolor="white", framealpha=0.9, edgecolor="none")

fig.tight_layout()
plt.show()
"""
    ),
    md(
        r"""
### How to Read This Figure

- **Panel (a)** connects Section II of Herschel and Bulkley (1926) (`Table I` and `Fig. 1`) directly to Section IV (`Table IV`). Under gravity head alone ($P_0 \approx 11$ to $13\ \mathrm{gf/cm^2}$), the Table IV power-law constants reproduce the Table I relative efflux times within $0.8\%$ to $3.2\%$ from $0.20\%$ through $0.59\%$ rubber concentration, and within $4\%$ to $7\%$ at $0.79\%$. Above $0.80\%$, however, extrapolating the high-pressure power law ($P = 63$ to $240\ \mathrm{gf/cm^2}$, dashed red curve) shoots up to $t / t_{\mathrm{bz}} \approx 97$, whereas the actual gravity-head Table I measurements bend smoothly to $55.5$ (`O2`) and $57.8$ (`O1`), tracking van Rossem's family of curves. Two physical effects explain this divergence: (i) at the low gravity wall shear rate ($\dot\gamma_w \approx 66\ \mathrm{s^{-1}}$, $51\times$ lower than pure benzene's $\sim 3365\ \mathrm{s^{-1}}$ in `O1`), the polymer solution approaches a finite zero-shear plateau viscosity $\eta_0$ rather than diverging like $\dot\gamma^{m-1}$, and (ii) the gravity tests were run prior to the high-pressure air blow-through evaporation that concentrated the $0.993\%$ and $1.19\%$ Ostwald runs in Fig. 2.
- **Panel (b)** demonstrates modern fixed-mesh viscoplastic PDE simulation (`hb1926.papanastasiou_capillary_profile`) at $Bn = 1.65$ ($r_p / R = 0.33$). The solver receives **only** the uniform radial grid $r \in [0, R]$ and the smooth Papanastasiou constitutive relation—never the location of $r_p$. At coarse regularisation ($\dot\gamma_0 = 1.2\ \mathrm{s^{-1}}$, purple dashed), residual creep inside the core slightly overpredicts centreline velocity; refining $\dot\gamma_0$ to $0.35\ \mathrm{s^{-1}}$ and $10^{-3}\ \mathrm{s^{-1}}$ (red dotted) locks onto the exact analytical flat plug core across $r / R \in [0, 0.33]$ to five significant digits (`L_inf error < 10^-4`).

## Conceptual Exploration & Self-Check Questions

<details>
<summary><b>Self-Check 1:</b> Why did Kirchhof's (1914) relative flow times in Table I (4.7 at 1.0%, 97.4 at 3.0%) sit an order of magnitude below van Rossem's and Herschel and Bulkley's curves (61.8 at 1.0%)?</summary>

As Herschel and Bulkley note in the German paper (p. 292–293), rubber macromolecular chains degrade rapidly under mechanical mastication, heat, or vigorous mechanical shaking (*"Shaking on a mechanical shaker was found to give solutions which showed a shorter time of flow"*). Herschel and Bulkley used unmilled pale crepe rubber dissolved gently in the dark, preserving high molecular weight and entanglement viscosity.
</details>

<details>
<summary><b>Self-Check 2:</b> In a Papanastasiou regularised viscoplastic simulation, can a truly rigid zero-strain-rate plug (γ̇ ≡ 0 everywhere on a finite region) ever exist at finite M_reg?</summary>

At any finite regularisation parameter ($0 < \dot\gamma_0 < \infty$), the core behaves as an ultra-viscous Newtonian fluid of viscosity $\eta_{\mathrm{core}} \approx \tau_y / \dot\gamma_0 + K_{\mathrm{HB}}\dot\gamma_0^{m-1}$, so $\dot\gamma(r) = \tau(r) / \eta_{\mathrm{core}} = O(\dot\gamma_0) > 0$ for $r > 0$. True rigid arrest ($\dot\gamma \equiv 0$) is approached at rate $O(\dot\gamma_0)$ as $\dot\gamma_0 \to 0$, or enforced exactly only by non-smooth variational methods such as Augmented Lagrangian / ADMM solvers.
</details>

## Exercises

1. **Quantifying the $> 50\times$ wall shear-rate variation across Table I:** Compute the true wall shear stress $\tau_w$ ($\mathrm{Pa}$), true wall shear rate $\dot\gamma_w$ ($\mathrm{s^{-1}}$), and apparent viscosity $\eta = \tau_w / \dot\gamma_w$ ($\mathrm{mPa\cdot s}$) for pure benzene and all six `O1` and `O2` rubber concentrations in Table I, plotting the hidden shear-rate trajectory traversed during a single-head Ostwald concentration sweep.
2. **Decoupling spatial $O(h^2)$ discretization error from $O(\dot\gamma_0)$ Papanastasiou regularisation error:** Run `hb1926.papanastasiou_capillary_profile` across mesh sizes $N \in \{32, 64, 128, 256, 512\}$ at two regularisation scales: tight ($\dot\gamma_0 = 10^{-5}\ \mathrm{s^{-1}}$, isolating spatial error) and moderate ($\dot\gamma_0 = 0.2\ \mathrm{s^{-1}}$, showing error plateauing once spatial error drops below regularisation bias).
3. **Dimensionless plug radius $r_p / R$ as a function of Bingham number $Bn$:** Sweep driving pressures across two decades so that the operating Bingham number $Bn = \tau_y / [K_{\mathrm{HB}}(\bar{U}/R)^m]$ spans $[0.05, 15]$ for $m \in \{0.5, 0.75, 1.0\}$, and verify agreement between the fixed-mesh Papanastasiou FVM PDE flow rate and the closed-form Herschel–Bulkley law across the entire $Bn$ range.
"""
    ),
]
