"""Chapter 03: True Wall Shear Stress and Shear Rate via Weissenberg-Rabinowitsch-Mooney."""
from __future__ import annotations

from lessons._preamble import BOOTSTRAP_CELL, code, md

CELLS: list[tuple[str, str]] = [
    md(
        r"""
# 3. Replotting the 1926 Data in Modern SI Rheological Variables

In 1926, Herschel and Bulkley plotted instrument-level variables—volumetric flow rate $q$ ($\mathrm{cm^3/s}$) against driving pressure $P$ ($\mathrm{gf/cm^2}$)—because the general capillary shear-rate transformation for non-Newtonian fluids was not published until Herzog and Weissenberg (1928), Rabinowitsch (1929), and Mooney (1931) two to five years later.

Replotting all four 1926 viscometers (`113` Bingham measurements from Table III plus `52` digitised Ostwald measurements from German Fig. 2) in modern SI material variables—wall shear stress $\tau_w$ ($\mathrm{Pa}$), true wall shear rate $\dot{\gamma}_w$ ($\mathrm{s^{-1}}$), and steady shear viscosity $\eta(\dot{\gamma}_w) = \tau_w / \dot{\gamma}_w$ ($\mathrm{Pa\cdot s}$)—directly tests whether the four capillaries measure a single underlying constitutive curve. Doing so accurately requires evaluating the **local** logarithmic slope $b(P) = \mathrm{d}\ln q / \mathrm{d}\ln P$ rather than assuming a constant slope $n$ when the initial pressure offset $K > 0$.

> **Companion worked solutions:** [Chapter 3 Worked Solutions](../solutions/03_solutions.ipynb)

## Learning Objectives

After completing this chapter, you will be able to:

1. Transform raw capillary $(P, q)$ data into true wall shear stress $\tau_w$ ($\mathrm{Pa}$) and apparent wall shear rate $\dot{\gamma}_{\mathrm{app}} = 32 q / (\pi d^3)$ ($\mathrm{s^{-1}}$) using standard SI gravity $g_n = 980.665\ \mathrm{cm/s^2}$.
2. Derive and apply the exact Weissenberg–Rabinowitsch correction $\dot{\gamma}_w = \dot{\gamma}_{\mathrm{app}}(3 + b) / 4$ with $b(P) = \mathrm{d}\ln q / \mathrm{d}\ln P = n P / (P - K)$ for $K \geq 0$, and verify it against model-free monotone PCHIP differentiation.
3. Collapse the multi-capillary 1926 rubber–benzene datasets onto master $\tau_w(\dot{\gamma}_w)$ and $\eta(\dot{\gamma}_w)$ curves and quantify the $4.4\%$ wall shear-rate error avoided by accounting for $K > 0$ at low pressures in Bingham No. 2.
"""
    ),
    md(
        r"""
## Physical Principles: The Weissenberg–Rabinowitsch Equation for $K \geq 0$

In any circular tube of diameter $d = 2R$ and length $L$, axial force equilibrium gives the wall shear stress independently of the fluid's constitutive equation:

$$
\tau_w = \frac{\Delta p\,d}{4 L}, \qquad \Delta p = P\,g_n \times 0.1\ \mathrm{Pa}\quad (1\ \mathrm{gf/cm^2} = 98.0665\ \mathrm{Pa}).
$$

For a Newtonian fluid, the parabolic velocity profile yields the apparent wall shear rate $\dot{\gamma}_{\mathrm{app}} = 32 q / (\pi d^3) = 4 q / (\pi R^3)$. For any steady, laminar, incompressible fluid with no wall slip ($u_z(R) = 0$) whose shear rate $\dot{\gamma} = f(\tau)$ depends only on local shear stress $\tau = \tau_w (r / R)$, changing variables from $r$ to $\tau$ in the flux integral gives

$$
\frac{\dot{\gamma}_{\mathrm{app}}}{4} = \frac{q}{\pi R^3} = \frac{1}{\tau_w^3}\int_0^{\tau_w} \tau^2 f(\tau)\,\mathrm{d}\tau.
$$

Multiplying both sides by $\tau_w^3$ and differentiating with respect to $\tau_w$ via Leibniz's rule yields the exact **Weissenberg–Rabinowitsch equation**:

$$
\dot{\gamma}_w = f(\tau_w) = \dot{\gamma}_{\mathrm{app}}\left(\frac{3 + b}{4}\right), \qquad b = \frac{\mathrm{d}\ln q}{\mathrm{d}\ln \tau_w} = \frac{\mathrm{d}\ln q}{\mathrm{d}\ln P} = \frac{1}{n'},
$$

where $n' = \mathrm{d}\ln \tau_w / \mathrm{d}\ln \dot{\gamma}_{\mathrm{app}}$ is the local Metzner–Reed flow index.

### Crucial Distinction When $K > 0$

When Herschel and Bulkley's empirical fit $q = k(P - K)^n$ has $K = 0$, the log–log slope is constant: $b = n$, so $(3 + b)/4 = (3 + n)/4$. However, for the two concentrated series in Bingham No. 2 (`1.004%` with $K = 10\ \mathrm{gf/cm^2}$, and `1.190%` with $K = 15\ \mathrm{gf/cm^2}$), differentiating $\ln q = \ln k + n\ln(P - K)$ with respect to $\ln P$ gives

$$
b(P) = P\,\frac{\mathrm{d}\ln q}{\mathrm{d}P} = \frac{n\,P}{P - K} > n.
$$

At the lowest measured pressure of the `1.190%` run ($P = 124.4\ \mathrm{gf/cm^2}, K = 15\ \mathrm{gf/cm^2}, n = 1.42$), $b(P) = 1.42 \times 124.4 / 109.4 = 1.615$—which is $13.7\%$ steeper than $n = 1.42$, increasing the true wall shear rate $\dot{\gamma}_w$ by $(3 + 1.615)/(3 + 1.42) - 1 = +4.41\%$.

## Inside the Algorithm

1. For every series in Table III (`B3`, `B2`) and digitised Fig. 2 (`O1`, `O2`), compute $\tau_w$ in $\mathrm{Pa}$ using `hb1926.wall_shear_stress_pa(..., g=G_STD)` and evaluate $\dot{\gamma}_w$ using `hb1926.weissenberg_rabinowitsch_shear_rate` with `method="analytical"` ($b = n P / (P - K)$).
2. Cross-check `method="analytical"` against model-free monotone spline differentiation (`method="pchip"`) and quadratic log–log differentiation (`method="poly2"`) on the `K > 0` runs, verifying that the data themselves exhibit the elevated local slope $b(P) > n$.
"""
    ),
    code(BOOTSTRAP_CELL),
    code(
        r"""
# Audit the K > 0 Weissenberg-Rabinowitsch correction on Bingham No. 2 (1.004% and 1.190%)
visc = hb1926.load_viscometers()
t3 = hb1926.load_table3(as_dataframe=True)
t4 = hb1926.load_table4(as_dataframe=True)
fig2_dig = hb1926.load_records("fig2_ostwald", as_dataframe=True)

wr_audit_rows = []
for conc_k in (1.004, 1.190):
    r4 = t4[(t4["viscometer"] == "B2") & np.isclose(t4["conc_pct"], conc_k)].iloc[0]
    sub = t3[(t3["viscometer"] == "B2") & np.isclose(t3["conc_pct"], conc_k)].sort_values("P_g_per_cm2")
    p_arr = sub["P_g_per_cm2"].to_numpy(float)
    q_arr = sub["q_cm3_per_s"].to_numpy(float)
    d_b2 = float(visc["B2"]["d_cm"])

    wr_exact = hb1926.weissenberg_rabinowitsch_shear_rate(
        p_arr, q_arr, d_b2, n_1926=float(r4["n"]), K_gf_cm2=float(r4["K_g_per_cm2"]), method="analytical"
    )
    wr_const = hb1926.weissenberg_rabinowitsch_shear_rate(
        p_arr, q_arr, d_b2, n_1926=float(r4["n"]), K_gf_cm2=float(r4["K_g_per_cm2"]), method="constant_n"
    )
    wr_poly2 = hb1926.weissenberg_rabinowitsch_shear_rate(p_arr, q_arr, d_b2, method="poly2")

    slope_boost_pct = 100.0 * (wr_exact["d_ln_q_d_ln_P"][0] / float(r4["n"]) - 1.0)
    rate_boost_pct = 100.0 * (wr_exact["gamma_dot_wall_s"][0] / wr_const["gamma_dot_wall_s"][0] - 1.0)
    poly_agree_pct = 100.0 * float(
        np.median(np.abs(wr_poly2["gamma_dot_wall_s"] / wr_exact["gamma_dot_wall_s"] - 1.0))
    )

    wr_audit_rows.append(
        {
            "Series": f"B2, {conc_k:.3f}%",
            "K (gf/cm^2)": int(r4["K_g_per_cm2"]),
            "P_min (gf/cm^2)": f"{p_arr[0]:.1f}",
            "n (Table IV)": f"{float(r4['n']):.2f}",
            "b(P_min) = nP/(P-K)": f"{wr_exact['d_ln_q_d_ln_P'][0]:.3f}",
            "Slope excess at P_min (%)": f"+{slope_boost_pct:.2f}",
            "Shear-rate correction at P_min (%)": f"+{rate_boost_pct:.2f}",
            "Median |poly2 vs exact| (%)": f"{poly_agree_pct:.2f}",
        }
    )

df_wr_audit = pd.DataFrame(wr_audit_rows).set_index("Series")
assert float(df_wr_audit.loc["B2, 1.190%", "Shear-rate correction at P_min (%)"].lstrip("+")) > 4.3
df_wr_audit
"""
    ),
    code(
        r"""
# Transform all 165 points (113 Bingham Table III + 52 Ostwald Fig. 2) to modern SI (tau_w, gamma_dot_w, eta)
si_rows = []
for src_df, is_ostwald in ((t3, False), (fig2_dig, True)):
    for (v, c), grp in src_df.groupby(["viscometer", "conc_pct"]):
        r4 = t4[(t4["viscometer"] == v) & np.isclose(t4["conc_pct"], c)].iloc[0]
        dv, lv = float(visc[v]["d_cm"]), float(visc[v]["l_cm"])
        p_arr = grp["P_g_per_cm2"].to_numpy(float)
        q_arr = grp["q_cm3_per_s"].to_numpy(float)
        tw_pa = np.asarray(hb1926.wall_shear_stress_pa(p_arr, dv, lv, g=hb1926.G_STD), dtype=float)
        wr = hb1926.weissenberg_rabinowitsch_shear_rate(
            p_arr,
            q_arr,
            dv,
            n_1926=float(r4["n"]),
            K_gf_cm2=float(r4["K_g_per_cm2"]),
            method="analytical",
        )
        gd_w = np.asarray(wr["gamma_dot_wall_s"], dtype=float)
        for pj, qj, twj, gdj in zip(p_arr, q_arr, tw_pa, gd_w):
            si_rows.append(
                {
                    "viscometer": v,
                    "conc_pct": float(c),
                    "is_ostwald": is_ostwald,
                    "P_gf_cm2": float(pj),
                    "q_cm3_s": float(qj),
                    "tau_w_pa": float(twj),
                    "gamma_dot_w_s": float(gdj),
                    "eta_pa_s": float(twj / gdj),
                }
            )

df_si = pd.DataFrame(si_rows)
assert len(df_si) == 165

# Verify multi-capillary collapse of true viscosity at c ≈ 0.69% (B3 0.693% vs B2 0.692%) at overlapping shear rates
b3_69 = df_si[(df_si["viscometer"] == "B3") & np.isclose(df_si["conc_pct"], 0.693)].sort_values("gamma_dot_w_s")
b2_69 = df_si[(df_si["viscometer"] == "B2") & np.isclose(df_si["conc_pct"], 0.692)].sort_values("gamma_dot_w_s")
gd_overlap = np.geomspace(
    max(b3_69["gamma_dot_w_s"].min(), b2_69["gamma_dot_w_s"].min()),
    min(b3_69["gamma_dot_w_s"].max(), b2_69["gamma_dot_w_s"].max()),
    20,
)
eta_b3_interp = np.exp(np.interp(np.log(gd_overlap), np.log(b3_69["gamma_dot_w_s"]), np.log(b3_69["eta_pa_s"])))
eta_b2_interp = np.exp(np.interp(np.log(gd_overlap), np.log(b2_69["gamma_dot_w_s"]), np.log(b2_69["eta_pa_s"])))
overlap_rel_diff = float(np.median(np.abs(eta_b2_interp / eta_b3_interp - 1.0)))
print(f"Median true viscosity difference between B3 and B2 across overlap at c ≈ 0.69%: {100.0 * overlap_rel_diff:.2f}%")
assert overlap_rel_diff < 0.045
"""
    ),
    code(
        r"""
# Two-panel SI constitutive master plot:
# (a) True wall shear stress tau_w (Pa) vs true wall shear rate gamma_dot_w (s^-1)
# (b) True shear viscosity eta (Pa*s) vs true wall shear rate gamma_dot_w (s^-1)
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.5, 4.0))

# Plot smooth constitutive guide curves for each Bingham concentration band first
conc_bands = [
    (0.399, "0.40%", ("B2",)),
    (0.599, "0.60%", ("B3",)),
    (0.693, "0.69%", ("B3", "B2")),
    (0.800, "0.80%", ("B3", "O1", "O2")),
    (0.993, "1.00%", ("B3", "B2")),
    (1.107, "1.11%", ("B3",)),
    (1.210, "1.20%", ("B3", "B2")),
]

for c_nom, c_lbl, viscs_fit in conc_bands:
    sub_b = df_si[
        df_si["viscometer"].isin(viscs_fit) & (np.abs(df_si["conc_pct"] - c_nom) < 0.022)
    ].sort_values("gamma_dot_w_s")
    lx, ly = np.log(sub_b["gamma_dot_w_s"].to_numpy()), np.log(sub_b["tau_w_pa"].to_numpy())
    deg = 2 if c_nom >= 0.99 else 1
    poly = np.poly1d(np.polyfit(lx, ly, deg))
    xg = np.geomspace(sub_b["gamma_dot_w_s"].min() * 0.92, sub_b["gamma_dot_w_s"].max() * 1.06, 100)
    yg = np.exp(poly(np.log(xg)))
    ax1.plot(xg, yg, color=INK2, lw=0.9, alpha=0.75, zorder=2)
    ax2.plot(xg, yg / xg, color=INK2, lw=0.9, alpha=0.75, zorder=2)

    # Place concentration callout cleanly in open whitespace for both panels
    if c_lbl == "1.11%":
        idx_pt, dx_pt, dy_pt, ha_pt = 0, -4, 0, "right"
    elif c_lbl == "0.80%":
        idx_pt, dx_pt, dy_pt, ha_pt = 0, 2, -7, "left"
    else:
        idx_pt, dx_pt, dy_pt, ha_pt = -1, 4, 0, "left"
    ax1.annotate(
        c_lbl,
        xy=(xg[idx_pt], yg[idx_pt]),
        xytext=(dx_pt, dy_pt),
        textcoords="offset points",
        fontsize=7.6,
        color=INK,
        va="center",
        ha=ha_pt,
    )
    idx_b = 0 if c_lbl == "1.11%" else -1
    dx_b = -4 if c_lbl == "1.11%" else 4
    ha_b = "right" if c_lbl == "1.11%" else "left"
    ax2.annotate(
        c_lbl,
        xy=(xg[idx_b], yg[idx_b] / xg[idx_b]),
        xytext=(dx_b, 0),
        textcoords="offset points",
        fontsize=7.6,
        color=INK,
        va="center",
        ha=ha_b,
    )

for v in ("O1", "O2", "B3", "B2"):
    sub_v = df_si[df_si["viscometer"] == v]
    mark_viscometer(ax1, sub_v["gamma_dot_w_s"], sub_v["tau_w_pa"], v, ms=4.3)
    mark_viscometer(ax2, sub_v["gamma_dot_w_s"], sub_v["eta_pa_s"], v, ms=4.3)

from matplotlib.ticker import FuncFormatter, NullFormatter, ScalarFormatter

ax1.set_xscale("log")
ax1.set_yscale("log")
ax1.set_xlim(130.0, 14500.0)
ax1.set_ylim(1.8, 88.0)
ax1.set_xticks([200, 500, 1000, 2000, 5000, 10000])
ax1.xaxis.set_major_formatter(ScalarFormatter())
ax1.xaxis.set_minor_formatter(NullFormatter())
ax1.set_yticks([2, 5, 10, 20, 50])
ax1.yaxis.set_major_formatter(ScalarFormatter())
ax1.yaxis.set_minor_formatter(NullFormatter())
ax1.set_xlabel(r"True wall shear rate $\dot{\gamma}_w$ ($\mathrm{s^{-1}}$)")
ax1.set_ylabel(r"Wall shear stress $\tau_w$ ($\mathrm{Pa}$)")
ax1.set_title(r"(a) Master flow curves $\tau_w(\dot{\gamma}_w)$")
ax1.legend(loc="upper left", fontsize=7.8)

ax2.set_xscale("log")
ax2.set_yscale("log")
ax2.set_xlim(130.0, 14500.0)
ax2.set_ylim(1.9e-3, 0.042)
ax2.set_xticks([200, 500, 1000, 2000, 5000, 10000])
ax2.xaxis.set_major_formatter(ScalarFormatter())
ax2.xaxis.set_minor_formatter(NullFormatter())
ax2.set_yticks([0.002, 0.004, 0.006, 0.01, 0.02, 0.04])
ax2.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
ax2.yaxis.set_minor_formatter(NullFormatter())
ax2.set_xlabel(r"True wall shear rate $\dot{\gamma}_w$ ($\mathrm{s^{-1}}$)")
ax2.set_ylabel(r"Steady shear viscosity $\eta = \tau_w / \dot{\gamma}_w$ ($\mathrm{Pa\cdot s}$)")
ax2.set_title(r"(b) Shear-thinning viscosity $\eta(\dot{\gamma}_w)$")
ax2.legend(loc="upper right", fontsize=7.8)

fig.tight_layout()
plt.show()
"""
    ),
    md(
        r"""
### How to Read This Figure

- **Panel (a)** places all `165` flow–pressure points from the four 1926 instruments on a single true constitutive diagram $\tau_w(\dot{\gamma}_w)$ in pascals and reciprocal seconds. Across every concentration where Bingham No. 3 ($\triangle$, $d = 0.1018\ \mathrm{cm}$) and Bingham No. 2 ($\square$, $d = 0.0689\ \mathrm{cm}$) overlap (`0.69%`, `1.00%`, `1.20%`), the two instruments collapse onto a single curve, with Bingham No. 2 extending each concentration band to higher wall shear stresses ($50\text{–}70\ \mathrm{Pa}$) and revealing subtle low-stress upward curvature on the `1.00%` and `1.20%` curves where $K > 0$.
- **Panel (b)** replots the same data as steady shear viscosity $\eta(\dot{\gamma}_w) = \tau_w / \dot{\gamma}_w$ ($\mathrm{Pa\cdot s}$). Even the `0.40%` solution ($n = 1.14, m = 0.88$) exhibits clear shear thinning across a decade of shear rate, while the `1.20%` solution thins by more than a factor of three between $50\ \mathrm{s^{-1}}$ and $1100\ \mathrm{s^{-1}}$ (`80 mPa·s` down to `25 mPa·s`, roughly $40\text{–}130\times$ pure benzene's viscosity of $\sim 0.56\ \mathrm{mPa\cdot s}$ at $30\ ^\circ\mathrm{C}$). At `0.80%`, the digitised Ostwald points (`O1`, `O2`) agree closely with `B3`, whereas at `0.99%` and `1.19%` the open-bulb Ostwald runs sit systematically higher due to solvent evaporation during air blow-through (German paper, p. 295).

## Exercises

1. **Magnitude of the non-Newtonian Rabinowitsch correction $(3 + b) / 4$:** Across all `113` Bingham measurements in Table III, compute the percentage difference $100(\dot{\gamma}_w / \dot{\gamma}_{\mathrm{app}} - 1) = 25(b - 1)$ between the true wall shear rate and the Newtonian apparent shear rate. Identify which measurement has the largest Rabinowitsch correction and compare the exact $K > 0$ result against the naive $b = n$ approximation.
2. **Checking absence of wall slip via Mooney's criterion (`B3` vs `B2`):** In the absence of wall slip ($u_s = 0$), plotting apparent shear rate $\dot{\gamma}_{\mathrm{app}} = 32 q / (\pi d^3)$ at fixed wall shear stress $\tau_w$ for two capillaries of different diameters $d_{\mathrm{B3}} = 0.1018\ \mathrm{cm}$ and $d_{\mathrm{B2}} = 0.0689\ \mathrm{cm}$ must yield identical curves independent of $1/d$. Interpolate $\dot{\gamma}_{\mathrm{app}}(\tau_w)$ on the overlapping $\tau_w$ interval at $c \approx 0.69\%$ and place an upper bound on any apparent slip velocity $u_s$ ($\mathrm{mm/s}$) from Mooney's relation $\dot{\gamma}_{\mathrm{app}}(\tau_w, d) = \dot{\gamma}_{\mathrm{app},0}(\tau_w) + 8 u_s(\tau_w) / d$.
"""
    ),
]
