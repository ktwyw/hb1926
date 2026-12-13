"""Worked Solutions for Chapter 06: Table I Shear-Rate Drift, FVM Error Decoupling & Bingham-Number Sweep."""
from __future__ import annotations

from lessons._preamble import BOOTSTRAP_CELL, code, md, nav_header

CELLS: list[tuple[str, str]] = [
    md(
        nav_header(6, is_solution=True)
        + r"""

# Chapter 6 — Worked Solutions: Gravity-Efflux Shear-Rate Drift, PDE Error Decoupling, and Bingham-Number Scaling

Complete solutions, assertions, and plots for all three Chapter 6 exercises:

1. **Hidden $> 50\times$ wall shear-rate trajectory across Table I** (`O1` and `O2`, $0\%$ to $1.19\ \mathrm{wt\%}$).
2. **Spatial $O(h^2)$ vs regularisation $O(\dot\gamma_0)$ error decoupling** in the fixed-mesh Papanastasiou FVM PDE solver.
3. **Dimensionless plug radius $r_p / R$ vs Bingham number $Bn$** across $m \in \{0.5, 0.75, 1.0\}$.
"""
    ),
    code(BOOTSTRAP_CELL),
    code(
        r"""
# Exercise 1: Compute wall shear stress, wall shear rate, and viscosity across Table I (benzene + 6 concentrations)
t1 = hb1926.load_table1(as_dataframe=True)
t4 = hb1926.load_table4(as_dataframe=True)
visc = hb1926.load_viscometers()
rho_bz, mu_bz = 0.868, 0.00562

traj_rows = []
for vc, src_lbl, h0_cm in (
    ("O1", "Herschel and Bulkley, Ostwald No. 1", 14.8),
    ("O2", "Herschel and Bulkley, Ostwald No. 2", 12.8),
):
    vd = visc[vc]
    dv, lv, qv = float(vd["d_cm"]), float(vd["l_cm"]), float(vd["Q_cm3"])
    c_inst, b_inst = hb1926.instrument_constants(dv, lv, qv, g=hb1926.G_HB1926)
    aq = c_inst * h0_cm * rho_bz
    t_bz = (mu_bz + float(np.sqrt(mu_bz ** 2 + 4.0 * aq * b_inst * rho_bz))) / (2.0 * aq)
    p_head_bz = h0_cm * rho_bz - (b_inst * rho_bz) / (c_inst * (t_bz ** 2))
    tw_bz_pa = float(hb1926.wall_shear_stress_pa(p_head_bz, dv, lv, g=hb1926.G_STD))
    gd_bz = float(hb1926.apparent_wall_shear_rate(qv / t_bz, dv))
    traj_rows.append({"viscometer": vc, "conc_pct": 0.0, "tau_w_pa": tw_bz_pa, "gd_w_s": gd_bz, "eta_mpas": 1e3 * tw_bz_pa / gd_bz})

    p_head = h0_cm * rho_bz
    tw_pa = float(hb1926.wall_shear_stress_pa(p_head, dv, lv, g=hb1926.G_STD))
    sub1 = t1[t1["source"] == src_lbl].sort_values("rubber_pct")
    for _, r1 in sub1.iterrows():
        c_pct = float(r1["rubber_pct"])
        t_flow = float(r1["relative_time_of_flow"]) * t_bz
        r4 = t4[(t4["viscometer"] == vc) & np.isclose(t4["conc_pct"], c_pct)].iloc[0]
        gd_w = float(
            hb1926.weissenberg_rabinowitsch_shear_rate(
                p_head, qv / t_flow, dv, n_1926=float(r4["n"]), method="analytical"
            )["gamma_dot_wall_s"]
        )
        traj_rows.append(
            {"viscometer": vc, "conc_pct": c_pct, "tau_w_pa": tw_pa, "gd_w_s": gd_w, "eta_mpas": 1e3 * tw_pa / gd_w}
        )

df_traj = pd.DataFrame(traj_rows)
o1_tr = df_traj[df_traj["viscometer"] == "O1"].sort_values("conc_pct")
rate_ratio_o1 = float(o1_tr["gd_w_s"].iloc[0] / o1_tr["gd_w_s"].iloc[-1])
print(
    f"Ostwald No. 1 gravity shear rate drops from {o1_tr['gd_w_s'].iloc[0]:.0f} s^-1 (benzene) "
    f"to {o1_tr['gd_w_s'].iloc[-1]:.1f} s^-1 (1.19%): {rate_ratio_o1:.1f}x reduction"
)
assert rate_ratio_o1 > 45.0
"""
    ),
    code(
        r"""
# Exercises 2 & 3: Spatial vs regularisation error decoupling AND Bingham-number plug curve r_p/R(Bn)
from matplotlib.ticker import NullFormatter, ScalarFormatter

dp_ref, ty_ref, khb_ref, m_ref, r_ref, l_ref = 3200.0, 2.2, 0.85, 0.72, 5.0e-4, 0.12
q_ex_ref = float(hb1926.herschel_bulkley_capillary_flow(dp_ref, ty_ref, khb_ref, m_ref, r_ref, l_ref))

n_grid_list = [32, 64, 128, 256, 512]
err_q_tight, err_q_mod = [], []
for nc in n_grid_list:
    s_tight = hb1926.papanastasiou_capillary_profile(
        dp_ref, ty_ref, khb_ref, m_ref, r_ref, l_ref, n_cells=nc, reg_rate=1.0e-5
    )
    s_mod = hb1926.papanastasiou_capillary_profile(
        dp_ref, ty_ref, khb_ref, m_ref, r_ref, l_ref, n_cells=nc, reg_rate=0.2
    )
    err_q_tight.append(abs(s_tight["q"] - q_ex_ref) / q_ex_ref)
    err_q_mod.append(abs(s_mod["q"] - q_ex_ref) / q_ex_ref)

p_spatial = float(np.log(err_q_tight[0] / err_q_tight[-1]) / np.log(512.0 / 32.0))
print(
    f"Fixed-mesh FVM flux convergence order at gd_0 = 1e-5: p = {p_spatial:.2f} "
    f"(err drops {err_q_tight[0]:.2e} -> {err_q_tight[-1]:.2e}; plateaus at {err_q_mod[-1]:.2e} when gd_0 = 0.2)"
)
assert p_spatial > 1.85
assert err_q_tight[-1] < 0.05 * err_q_mod[-1]

# Exercise 3: Plug radius r_p / R vs Bingham number Bn across m in {0.5, 0.75, 1.0}
dp_yield_ref = 2.0 * l_ref * ty_ref / r_ref
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.4, 3.7))

ax1.plot(n_grid_list, err_q_tight, "o-", color=COLORS["cobalt"], mfc="white", lw=1.5, label=r"Tight reg. ($\dot\gamma_0 = 10^{-5}\ \mathrm{s^{-1}}$)")
ax1.plot(n_grid_list, err_q_mod, "s--", color=COLORS["carmine"], lw=1.5, label=r"Coarse reg. ($\dot\gamma_0 = 0.2\ \mathrm{s^{-1}}$ plateau)")
ref_h2 = err_q_tight[0] * ((32.0 / np.asarray(n_grid_list, dtype=float)) ** 2)
ax1.plot(n_grid_list, ref_h2, ":", color=INK2, lw=1.1, label=r"Reference $O(N^{-2})$ slope")
ax1.set_xscale("log")
ax1.set_yscale("log")
ax1.set_xticks(n_grid_list)
ax1.xaxis.set_major_formatter(ScalarFormatter())
ax1.xaxis.set_minor_formatter(NullFormatter())
ax1.set_xlabel("Radial Finite-Volume cells $N$")
ax1.set_ylabel(r"Relative flux error $|q_{\mathrm{FVM}} - q_{\mathrm{exact}}| / q_{\mathrm{exact}}$")
ax1.set_title("(a) Spatial $O(h^2)$ vs regularisation plateau")
ax1.legend(loc="lower left", fontsize=7.4)

for m_val, col_m in ((0.50, COLORS["plum"]), (0.75, COLORS["cobalt"]), (1.00, COLORS["carmine"])):
    xi_sweep = np.linspace(0.03, 0.90, 60)
    dp_sweep = dp_yield_ref / xi_sweep
    q_sweep = np.asarray(
        hb1926.herschel_bulkley_capillary_flow(dp_sweep, ty_ref, khb_ref, m_val, r_ref, l_ref), dtype=float
    )
    u_bar = q_sweep / (np.pi * (r_ref ** 2))
    bn_sweep = np.asarray(hb1926.bingham_number(ty_ref, khb_ref, m_val, u_bar, r_ref), dtype=float)
    ax2.plot(bn_sweep, xi_sweep, color=col_m, lw=1.6, label=f"Exact HB ($m = {m_val:.2f}$)")

    # Overlay 4 FVM PDE checkpoints along each m curve
    for dp_chk, xi_chk in zip(dp_sweep[[5, 20, 38, 52]], xi_sweep[[5, 20, 38, 52]]):
        fvm_c = hb1926.papanastasiou_capillary_profile(
            float(dp_chk), ty_ref, khb_ref, m_val, r_ref, l_ref, n_cells=256, reg_rate=1.0e-4
        )
        q_ex_c = float(hb1926.herschel_bulkley_capillary_flow(float(dp_chk), ty_ref, khb_ref, m_val, r_ref, l_ref))
        assert abs(fvm_c["q"] - q_ex_c) / q_ex_c < 2.0e-3
        bn_chk = float(hb1926.bingham_number(ty_ref, khb_ref, m_val, fvm_c["q"] / (np.pi * r_ref ** 2), r_ref))
        ax2.plot([bn_chk], [xi_chk], "o", color=col_m, mfc="white", ms=4.6)

ax2.plot([], [], "o", color=INK2, mfc="white", ms=4.6, label="Fixed-mesh FVM PDE")
ax2.set_xscale("log")
ax2.set_xlim(0.04, 30.0)
ax2.set_ylim(0.0, 0.96)
ax2.set_xlabel(r"Bingham number $Bn = \tau_y / [K_{\mathrm{HB}}(\bar{U}/R)^m]$")
ax2.set_ylabel(r"Dimensionless plug radius $r_p / R = \tau_y / \tau_w$")
ax2.set_title("(b) Plug core growth vs Bingham number $Bn$")
ax2.legend(loc="lower right", fontsize=7.4)

fig.tight_layout()
plt.show()
"""
    ),
]
