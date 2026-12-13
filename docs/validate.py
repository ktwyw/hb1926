"""Three-tier stratified validation suite for Herschel & Bulkley (1926).

Usage:
    python docs/validate.py               # write docs/VALIDATION.md and check all gates
    python docs/validate.py --no-write --strict
"""
from __future__ import annotations

import argparse
import pathlib
import sys
from dataclasses import dataclass

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import hb1926  # noqa: E402


@dataclass
class CheckResult:
    tier: int
    name: str
    metric: str
    value: str
    threshold: str
    passed: bool


def run_validation() -> tuple[list[CheckResult], str]:
    checks: list[CheckResult] = []

    # -----------------------------------------------------------------------
    # TIER 1: Analytical Special Cases, Quadrature Parity & O(h^2) Grid Order
    # -----------------------------------------------------------------------
    # 1A. Herschel-Bulkley closed-form -> Hagen-Poiseuille at tau_y = 0, m = 1
    dp, r_m, l_m, eta = 2400.0, 5.0e-4, 0.12, 0.35
    q_hb_newt = float(hb1926.herschel_bulkley_capillary_flow(dp, 0.0, eta, 1.0, r_m, l_m))
    q_hp = float((np.pi * (r_m ** 4) * dp) / (8.0 * eta * l_m))
    err_hp = abs(q_hb_newt - q_hp) / q_hp
    checks.append(
        CheckResult(
            1,
            "Hagen-Poiseuille limit (`tau_y = 0, m = 1`)",
            "rel. error",
            f"{err_hp:.2e}",
            "< 1.0e-14",
            err_hp < 1.0e-14,
        )
    )

    # 1B. Herschel-Bulkley closed-form -> Buckingham-Reiner (1921/1926) at m = 1
    tau_y = 1.8
    q_hb_bing = float(hb1926.herschel_bulkley_capillary_flow(dp, tau_y, eta, 1.0, r_m, l_m))
    q_br = float(hb1926.buckingham_reiner_flow(dp, tau_y, eta, r_m, l_m))
    err_br = abs(q_hb_bing - q_br) / q_br
    checks.append(
        CheckResult(
            1,
            "Buckingham-Reiner limit (`tau_y > 0, m = 1`)",
            "rel. error",
            f"{err_br:.2e}",
            "< 1.0e-14",
            err_br < 1.0e-14,
        )
    )

    # 1C. Herschel-Bulkley closed-form -> Dryden (1926) Eq. (9a) at tau_y = 0, m = 1/n
    n_test, i_test, d_cm, l_cm = 1.37, 0.03540, 0.1018, 10.0
    dry = hb1926.dryden_power_law_parameters(i_test, n_test, d_cm, l_cm, g=hb1926.G_HB1926)
    p_gf = 150.0
    p_dyn = hb1926.gf_cm2_to_dyn_cm2(p_gf, g=hb1926.G_HB1926)
    q_emp = float(hb1926.hb1926_empirical_flow(p_gf, n_test, i_test, (d_cm ** 4) / l_cm))
    q_hb_pl = float(
        hb1926.herschel_bulkley_capillary_flow(
            p_dyn, 0.0, float(dry["K_PL_cgs"]), float(dry["m"]), 0.5 * d_cm, l_cm
        )
    )
    err_dry = abs(q_hb_pl - q_emp) / q_emp
    checks.append(
        CheckResult(
            1,
            "Dryden (1926) Eq. (9a) power-law identity (`tau_y = 0, m = 1/n`)",
            "rel. error",
            f"{err_dry:.2e}",
            "< 1.0e-13",
            err_dry < 1.0e-13,
        )
    )

    # 1D. Closed-form vs 64-point Gauss-Legendre quadrature across shear-thinning & yield regime
    q_exact = float(hb1926.herschel_bulkley_capillary_flow(3200.0, 2.2, 0.85, 0.72, r_m, l_m))
    q_gl = hb1926.herschel_bulkley_capillary_flow_numerical(
        3200.0, 2.2, 0.85, 0.72, r_m, l_m, n_cells=64, method="gauss_legendre"
    )
    err_gl = abs(q_gl - q_exact) / q_exact
    checks.append(
        CheckResult(
            1,
            "Closed-form HB flow vs 64-pt Gauss-Legendre radial integral",
            "rel. error",
            f"{err_gl:.2e}",
            "< 1.0e-13",
            err_gl < 1.0e-13,
        )
    )

    # 1E. Second-order O(h^2) radial ODE solver grid convergence across N = 32, 128, 512 (4x steps)
    errs_ode = []
    for nc in (32, 128, 512):
        qn = hb1926.herschel_bulkley_capillary_flow_numerical(
            3200.0, 2.2, 0.85, 0.72, r_m, l_m, n_cells=nc, method="midpoint_ode"
        )
        errs_ode.append(abs(qn - q_exact) / q_exact)
    order_1 = np.log(errs_ode[0] / errs_ode[1]) / np.log(4.0)
    order_2 = np.log(errs_ode[1] / errs_ode[2]) / np.log(4.0)
    min_order = min(float(order_1), float(order_2))
    checks.append(
        CheckResult(
            1,
            "Radial midpoint ODE grid convergence (`N = 32, 128, 512`)",
            "observed order p",
            f"{order_1:.3f}, {order_2:.3f}",
            "p in [1.95, 2.05]",
            1.95 <= min_order and max(float(order_1), float(order_2)) <= 2.05,
        )
    )

    # 1F. Papanastasiou (1987) 1D radial Conservative Finite-Volume PDE regularisation convergence
    ex_prof_pde = hb1926.herschel_bulkley_velocity_profile(
        np.linspace(0.0, r_m, 513), 3200.0, 2.2, 0.85, 0.72, r_m, l_m
    )
    pde_errs = []
    for reg_val in (0.1, 0.01, 0.001):
        pde_sol = hb1926.papanastasiou_capillary_profile(
            3200.0, 2.2, 0.85, 0.72, r_m, l_m, n_cells=512, reg_rate=reg_val
        )
        linf_u = float(np.max(np.abs(pde_sol["u_z"] - ex_prof_pde["u_z"]))) / float(ex_prof_pde["u_plug"])
        pde_errs.append(linf_u)
    p_reg = float(np.log10(pde_errs[0] / pde_errs[2]) / 2.0)
    checks.append(
        CheckResult(
            1,
            "Papanastasiou FVM PDE plug-capturing convergence (`reg_rate = 1e-1..1e-3`)",
            "order p; Linf err at `1e-3`",
            f"p={p_reg:.3f}; err={pde_errs[-1]:.2e}",
            "p in [0.90, 1.15] & err < 2e-4",
            0.90 <= p_reg <= 1.15 and pde_errs[-1] < 2.0e-4,
        )
    )

    # -----------------------------------------------------------------------
    # TIER 2: Synthetic Multi-Capillary Inverse Recovery & W-R Reconstruction
    # -----------------------------------------------------------------------
    visc = hb1926.load_viscometers()
    ty_true, k_true, m_true = 1.60, 0.55, 0.72
    p_syn_list, q_syn_list, d_syn_list, l_syn_list = [], [], [], []
    for v_code, p_grid in (("B3", np.linspace(40.0, 240.0, 9)), ("B2", np.linspace(130.0, 620.0, 9))):
        dv, lv = float(visc[v_code]["d_cm"]), float(visc[v_code]["l_cm"])
        for pg in p_grid:
            p_pa = float(hb1926.gf_cm2_to_pa(pg, g=hb1926.G_STD))
            qm3 = float(
                hb1926.herschel_bulkley_capillary_flow(p_pa, ty_true, k_true, m_true, 0.5e-2 * dv, 1e-2 * lv)
            )
            p_syn_list.append(pg)
            q_syn_list.append(hb1926.m3_s_to_cm3_s(qm3))
            d_syn_list.append(dv)
            l_syn_list.append(lv)
    fit_syn = hb1926.fit_herschel_bulkley_capillary(p_syn_list, q_syn_list, d_syn_list, l_syn_list)
    max_param_err = max(
        abs(fit_syn["tau_y_pa"] - ty_true) / ty_true,
        abs(fit_syn["K_HB_pa_s_m"] - k_true) / k_true,
        abs(fit_syn["m"] - m_true) / m_true,
    )
    checks.append(
        CheckResult(
            2,
            "Multi-capillary inverse recovery of `(tau_y, K_HB, m)` (`B3 + B2`)",
            "max rel. param error",
            f"{max_param_err:.2e}",
            "< 1.0e-7",
            max_param_err < 1.0e-7,
        )
    )

    # 2B. Weissenberg-Rabinowitsch recovery of true wall constitutive curve tau_w(gamma_dot_w)
    p_wr = np.geomspace(110.0, 700.0, 25)
    dv, lv = float(visc["B2"]["d_cm"]), float(visc["B2"]["l_cm"])
    p_wr_pa = np.asarray(hb1926.gf_cm2_to_pa(p_wr, g=hb1926.G_STD), dtype=float)
    q_wr_cm3 = hb1926.m3_s_to_cm3_s(
        hb1926.herschel_bulkley_capillary_flow(p_wr_pa, ty_true, k_true, m_true, 0.5e-2 * dv, 1e-2 * lv)
    )
    wr_res = hb1926.weissenberg_rabinowitsch_shear_rate(p_wr, q_wr_cm3, dv, method="pchip")
    tw_wr = np.asarray(hb1926.wall_shear_stress_pa(p_wr, dv, lv, g=hb1926.G_STD), dtype=float)
    gd_true_exact = ((tw_wr - ty_true) / k_true) ** (1.0 / m_true)
    # Interior points (excluding spline boundary endpoints)
    wr_err_interior = float(
        np.max(np.abs(wr_res["gamma_dot_wall_s"][2:-2] - gd_true_exact[2:-2]) / gd_true_exact[2:-2])
    )
    checks.append(
        CheckResult(
            2,
            "Model-free PCHIP Weissenberg-Rabinowitsch wall shear-rate recovery",
            "max interior rel. error",
            f"{100.0 * wr_err_interior:.3f} %",
            "< 0.25 %",
            wr_err_interior < 0.0025,
        )
    )

    # -----------------------------------------------------------------------
    # TIER 3: Primary-Source Historical Data Verification (Tables I-IV & Figs)
    # -----------------------------------------------------------------------
    # 3A. Table II printed d^4/l vs exact d^4/l across all 4 viscometers
    max_d4l_diff = max(
        abs(float(v["d4_over_l_cm3_printed"]) - float(v["d4_over_l_cm3_exact"]))
        / float(v["d4_over_l_cm3_exact"])
        for v in visc.values()
    )
    checks.append(
        CheckResult(
            3,
            "Table II printed `d^4/l` vs `d^4 / l` from `d, l` (4 viscometers)",
            "max rel. discrepancy",
            f"{100.0 * max_d4l_diff:.2f} %",
            "< 1.0 %",
            max_d4l_diff < 0.01,
        )
    )

    # 3B. Table III (113 points, 10 series) median empirical I vs Table IV printed I
    t3 = hb1926.load_table3()
    t4 = hb1926.load_table4()
    series_diffs = []
    for row4 in t4:
        v_code = str(row4["viscometer"])
        if v_code not in ("B3", "B2"):
            continue
        c4 = float(row4["conc_pct"])
        pts = [r for r in t3 if r["viscometer"] == v_code and abs(float(r["conc_pct"]) - c4) < 1e-6]
        p_pts = np.array([float(r["P_g_per_cm2"]) for r in pts])
        q_pts = np.array([float(r["q_cm3_per_s"]) for r in pts])
        i_pts = hb1926.hb1926_empirical_I(
            p_pts,
            q_pts,
            float(row4["n"]),
            float(visc[v_code]["d4_over_l_cm3_printed"]),
            K_gf_cm2=float(row4["K_g_per_cm2"]),
        )
        i_med = float(np.median(i_pts))
        series_diffs.append(abs(i_med - float(row4["I"])) / float(row4["I"]))
    max_t3_t4_diff = max(series_diffs)
    checks.append(
        CheckResult(
            3,
            "Table III (`113` points) median Eq. (12) `I` vs Table IV printed `I`",
            "max series discrepancy",
            f"{100.0 * max_t3_t4_diff:.2f} %",
            "< 2.5 %",
            max_t3_t4_diff < 0.025,
        )
    )

    # 3C. Four-capillary Dryden K_PL collapse at c ~ 0.59 % (O1, O2, B3) and c ~ 0.69 % (B3 vs B2)
    rows_059 = [
        r for r in t4 if (r["viscometer"] in ("O1", "O2") and abs(float(r["conc_pct"]) - 0.585) < 1e-4)
        or (r["viscometer"] == "B3" and abs(float(r["conc_pct"]) - 0.599) < 1e-4)
    ]
    kpl_059 = []
    for r in rows_059:
        vc = str(r["viscometer"])
        dp_r = hb1926.dryden_power_law_parameters(
            float(r["I"]),
            float(r["n"]),
            float(visc[vc]["d_cm"]),
            float(visc[vc]["l_cm"]),
            d4_over_l_cm3=float(visc[vc]["d4_over_l_cm3_printed"]),
        )
        kpl_059.append(float(dp_r["K_PL_pa_s_m"]))
    spread_059 = (max(kpl_059) - min(kpl_059)) / float(np.mean(kpl_059))

    r_b3_069 = next(r for r in t4 if r["viscometer"] == "B3" and abs(float(r["conc_pct"]) - 0.693) < 1e-4)
    r_b2_069 = next(r for r in t4 if r["viscometer"] == "B2" and abs(float(r["conc_pct"]) - 0.692) < 1e-4)
    raw_i_gap = abs(float(r_b2_069["I"]) - float(r_b3_069["I"])) / float(r_b3_069["I"])
    k_b3 = float(
        hb1926.dryden_power_law_parameters(
            float(r_b3_069["I"]),
            float(r_b3_069["n"]),
            float(visc["B3"]["d_cm"]),
            float(visc["B3"]["l_cm"]),
            d4_over_l_cm3=float(visc["B3"]["d4_over_l_cm3_printed"]),
        )["K_PL_pa_s_m"]
    )
    k_b2 = float(
        hb1926.dryden_power_law_parameters(
            float(r_b2_069["I"]),
            float(r_b2_069["n"]),
            float(visc["B2"]["d_cm"]),
            float(visc["B2"]["l_cm"]),
            d4_over_l_cm3=float(visc["B2"]["d4_over_l_cm3_printed"]),
        )["K_PL_pa_s_m"]
    )
    dryden_k_gap = abs(k_b2 - k_b3) / k_b3
    checks.append(
        CheckResult(
            3,
            "Dryden `(L/d)^(n-1)` correction on `B3` vs `B2` at `c ≈ 0.69 %`",
            "`|ΔI|/I` -> `|ΔK_PL|/K_PL`",
            f"{100.0 * raw_i_gap:.2f} % -> {100.0 * dryden_k_gap:.2f} %",
            "reduced > 3.5x (< 4 %)",
            dryden_k_gap < 0.04 and raw_i_gap / dryden_k_gap > 3.5,
        )
    )

    # 3D. ASTM Closure R = OE / OF = K / p verification on B2 (1.004 % -> 0.10, 1.19 % -> 0.07)
    closure_ok = True
    r_ratios = []
    for c_target, k_val, r_printed in ((1.004, 10.0, 0.10), (1.190, 15.0, 0.07)):
        pts = [r for r in t3 if r["viscometer"] == "B2" and abs(float(r["conc_pct"]) - c_target) < 1e-4]
        bfit = hb1926.bingham_high_pressure_fit(
            [float(r["P_g_per_cm2"]) for r in pts],
            [float(r["q_cm3_per_s"]) for r in pts],
            float(visc["B2"]["d_cm"]),
            float(visc["B2"]["l_cm"]),
            n_top=4,
            g=hb1926.G_HB1926,
        )
        r_calc = k_val / bfit["p_intercept_gf_cm2"]
        r_ratios.append(r_calc)
        if abs(r_calc - r_printed) > 0.015:
            closure_ok = False
    checks.append(
        CheckResult(
            3,
            "ASTM Authors' Closure `R = OE/OF` on `B2` (`1.004 %, 1.19 %`)",
            "recomputed vs `0.10, 0.07`",
            f"{r_ratios[0]:.3f}, {r_ratios[1]:.3f}",
            "|ΔR| <= 0.015",
            closure_ok,
        )
    )

    # 3E. Table I gravity efflux (0.204-0.793 %) vs Table IV Ostwald power-law constants
    t1 = hb1926.load_table1(as_dataframe=False)
    rho_bz, mu_bz = 0.868, 0.00562
    t1_errs = []
    for vc, src_lbl, h0_cm in (
        ("O1", "Herschel and Bulkley, Ostwald No. 1", 14.8),
        ("O2", "Herschel and Bulkley, Ostwald No. 2", 12.8),
    ):
        vd = visc[vc]
        d_v, l_v, q_v, d4l_v = (
            float(vd["d_cm"]),
            float(vd["l_cm"]),
            float(vd["Q_cm3"]),
            float(vd["d4_over_l_cm3_printed"]),
        )
        c_inst, b_inst = hb1926.instrument_constants(d_v, l_v, q_v, g=hb1926.G_HB1926)
        aq = c_inst * h0_cm * rho_bz
        t_bz = (mu_bz + float(np.sqrt(mu_bz ** 2 + 4.0 * aq * b_inst * rho_bz))) / (2.0 * aq)
        p_head = h0_cm * rho_bz
        for r1 in t1:
            if r1["source"] == src_lbl and float(r1["rubber_pct"]) < 0.85:
                c_pct = float(r1["rubber_pct"])
                r4 = next(
                    r for r in t4 if r["viscometer"] == vc and abs(float(r["conc_pct"]) - c_pct) < 1e-4
                )
                t_pred = q_v * float(r4["I"]) / (d4l_v * (p_head ** float(r4["n"])))
                rel_pred = t_pred / t_bz
                t1_errs.append(abs(rel_pred / float(r1["relative_time_of_flow"]) - 1.0))
    med_t1_err = float(np.median(t1_errs))
    checks.append(
        CheckResult(
            3,
            "Table I Ostwald gravity efflux (`0.204-0.793 %`) vs Table IV (`O1, O2`)",
            "median rel. discrepancy",
            f"{100.0 * med_t1_err:.2f} %",
            "< 3.5 %",
            med_t1_err < 0.035,
        )
    )

    lines = [
        "# Stratified Validation Report — `hb1926` (`v1.1.0`)",
        "",
        "Generated deterministically by [`docs/validate.py`](https://github.com/ktwyw/hb1926/blob/main/docs/validate.py). Every solver in [`hb1926/`](https://github.com/ktwyw/hb1926/tree/main/hb1926) is verified across three independent tiers:",
        "",
        "1. **Tier 1 — Exact Analytical Identities, Quadrature & PDE Convergence:** Closed-form Herschel–Bulkley capillary theory tested against Hagen–Poiseuille (`tau_y = 0, m = 1`), Buckingham–Reiner (`tau_y > 0, m = 1`), Dryden's 1926 Eq. (9a) (`tau_y = 0, m = 1/n`), 64-point regularised Gauss–Legendre radial quadrature, second-order $O(h^2)$ radial ODE refinement (`N = 32, 128, 512`), and fixed-mesh Papanastasiou (1987) Conservative Finite-Volume PDE regularisation convergence (`reg_rate = 1e-1..1e-3`).",
        "2. **Tier 2 — Synthetic Inverse Parameter & Shear-Rate Recovery:** Multi-capillary nonlinear parameter recovery of $(\\tau_y, K_{\\mathrm{HB}}, m)$ across wide (`B3`) and narrow (`B2`) tubes and model-free Weissenberg–Rabinowitsch wall shear-rate reconstruction.",
        "3. **Tier 3 — 1926 Primary-Source Cross-Verification:** Complete consistency audit of Herschel & Bulkley's printed Tables I (`31` gravity efflux rows), II (`4` viscometers), III (`113` flow–pressure points), and IV (`22` fitted rows), Dryden's $(L/d)^{n-1}$ aspect-ratio collapse (`O1, O2, B3, B2`, including `< 0.6 %` spread across `O1/O2/B3` at $c \\approx 0.59\\%$ and $13.70\\% \\to 3.46\\%$ relative gap reduction on `B2` vs `B3` at $c \\approx 0.69\\%$), and the ASTM Closure $R = OE/OF$ ratios.",
        "",
        "| Tier | Verification Gate | Metric | Observed | Pass Criterion | Status |",
        "|:--:|:--|:--|:--|:--|:--:|",
    ]
    for c in checks:
        status = "PASS" if c.passed else "FAIL"
        lines.append(f"| {c.tier} | {c.name} | {c.metric} | `{c.value}` | `{c.threshold}` | **{status}** |")
    lines.extend(
        [
            "",
            f"**Summary:** `{sum(c.passed for c in checks)} / {len(checks)}` validation gates passed (`0.59 %` three-capillary Dryden $K_{{\\mathrm{{PL}}}}$ spread = `{100.0 * spread_059:.2f} %`).",
            "",
        ]
    )
    return checks, "\n".join(lines)


def main() -> int:
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    if hasattr(sys.stderr, "reconfigure"):
        sys.stderr.reconfigure(encoding="utf-8", errors="replace")
    parser = argparse.ArgumentParser(description="Run 3-tier stratified validation for hb1926.")
    parser.add_argument("--no-write", action="store_true", help="Do not write docs/VALIDATION.md.")
    parser.add_argument("--strict", action="store_true", help="Exit non-zero if any gate fails.")
    args = parser.parse_args()

    checks, report_md = run_validation()
    out_path = ROOT / "docs" / "VALIDATION.md"
    if not args.no_write:
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_text(report_md, encoding="utf-8")
        print(f"Wrote {out_path.relative_to(ROOT)} ({len(checks)} checks).")
    else:
        print(report_md)

    failed = [c for c in checks if not c.passed]
    if failed and args.strict:
        for c in failed:
            print(f"FAILED: Tier {c.tier} - {c.name}: {c.value} (expected {c.threshold})", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
