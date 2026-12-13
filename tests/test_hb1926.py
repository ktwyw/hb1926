"""Atomic unit, physics, primary-source, and metadata test suite for hb1926."""
from __future__ import annotations

import pathlib
import subprocess
import sys

import numpy as np
import pytest

import hb1926

ROOT = pathlib.Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))


# ---------------------------------------------------------------------------
# 1. Packaging & Lazy Matplotlib Isolation
# ---------------------------------------------------------------------------

def test_lazy_plotting_does_not_import_matplotlib_on_core_import():
    code = (
        "import sys, hb1926; "
        "assert 'matplotlib' not in sys.modules, 'matplotlib imported eagerly'; "
        "assert len(hb1926.load_table3()) == 113; "
        "q = hb1926.herschel_bulkley_capillary_flow(2000.0, 1.5, 0.5, 0.75, 5e-4, 0.1); "
        "assert q > 0.0 and 'matplotlib' not in sys.modules"
    )
    res = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, check=True)
    assert res.returncode == 0


def test_repo_and_packaged_csv_files_are_byte_identical():
    for key, fname in hb1926.CSV_FILES.items():
        repo_file = ROOT / "data" / fname
        pkg_file = ROOT / "hb1926" / "_data" / fname
        assert repo_file.is_file(), f"Missing repo CSV {fname}"
        assert pkg_file.is_file(), f"Missing packaged CSV {fname}"
        assert repo_file.read_bytes() == pkg_file.read_bytes(), f"Out-of-sync CSV for {key}: {fname}"


# ---------------------------------------------------------------------------
# 2. Units & Gravity Conventions (C1 & C5 Regression Guards)
# ---------------------------------------------------------------------------

def test_bidirectional_unit_conversions_and_gravity_conventions():
    # C1 guard: 1 gf/cm^2 = 98.0665 Pa at standard gravity (1 Pa = 1 / 98.0665 gf/cm^2)
    assert hb1926.gf_cm2_to_pa(1.0, g=hb1926.G_STD) == pytest.approx(98.0665, rel=1e-15)
    assert hb1926.pa_to_gf_cm2(98.0665, g=hb1926.G_STD) == pytest.approx(1.0, rel=1e-15)
    assert hb1926.pa_to_gf_cm2(1.0, g=hb1926.G_STD) == pytest.approx(1.0 / 98.0665, rel=1e-15)

    # C5 guard: Herschel & Bulkley's stated g = 981 cm/s^2 gives 1 gf/cm^2 = 981 dyn/cm^2 = 98.1 Pa
    assert hb1926.gf_cm2_to_dyn_cm2(1.0, g=hb1926.G_HB1926) == pytest.approx(981.0, rel=1e-15)
    assert hb1926.gf_cm2_to_pa(1.0, g=hb1926.G_HB1926) == pytest.approx(98.1, rel=1e-15)
    assert hb1926.dyn_cm2_to_gf_cm2(981.0, g=hb1926.G_HB1926) == pytest.approx(1.0, rel=1e-15)

    # Stress, viscosity, mobility, and flow-rate round trips
    assert hb1926.dyn_cm2_to_pa(10.0) == pytest.approx(1.0, rel=1e-15)
    assert hb1926.pa_to_dyn_cm2(1.0) == pytest.approx(10.0, rel=1e-15)
    assert hb1926.poise_to_pa_s(10.0) == pytest.approx(1.0, rel=1e-15)
    assert hb1926.pa_s_to_poise(1.0) == pytest.approx(10.0, rel=1e-15)
    assert hb1926.mobility_cgs_to_si(1.0) == pytest.approx(10.0, rel=1e-15)
    assert hb1926.mobility_si_to_cgs(10.0) == pytest.approx(1.0, rel=1e-15)
    assert hb1926.cm3_s_to_m3_s(1.0) == pytest.approx(1.0e-6, rel=1e-15)
    assert hb1926.m3_s_to_cm3_s(1.0e-6) == pytest.approx(1.0, rel=1e-15)


# ---------------------------------------------------------------------------
# 3. Capillary Rheology Physics: Parity, Zero-Yield, Sub-Yield & Scale Invariance
# ---------------------------------------------------------------------------

def test_herschel_bulkley_signed_parity_and_subyield_arrest():
    r_m, l_m = 4.0e-4, 0.14
    tau_y, k_hb, m = 2.5, 0.6, 0.70
    dp_yield = 2.0 * l_m * tau_y / r_m  # exact yield pressure

    # Sub-yield and exact-yield arrest (including negative pressures)
    for frac in (-1.0, -0.6, 0.0, 0.5, 1.0):
        assert hb1926.herschel_bulkley_capillary_flow(frac * dp_yield, tau_y, k_hb, m, r_m, l_m) == 0.0
        assert hb1926.buckingham_reiner_flow(frac * dp_yield, tau_y, k_hb, r_m, l_m) == 0.0

    # Odd parity q(-dp) = -q(dp) above yield
    dp_arr = np.array([1.2 * dp_yield, 2.0 * dp_yield, 5.0 * dp_yield])
    q_pos = hb1926.herschel_bulkley_capillary_flow(dp_arr, tau_y, k_hb, m, r_m, l_m)
    q_neg = hb1926.herschel_bulkley_capillary_flow(-dp_arr, tau_y, k_hb, m, r_m, l_m)
    np.testing.assert_allclose(q_neg, -q_pos, rtol=1e-15, atol=0.0)


def test_coherent_unit_scale_invariance_cgs_vs_si():
    # Compute identical physical state in SI (Pa, Pa*s^m, m -> m^3/s) and CGS (dyn/cm^2, dyn*s^m/cm^2, cm -> cm^3/s)
    dp_pa, tau_y_pa, k_si, m = 4500.0, 1.8, 0.75, 0.68
    r_m, l_m = 5.09e-4, 0.10
    q_si = hb1926.herschel_bulkley_capillary_flow(dp_pa, tau_y_pa, k_si, m, r_m, l_m)

    dp_cgs = hb1926.pa_to_dyn_cm2(dp_pa)
    tau_y_cgs = hb1926.pa_to_dyn_cm2(tau_y_pa)
    k_cgs = hb1926.pa_to_dyn_cm2(k_si)  # time unit is seconds in both SI and CGS
    r_cm, l_cm = r_m * 100.0, l_m * 100.0
    q_cgs = hb1926.herschel_bulkley_capillary_flow(dp_cgs, tau_y_cgs, k_cgs, m, r_cm, l_cm)

    assert hb1926.cm3_s_to_m3_s(q_cgs) == pytest.approx(q_si, rel=1e-14)


def test_pressure_inversion_extreme_scale_invariance_c2():
    # C2 guard: herschel_bulkley_pressure_for_flow must remain scale-invariant across 27 decades
    for scale in (1.0e-12, 1.0e-6, 1.0, 1.0e6, 1.0e12):
        dp = 3200.0 * scale
        ty = 2.2 * scale
        khb = 0.85 * scale
        m = 0.72
        r_val, l_val = 5.0e-4, 0.12
        q_val = hb1926.herschel_bulkley_capillary_flow(dp, ty, khb, m, r_val, l_val)
        dp_rec = hb1926.herschel_bulkley_pressure_for_flow(q_val, ty, khb, m, r_val, l_val)
        assert dp_rec == pytest.approx(dp, rel=1e-12)
        dp_neg = hb1926.herschel_bulkley_pressure_for_flow(-q_val, ty, khb, m, r_val, l_val)
        assert dp_neg == pytest.approx(-dp, rel=1e-12)


def test_papanastasiou_fvm_pde_convergence_and_bingham_number():
    dp, ty, khb, m, r_m, l_m = 3200.0, 2.2, 0.85, 0.72, 5.0e-4, 0.12
    q_ex = float(hb1926.herschel_bulkley_capillary_flow(dp, ty, khb, m, r_m, l_m))
    fvm = hb1926.papanastasiou_capillary_profile(dp, ty, khb, m, r_m, l_m, n_cells=256, reg_rate=1.0e-4)
    ex_prof = hb1926.herschel_bulkley_velocity_profile(fvm["r"], dp, ty, khb, m, r_m, l_m)

    assert fvm["residual_inf"] < 1.0e-10
    assert fvm["n_iter"] > 0
    assert fvm["q"] == pytest.approx(q_ex, rel=3.0e-4)
    np.testing.assert_allclose(fvm["u_z"], ex_prof["u_z"], rtol=0.0, atol=3.0e-4 * ex_prof["u_plug"])

    u_bar = q_ex / (np.pi * (r_m ** 2))
    bn = float(hb1926.bingham_number(ty, khb, m, u_bar, r_m))
    assert bn == pytest.approx(ty / (khb * ((u_bar / r_m) ** m)), rel=1e-14)

    with pytest.raises(ValueError):
        hb1926.herschel_bulkley_capillary_flow(dp, -0.1, khb, m, r_m, l_m)
    with pytest.raises(ValueError):
        hb1926.papanastasiou_capillary_profile(dp, ty, khb, m, r_m, l_m, n_cells=1)


def test_notebooks_commonmark_math_and_pedagogy_checks():
    from tools.check_notebooks import audit_notebook

    nbs = sorted((ROOT / "notebooks").glob("*.ipynb")) + sorted((ROOT / "solutions").glob("*.ipynb"))
    assert len(nbs) == 12
    for nb in nbs:
        errs = audit_notebook(nb)
        assert not errs, f"{nb.name} failed checks: {errs}"


def test_velocity_profile_plug_core_and_flux_integral_consistency():
    dp, tau_y, k_hb, m, r_m, l_m = 3600.0, 2.0, 0.80, 0.74, 5.0e-4, 0.12
    r_grid = np.linspace(0.0, r_m, 4001)
    prof = hb1926.herschel_bulkley_velocity_profile(r_grid, dp, tau_y, k_hb, m, r_m, l_m)

    # Inside the plug core r <= r_plug, velocity is uniform and equal to u_plug; at wall r = R, u_z = 0
    plug_mask = r_grid <= prof["r_plug"]
    np.testing.assert_allclose(prof["u_z"][plug_mask], prof["u_plug"], rtol=1e-15, atol=1e-15)
    assert prof["u_z"][-1] == pytest.approx(0.0, abs=1e-15)

    # Integrating 2 * pi * r * u_z(r) dr matches closed-form flow rate
    q_trap = float(2.0 * np.pi * np.trapezoid(prof["u_z"] * r_grid, r_grid))
    q_exact = float(hb1926.herschel_bulkley_capillary_flow(dp, tau_y, k_hb, m, r_m, l_m))
    assert q_trap == pytest.approx(q_exact, rel=1e-6)

    # Pressure inversion round-trip
    dp_inv = hb1926.herschel_bulkley_pressure_for_flow(q_exact, tau_y, k_hb, m, r_m, l_m)
    assert dp_inv == pytest.approx(dp, rel=1e-12)


def test_buckingham_reiner_asymptotic_three_quarters_ratio():
    # As xi = tau_y / tau_w -> 0, R = OE / OF -> 3/4 = 0.75; for all xi in [0, 1), R in [0.75, 1)
    xis = np.array([0.0, 0.05, 0.2, 0.5, 0.8])
    ratios = hb1926.buckingham_reiner_tangent_ratio(xis)
    assert ratios[0] == pytest.approx(0.75, rel=1e-15)
    assert np.all((ratios >= 0.75) & (ratios < 1.0))
    assert np.all(np.diff(ratios) > 0)


def test_weissenberg_rabinowitsch_shifted_power_law_fix_c3():
    # C3 guard: for B2 1.190 % (n = 1.42, K = 15 g/cm^2) at lowest pressure P = 124.4 g/cm^2,
    # d(ln q)/d(ln P) = n * P / (P - K) = 1.42 * 124.4 / 109.4 = 1.614698... (13.7 % larger than n = 1.42)
    visc = hb1926.load_viscometers()["B2"]
    p_low, q_low, n_val, k_val = 124.4, 0.021, 1.42, 15.0
    wr_exact = hb1926.weissenberg_rabinowitsch_shear_rate(
        p_low, q_low, float(visc["d_cm"]), n_1926=n_val, K_gf_cm2=k_val, method="analytical"
    )
    wr_naive = hb1926.weissenberg_rabinowitsch_shear_rate(
        p_low, q_low, float(visc["d_cm"]), n_1926=n_val, K_gf_cm2=k_val, method="constant_n"
    )
    expected_b = n_val * p_low / (p_low - k_val)
    assert wr_exact["d_ln_q_d_ln_P"] == pytest.approx(expected_b, rel=1e-14)
    assert wr_exact["gamma_dot_wall_s"] / wr_naive["gamma_dot_wall_s"] == pytest.approx(
        (3.0 + expected_b) / (3.0 + n_val), rel=1e-14
    )
    assert wr_exact["gamma_dot_wall_s"] > 1.04 * wr_naive["gamma_dot_wall_s"]


# ---------------------------------------------------------------------------
# 4. Three-Tier Validation Gate & Author/Multilingual Repository Integrity
# ---------------------------------------------------------------------------

def test_three_tier_stratified_validation_passes():
    from docs.validate import run_validation

    checks, _ = run_validation()
    assert all(c.passed for c in checks), [c for c in checks if not c.passed]


def test_kazakh_stiffness_terminology_and_tables_localisation():
    # C4 guard: stiffness in Kazakh glossary and German/ASTM headings is қатаңдық, not қаттылық
    glossary = (ROOT / "compare" / "glossary.md").read_text(encoding="utf-8")
    assert "| stiffness, $S$ | plastic viscosity | Steifigkeit | 刚度 | жёсткость | қатаңдық |" in glossary
    kk_kz = (ROOT / "papers" / "kk-from-german" / "index.md").read_text(encoding="utf-8")
    assert "Аққыштық шегіндегі ығысу кернеуі және қатаңдық" in kk_kz
    # Cyrillic см in Russian and Kazakh generated tables, 号 in Chinese Table IV
    assert "| $d$, см |" in (ROOT / "papers" / "_tables" / "ru" / "table2.md").read_text(encoding="utf-8")
    assert "| $d$, см |" in (ROOT / "papers" / "_tables" / "kk" / "table2.md").read_text(encoding="utf-8")
    assert "奥斯特瓦尔德黏度计 1 号，直径 =" in (ROOT / "papers" / "_tables" / "zh" / "table4.md").read_text(
        encoding="utf-8"
    )


def test_author_affiliation_and_email_compliance():
    # <RULE[user_global]> guard across metadata files
    pyproject_txt = (ROOT / "pyproject.toml").read_text(encoding="utf-8")
    assert "wangyanwei@gmail.com" in pyproject_txt
    assert "https://research.nu.edu.kz/en/persons/yanwei-wang/" in pyproject_txt
    assert "0000-0002-8488-9833" in pyproject_txt

    for rel in ("README.md", "myst.yml", "CITATION.cff", "front/about.md", "pyproject.toml"):
        p = ROOT / rel
        assert p.is_file(), f"Missing metadata file {rel}"
        txt = p.read_text(encoding="utf-8")
        assert "School of Engineering and Digital Sciences" not in txt, f"Forbidden former name in {rel}"
        assert "yanwei.wang@nu.edu.kz" not in txt, f"Old institutional email in {rel}"
        assert "wangyanwei@gmail.com" in txt, f"Missing required email in {rel}"
        assert "https://research.nu.edu.kz/en/persons/yanwei-wang/" in txt, f"Missing NU profile URL in {rel}"
        assert "0000-0002-8488-9833" in txt, f"Missing ORCID in {rel}"
