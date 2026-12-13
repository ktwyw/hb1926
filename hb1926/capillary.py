"""Capillary viscometry and constitutive rheology solvers for Herschel & Bulkley (1926).

Covers:
1. 1926 capillary Poiseuille + Hagenbach kinetic-energy equation (Eqs. 1-5).
2. Bingham's high-pressure graphical yield-shear-value and stiffness fit (Eqs. 6-7)
   and the exact Buckingham (1921) - Reiner (1926) Bingham capillary equation.
3. Herschel & Bulkley's 1926 empirical shifted power-law pipe equation (Eqs. 8, 10, 12)
   and H. L. Dryden's 1926 power-law capillary derivation (Eq. 9a).
4. Exact Weissenberg-Rabinowitsch-Mooney wall shear rate transformation (both
   analytical for ``q = k (P - K)^n`` with ``K >= 0`` and model-free monotone spline).
5. Exact closed-form Herschel-Bulkley constitutive capillary Poiseuille solver
   (``tau = tau_y + K_HB * gamma_dot^m``), radial velocity profile with unyielded
   plug core, independent radial grid/Gauss-Legendre numerical solver, and
   multi-capillary parameter estimator.
"""
from __future__ import annotations

from typing import Any

import numpy as np
from numpy.typing import ArrayLike
from scipy.interpolate import PchipInterpolator
from scipy.optimize import brentq, least_squares
from scipy.special import roots_legendre

from .units import (
    CM3_S_TO_M3_S,
    DYN_CM2_TO_PA,
    G_HB1926,
    G_STD,
    POISE_TO_PA_S,
    gf_cm2_to_dyn_cm2,
    gf_cm2_to_pa,
)


def _as_num(x: ArrayLike):
    arr = np.asarray(x, dtype=float)
    return float(arr) if arr.ndim == 0 else arr


# ---------------------------------------------------------------------------
# 1. 1926 Instrumental & Newtonian Poiseuille-Hagenbach equations (Eqs. 1-5)
# ---------------------------------------------------------------------------

def instrument_constants(
    d_cm: float,
    l_cm: float,
    Q_cm3: float,
    *,
    g: float = G_HB1926,
    m_ke: float = 1.12,
) -> tuple[float, float]:
    """Return instrumental constants ``(C, B)`` of Eqs. (4) and (5) in CGS units.

    Parameters
    ----------
    d_cm, l_cm : float
        Capillary effective diameter and length in cm.
    Q_cm3 : float
        Efflux bulb volume in cm^3.
    g : float, default G_HB1926 (981.0)
        Gravitational acceleration in cm/s^2.
    m_ke : float, default 1.12
        Kinetic-energy (Hagenbach) coefficient ``m`` in Eq. (1).
    """
    if d_cm <= 0 or l_cm <= 0 or Q_cm3 <= 0 or g <= 0:
        raise ValueError("Capillary dimensions, bulb volume, and gravity must be positive.")
    c_const = (np.pi * g * (d_cm ** 4)) / (128.0 * Q_cm3 * l_cm)
    b_const = (m_ke * Q_cm3) / (8.0 * np.pi * l_cm)
    return float(c_const), float(b_const)


def effective_pressure_gf_cm2(
    P_manometer_gf_cm2: ArrayLike,
    h0_cm: ArrayLike,
    rho_g_cm3: float,
    t_s: ArrayLike,
    *,
    C: float,
    B: float,
):
    """Kinetic-energy-corrected driving pressure ``P`` in gf/cm^2 (Eq. 3)."""
    pm = np.asarray(P_manometer_gf_cm2, dtype=float)
    h0 = np.asarray(h0_cm, dtype=float)
    t = np.asarray(t_s, dtype=float)
    if rho_g_cm3 <= 0 or np.any(t <= 0) or C <= 0:
        raise ValueError("Fluid density rho_g_cm3, flow time t_s, and constant C must be positive.")
    return _as_num(pm + h0 * rho_g_cm3 - (B * rho_g_cm3) / (C * (t ** 2)))


def apparent_viscosity_poise(
    P_gf_cm2: ArrayLike,
    q_cm3_s: ArrayLike,
    d_cm: float,
    l_cm: float,
    *,
    g: float = G_HB1926,
):
    """Apparent Newtonian viscosity ``mu`` in poise from Eq. (1)/(2) (after KE correction)."""
    p = np.asarray(P_gf_cm2, dtype=float)
    q = np.asarray(q_cm3_s, dtype=float)
    if d_cm <= 0 or l_cm <= 0 or g <= 0 or np.any(p <= 0) or np.any(q <= 0):
        raise ValueError("Capillary dimensions, gravity, pressure P_gf_cm2, and flow rate q_cm3_s must be positive.")
    return _as_num((np.pi * g * (d_cm ** 4) * p) / (128.0 * q * l_cm))


def wall_shear_stress_dyn_cm2(
    P_gf_cm2: ArrayLike,
    d_cm: float,
    l_cm: float,
    *,
    g: float = G_HB1926,
):
    """True wall shear stress ``tau_w = P d g / (4 L)`` in dyn/cm^2 (Eq. 6)."""
    if d_cm <= 0 or l_cm <= 0:
        raise ValueError("Capillary diameter and length must be positive.")
    p_dyn = np.asarray(gf_cm2_to_dyn_cm2(P_gf_cm2, g=g), dtype=float)
    return _as_num(p_dyn * d_cm / (4.0 * l_cm))


def wall_shear_stress_pa(
    P_gf_cm2: ArrayLike,
    d_cm: float,
    l_cm: float,
    *,
    g: float = G_STD,
):
    """True wall shear stress ``tau_w`` in pascals (Pa)."""
    if d_cm <= 0 or l_cm <= 0:
        raise ValueError("Capillary diameter and length must be positive.")
    p_pa = np.asarray(gf_cm2_to_pa(P_gf_cm2, g=g), dtype=float)
    return _as_num(p_pa * d_cm / (4.0 * l_cm))


def apparent_wall_shear_rate(q_cm3_s: ArrayLike, d_cm: float):
    """Apparent (Newtonian) wall shear rate ``32 q / (pi d^3)`` in s^-1."""
    if d_cm <= 0:
        raise ValueError("Capillary diameter d_cm must be positive.")
    q = np.asarray(q_cm3_s, dtype=float)
    return _as_num((32.0 * q) / (np.pi * (d_cm ** 3)))


# ---------------------------------------------------------------------------
# 2. Bingham graphical high-pressure fit & Buckingham-Reiner (1921/1926) law
# ---------------------------------------------------------------------------

def bingham_high_pressure_fit(
    P_gf_cm2: ArrayLike,
    q_cm3_s: ArrayLike,
    d_cm: float,
    l_cm: float,
    *,
    n_top: int = 4,
    g: float = G_HB1926,
) -> dict[str, float]:
    """Reproduce Bingham's graphical construction on the ``n_top`` highest-pressure points.

    Fits ``q = slope * P + intercept`` to the ``n_top`` points of highest ``P``,
    extracts the pressure-axis intercept ``p = OF = -intercept / slope`` (gf/cm^2),
    and evaluates Eqs. (6) and (7) for yield shear value ``f`` and stiffness ``S``.
    """
    p_arr = np.asarray(P_gf_cm2, dtype=float)
    q_arr = np.asarray(q_cm3_s, dtype=float)
    if p_arr.size < max(2, n_top):
        raise ValueError(f"Need at least {max(2, n_top)} data points for Bingham fit.")
    order = np.argsort(p_arr)[-n_top:]
    p_top, q_top = p_arr[order], q_arr[order]
    slope, intercept = np.polyfit(p_top, q_top, 1)
    if slope <= 0:
        raise ValueError("Fitted upper flow-pressure slope must be positive.")
    p_int = float(-intercept / slope)
    f_dyn = float(wall_shear_stress_dyn_cm2(p_int, d_cm, l_cm, g=g))
    s_poise = float((np.pi * g * (d_cm ** 4)) / (128.0 * l_cm * slope))
    return {
        "p_intercept_gf_cm2": p_int,
        "f_dyn_per_cm2": f_dyn,
        "f_pa": f_dyn * DYN_CM2_TO_PA,
        "S_poise": s_poise,
        "S_pa_s": s_poise * POISE_TO_PA_S,
        "mobility_cgs": 1.0 / s_poise,
        "mobility_si": 1.0 / (s_poise * POISE_TO_PA_S),
        "slope_q_per_P": float(slope),
    }


def buckingham_reiner_flow(
    delta_p: ArrayLike,
    tau_y: float,
    eta_p: float,
    radius: float,
    length: float,
):
    """Exact Buckingham (1921) - Reiner (1926) capillary volumetric flow rate.

    Parameters are unit-system agnostic (coherent SI or coherent CGS):
    ``tau_w = |delta_p| * radius / (2 * length)``, and for ``tau_w > tau_y``:

        q = sgn(delta_p) * (pi * radius^3 * tau_w / (4 * eta_p))
            * (1 - 4/3 * (tau_y / tau_w) + 1/3 * (tau_y / tau_w)^4).
    """
    if tau_y < 0 or eta_p <= 0 or radius <= 0 or length <= 0:
        raise ValueError("Require tau_y >= 0 and eta_p, radius, length > 0.")
    dp = np.asarray(delta_p, dtype=float)
    sign = np.sign(dp)
    tau_w = np.abs(dp) * radius / (2.0 * length)
    q_mag = np.zeros_like(tau_w, dtype=float)
    mask = tau_w > tau_y
    if np.any(mask):
        tw = tau_w[mask]
        xi = tau_y / tw
        q_mag[mask] = (
            (np.pi * (radius ** 3) * tw) / (4.0 * eta_p)
            * (1.0 - (4.0 / 3.0) * xi + (1.0 / 3.0) * (xi ** 4))
        )
    return _as_num(sign * q_mag)


def buckingham_reiner_tangent_ratio(xi: ArrayLike):
    """Exact ratio ``R = OE / OF`` for a tangent drawn to Buckingham-Reiner at ``xi = tau_y / tau_w``.

    For ``0 < xi < 1``, ``OF / OE = 4 (1 - xi^3) / (3 (1 - xi^4))``, so
    ``R(xi) = OE / OF = 3 (1 - xi^4) / (4 (1 - xi^3))`` decreases monotonically
    from ``1`` (as ``xi -> 1^-``) to ``3/4 = 0.75`` (as ``xi -> 0^+``).
    """
    x = np.asarray(xi, dtype=float)
    if np.any((x < 0) | (x >= 1)):
        raise ValueError("Stress ratio xi = tau_y / tau_w must satisfy 0 <= xi < 1.")
    out = np.where(
        x == 0.0,
        0.75,
        0.75 * (1.0 - (x ** 4)) / np.where(x == 1.0, 1.0, 1.0 - (x ** 3)),
    )
    return _as_num(out)


# ---------------------------------------------------------------------------
# 3. Herschel & Bulkley 1926 empirical pipe equation & Dryden Eq. (9a)
# ---------------------------------------------------------------------------

def hb1926_empirical_flow(
    P_gf_cm2: ArrayLike,
    n: float,
    I: float,
    d4_over_l_cm3: float,
    *,
    K_gf_cm2: float = 0.0,
):
    """Flow rate ``q`` (cm^3/s) from Herschel & Bulkley's empirical Eq. (12)."""
    if n <= 0 or I <= 0 or d4_over_l_cm3 <= 0 or K_gf_cm2 < 0:
        raise ValueError("Require n, I, d4_over_l_cm3 > 0 and K_gf_cm2 >= 0.")
    p = np.asarray(P_gf_cm2, dtype=float)
    sign = np.sign(p)
    excess = np.maximum(np.abs(p) - K_gf_cm2, 0.0)
    q = sign * (d4_over_l_cm3 / I) * (excess ** n)
    return _as_num(q)


def hb1926_empirical_I(
    P_gf_cm2: ArrayLike,
    q_cm3_s: ArrayLike,
    n: float,
    d4_over_l_cm3: float,
    *,
    K_gf_cm2: float = 0.0,
):
    """Point-by-point empirical ``I = (d^4 / l) * (P - K)^n / q`` from Eq. (12)."""
    if n <= 0 or d4_over_l_cm3 <= 0 or K_gf_cm2 < 0:
        raise ValueError("Require n > 0, d4_over_l_cm3 > 0, and K_gf_cm2 >= 0.")
    p = np.asarray(P_gf_cm2, dtype=float)
    q = np.asarray(q_cm3_s, dtype=float)
    if p.shape != q.shape:
        raise ValueError("P_gf_cm2 and q_cm3_s must have matching shapes.")
    if np.any(p <= K_gf_cm2) or np.any(q <= 0):
        raise ValueError("Require P > K and q > 0 to evaluate empirical constant I.")
    return _as_num(d4_over_l_cm3 * ((p - K_gf_cm2) ** n) / q)


def fit_hb1926_loglog(
    P_gf_cm2: ArrayLike,
    q_cm3_s: ArrayLike,
    d4_over_l_cm3: float,
    *,
    K_gf_cm2: float = 0.0,
    weights: str | ArrayLike | None = None,
) -> dict[str, float]:
    """Fit ``(n, I)`` in Eq. (12) by unweighted or weighted linear regression in log10 space.

    Passing ``weights="q"`` or ``weights="P"`` weights higher-pressure points more
    strongly, matching graphical straight-line drawing where equal visual tolerance
    at high ``q`` corresponds to smaller ``delta(log q) = delta(q) / (q ln 10)``.
    """
    if d4_over_l_cm3 <= 0 or K_gf_cm2 < 0:
        raise ValueError("Require d4_over_l_cm3 > 0 and K_gf_cm2 >= 0.")
    p = np.asarray(P_gf_cm2, dtype=float)
    q = np.asarray(q_cm3_s, dtype=float)
    if p.shape != q.shape or p.ndim != 1 or p.size < 2:
        raise ValueError("P_gf_cm2 and q_cm3_s must be 1D arrays of equal length >= 2.")
    if np.any(p <= K_gf_cm2) or np.any(q <= 0):
        raise ValueError("Require P > K and q > 0 for log-log regression.")
    x = np.log10(p - K_gf_cm2)
    y = np.log10(q)
    if weights is None:
        w = np.ones_like(x)
    elif isinstance(weights, str):
        if weights == "q":
            w = q
        elif weights == "P":
            w = p - K_gf_cm2
        else:
            raise ValueError(f"Unknown weight mode {weights!r}.")
    else:
        w = np.asarray(weights, dtype=float)
        if w.shape != x.shape or np.any(w <= 0):
            raise ValueError("Custom weights must match P_gf_cm2 shape and be strictly positive.")
    n_fit, intercept = np.polyfit(x, y, 1, w=w)
    k_fit = float(10.0 ** intercept)
    i_fit = float(d4_over_l_cm3 / k_fit)
    y_pred = n_fit * x + intercept
    rmse_decades = float(np.sqrt(np.mean((y - y_pred) ** 2)))
    return {
        "n": float(n_fit),
        "I": i_fit,
        "k": k_fit,
        "rmse_log10_q": rmse_decades,
    }


def dryden_power_law_parameters(
    I: ArrayLike,
    n: ArrayLike,
    d_cm: ArrayLike,
    l_cm: ArrayLike,
    *,
    g: float = G_HB1926,
    d4_over_l_cm3: ArrayLike | None = None,
) -> dict[str, Any]:
    """Convert HB's 1926 ``(n, I)`` (with ``K = 0``) to Dryden's ``mu`` and modern power-law ``K_PL``.

    Dryden's footnote (Eq. 9a, *Kolloid-Z.* **39**, 297, 1926) assumes
    ``tau = (mu * gamma_dot)^(1/n)`` in CGS units, giving:

        mu * k = (pi / ((n + 3) * 2^(2n + 3))) * (g / L)^n * d^(n + 3).

    Combining ``k = (d^4 / L_printed) / I`` yields the exact relation:

        mu = I * ((d^4 / L) / d4_over_l_used) * (pi / ((n + 3) * 2^(2n + 3))) * g^n * (d / L)^(n - 1),

    showing that ``I`` retains the capillary aspect-ratio factor ``(L / d)^(n - 1)``.
    In modern Ostwald-de Waele notation ``tau = K_PL * gamma_dot^m`` with ``m = 1 / n``:
    ``K_PL_cgs = mu^(1/n)`` (dyn*s^m/cm^2) and ``K_PL_si = 0.1 * mu^(1/n)`` (Pa*s^m).
    """
    i_val = np.asarray(I, dtype=float)
    n_val = np.asarray(n, dtype=float)
    d_val = np.asarray(d_cm, dtype=float)
    l_val = np.asarray(l_cm, dtype=float)
    if g <= 0 or np.any(i_val <= 0) or np.any(n_val <= 0) or np.any(d_val <= 0) or np.any(l_val <= 0):
        raise ValueError("Require I, n, d_cm, l_cm, and g to be strictly positive.")
    d4l_exact = (d_val ** 4) / l_val
    d4l_used = d4l_exact if d4_over_l_cm3 is None else np.asarray(d4_over_l_cm3, dtype=float)
    if np.any(d4l_used <= 0):
        raise ValueError("Require d4_over_l_cm3 > 0.")

    k_1926 = d4l_used / i_val
    mu_dryden = (
        (np.pi / ((n_val + 3.0) * (2.0 ** (2.0 * n_val + 3.0))))
        * ((g / l_val) ** n_val)
        * (d_val ** (n_val + 3.0))
        / k_1926
    )
    m_mod = 1.0 / n_val
    k_pl_cgs = mu_dryden ** m_mod
    k_pl_si = DYN_CM2_TO_PA * k_pl_cgs
    aspect_factor = (l_val / d_val) ** (n_val - 1.0)
    return {
        "m": _as_num(m_mod),
        "mu_dryden_cgs": _as_num(mu_dryden),
        "K_PL_cgs": _as_num(k_pl_cgs),
        "K_PL_pa_s_m": _as_num(k_pl_si),
        "L_over_d_power_n_minus_1": _as_num(aspect_factor),
    }


# ---------------------------------------------------------------------------
# 4. Exact Weissenberg-Rabinowitsch-Mooney wall shear rate
# ---------------------------------------------------------------------------

def weissenberg_rabinowitsch_shear_rate(
    P_gf_cm2: ArrayLike,
    q_cm3_s: ArrayLike,
    d_cm: float,
    *,
    n_1926: float | None = None,
    K_gf_cm2: float = 0.0,
    method: str = "analytical",
) -> dict[str, Any]:
    """Compute apparent and true wall shear rates via the Weissenberg-Rabinowitsch equation.

    For steady, laminar, incompressible, no-slip tube flow:

        gamma_dot_app = 32 q / (pi d^3),
        b = d(ln q) / d(ln tau_w) = d(ln q) / d(ln P),
        gamma_dot_w = gamma_dot_app * (3 + b) / 4   [= gamma_dot_app * (3 n' + 1) / (4 n') with n' = 1 / b].

    When ``method="analytical"`` and ``q = k (P - K)^n``, ``b(P) = n * P / (P - K)``
    (which reduces to constant ``b = n`` only when ``K = 0``; for ``K > 0``, ``b(P) > n``).
    When ``method="pchip"`` or ``"poly2"``, ``b(P)`` is differentiated directly from
    ``(ln P, ln q)`` without assuming Eq. (12).
    """
    p = np.asarray(P_gf_cm2, dtype=float)
    q = np.asarray(q_cm3_s, dtype=float)
    if p.shape != q.shape:
        raise ValueError("P_gf_cm2 and q_cm3_s must have matching shapes.")
    if d_cm <= 0 or np.any(p <= 0) or np.any(q <= 0):
        raise ValueError("Require d_cm, P_gf_cm2, and q_cm3_s > 0.")
    gd_app = (32.0 * q) / (np.pi * (d_cm ** 3))

    if method == "analytical":
        if n_1926 is None or n_1926 <= 0:
            raise ValueError("n_1926 > 0 is required when method='analytical'.")
        if np.any(p <= K_gf_cm2):
            raise ValueError("Require P_gf_cm2 > K_gf_cm2 for analytical W-R slope.")
        b_local = n_1926 * p / (p - K_gf_cm2)
    elif method == "constant_n":
        if n_1926 is None or n_1926 <= 0:
            raise ValueError("n_1926 > 0 is required when method='constant_n'.")
        b_local = np.full_like(p, float(n_1926))
    elif method in ("pchip", "poly2"):
        if p.ndim != 1 or p.size < 3:
            raise ValueError(f"Need a 1D array of at least 3 points for method={method!r}.")
        ln_p = np.log(p)
        ln_q = np.log(q)
        uniq_lp, inv_idx = np.unique(ln_p, return_inverse=True)
        if uniq_lp.size < 3:
            raise ValueError(f"Need at least 3 distinct pressures for method={method!r}.")
        if method == "pchip":
            uniq_lq = np.array([float(np.mean(ln_q[inv_idx == k])) for k in range(uniq_lp.size)])
            spline = PchipInterpolator(uniq_lp, uniq_lq)
            b_local = spline.derivative()(ln_p)
        else:
            order = np.argsort(ln_p)
            c2, c1, _ = np.polyfit(ln_p[order], ln_q[order], 2)
            b_local = 2.0 * c2 * ln_p + c1
    else:
        raise ValueError(f"Unknown method {method!r}; choose 'analytical', 'pchip', 'poly2', or 'constant_n'.")

    wr_factor = (3.0 + b_local) / 4.0
    gd_true = gd_app * wr_factor
    return {
        "gamma_dot_app_s": _as_num(gd_app),
        "gamma_dot_wall_s": _as_num(gd_true),
        "d_ln_q_d_ln_P": _as_num(b_local),
        "n_prime_local": _as_num(1.0 / b_local),
        "wr_factor": _as_num(wr_factor),
    }


# ---------------------------------------------------------------------------
# 5. Modern Herschel-Bulkley constitutive capillary Poiseuille mechanics
# ---------------------------------------------------------------------------

def herschel_bulkley_capillary_flow(
    delta_p: ArrayLike,
    tau_y: float,
    k_hb: float,
    m: float,
    radius: ArrayLike,
    length: ArrayLike,
):
    """Exact closed-form volumetric flow rate for a Herschel-Bulkley fluid in a tube.

    Constitutive model: ``tau = tau_y + k_hb * gamma_dot^m`` for ``tau > tau_y``,
    and ``gamma_dot = 0`` for ``tau <= tau_y`` (with ``tau_y >= 0``, ``k_hb > 0``,
    ``m > 0``). All inputs use any coherent unit system (e.g. SI: Pa, Pa*s^m, m -> m^3/s;
    or CGS: dyn/cm^2, dyn*s^m/cm^2, cm -> cm^3/s). ``radius`` and ``length`` may be
    scalars or arrays broadcastable against ``delta_p``.

    Unifies:
    - Power-law / Dryden Eq. (9a) when ``tau_y = 0`` (with ``m = 1 / n``);
    - Buckingham-Reiner when ``m = 1`` (with ``k_hb = eta_p``);
    - Hagen-Poiseuille when ``tau_y = 0`` and ``m = 1``.
    """
    r_arr = np.asarray(radius, dtype=float)
    l_arr = np.asarray(length, dtype=float)
    if tau_y < 0 or k_hb <= 0 or m <= 0 or np.any(r_arr <= 0) or np.any(l_arr <= 0):
        raise ValueError("Require tau_y >= 0 and k_hb, m, radius, length > 0.")
    dp, r_b, l_b = np.broadcast_arrays(np.asarray(delta_p, dtype=float), r_arr, l_arr)
    sign = np.sign(dp)
    tau_w = np.abs(dp) * r_b / (2.0 * l_b)
    a = 1.0 / m

    q_mag = np.zeros_like(tau_w, dtype=float)
    mask = tau_w > tau_y
    if np.any(mask):
        tw = tau_w[mask]
        rm = r_b[mask]
        xi = tau_y / tw
        one_m_xi = 1.0 - xi
        bracket = (
            (one_m_xi ** 2) / (a + 3.0)
            + (2.0 * xi * one_m_xi) / (a + 2.0)
            + (xi ** 2) / (a + 1.0)
        )
        q_mag[mask] = (
            np.pi
            * (rm ** 3)
            * ((tw / k_hb) ** a)
            * (one_m_xi ** (a + 1.0))
            * bracket
        )
    return _as_num(sign * q_mag)


def herschel_bulkley_velocity_profile(
    r: ArrayLike,
    delta_p: float,
    tau_y: float,
    k_hb: float,
    m: float,
    radius: float,
    length: float,
) -> dict[str, Any]:
    """Exact axial velocity profile ``u_z(r)`` and plug radius ``r_plug`` in a tube."""
    if tau_y < 0 or k_hb <= 0 or m <= 0 or radius <= 0 or length <= 0:
        raise ValueError("Require tau_y >= 0 and k_hb, m, radius, length > 0.")
    r_arr = np.asarray(r, dtype=float)
    if np.any((r_arr < 0) | (r_arr > radius * (1.0 + 1.0e-12))):
        raise ValueError("Radial coordinate r must lie in [0, radius].")
    r_clamped = np.clip(r_arr, 0.0, radius)

    sign = float(np.sign(delta_p))
    tau_w = abs(float(delta_p)) * radius / (2.0 * length)
    a = 1.0 / m

    if tau_w <= tau_y or tau_w == 0.0:
        return {
            "u_z": _as_num(np.zeros_like(r_clamped)),
            "u_plug": 0.0,
            "r_plug": float(radius),
            "xi_plug": 1.0,
            "tau_w": tau_w,
        }

    xi = tau_y / tau_w
    r_plug = xi * radius
    pref = sign * (radius / (a + 1.0)) * ((tau_w / k_hb) ** a)
    u_plug = pref * ((1.0 - xi) ** (a + 1.0))
    excess = np.maximum(r_clamped / radius - xi, 0.0)
    u_z = pref * (((1.0 - xi) ** (a + 1.0)) - (excess ** (a + 1.0)))
    return {
        "u_z": _as_num(u_z),
        "u_plug": float(u_plug),
        "r_plug": float(r_plug),
        "xi_plug": float(xi),
        "tau_w": float(tau_w),
    }


def herschel_bulkley_capillary_flow_numerical(
    delta_p: ArrayLike,
    tau_y: float,
    k_hb: float,
    m: float,
    radius: float,
    length: float,
    *,
    n_cells: int = 256,
    method: str = "midpoint_ode",
):
    """Independent numerical capillary solver by radial integration (for verification).

    - ``method="midpoint_ode"``: second-order ``O(h^2)`` radial finite-volume/midpoint
      integration of ``du_z/dr = -gamma_dot(tau(r))`` and ``q = 2 pi int_0^R u_z(r) r dr``
      on a uniform grid of ``n_cells`` cells over the yielded annulus ``[r_plug, R]``
      plus exact plug-core flux ``pi r_plug^2 u_plug``. Exhibits clean ``4x`` error
      reduction per ``2x`` grid refinement (``16x`` per ``4x`` refinement).
    - ``method="gauss_legendre"``: ``n_cells``-point Gauss-Legendre quadrature of
      ``pi int_{r_plug}^R r^2 gamma_dot(r) dr``, reaching machine precision.
    """
    if tau_y < 0 or k_hb <= 0 or m <= 0 or radius <= 0 or length <= 0 or n_cells < 2:
        raise ValueError("Invalid parameters for numerical capillary solver.")
    if method not in ("gauss_legendre", "midpoint_ode"):
        raise ValueError(f"Unknown numerical method {method!r}.")

    def _eval_one(dp_scalar: float) -> float:
        sign = float(np.sign(dp_scalar))
        tau_w = abs(dp_scalar) * radius / (2.0 * length)
        if tau_w <= tau_y or tau_w == 0.0:
            return 0.0
        a = 1.0 / m
        r_plug = (tau_y / tau_w) * radius
        if method == "gauss_legendre":
            nodes, weights = roots_legendre(n_cells)
            u_pts = 0.5 * (nodes + 1.0)
            du_weights = 0.5 * weights
            dr_span = radius - r_plug
            r_pts = r_plug + dr_span * (u_pts ** 2)
            tau_pts = tau_w * (r_pts / radius)
            gd_pts = (np.maximum(tau_pts - tau_y, 0.0) / k_hb) ** a
            jac = 2.0 * dr_span * u_pts
            q_mag = float(np.pi * np.sum(du_weights * (r_pts ** 2) * gd_pts * jac))
            return sign * q_mag

        h = (radius - r_plug) / n_cells
        r_edges = np.linspace(r_plug, radius, n_cells + 1)
        r_mid = 0.5 * (r_edges[:-1] + r_edges[1:])
        tau_mid = tau_w * (r_mid / radius)
        gd_mid = ((tau_mid - tau_y) / k_hb) ** a
        du = gd_mid * h
        u_edges = np.zeros(n_cells + 1, dtype=float)
        u_edges[:-1] = np.cumsum(du[::-1])[::-1]
        u_plug_num = float(u_edges[0])
        integrand = u_edges * r_edges
        q_annulus = 2.0 * np.pi * h * (0.5 * integrand[0] + np.sum(integrand[1:-1]) + 0.5 * integrand[-1])
        q_plug = np.pi * (r_plug ** 2) * u_plug_num
        return sign * float(q_plug + q_annulus)

    dp_arr = np.asarray(delta_p, dtype=float)
    if dp_arr.ndim == 0:
        return _eval_one(float(dp_arr))
    out = np.array([_eval_one(float(v)) for v in dp_arr.ravel()], dtype=float).reshape(dp_arr.shape)
    return _as_num(out)


def herschel_bulkley_pressure_for_flow(
    q: ArrayLike,
    tau_y: float,
    k_hb: float,
    m: float,
    radius: float,
    length: float,
):
    """Invert ``herschel_bulkley_capillary_flow`` for driving pressure ``delta_p`` given ``q``.

    Note: Because any driving pressure in the static sub-yield interval
    ``[-2 L tau_y / R, +2 L tau_y / R]`` produces ``q = 0``, this function returns
    the symmetric equilibrium midpoint ``delta_p = 0.0`` when ``q == 0.0``, whereas
    ``lim_{q -> 0^+} delta_p(q) = +2 L tau_y / R``. Fully scale-invariant across
    arbitrary coherent unit rescalings.
    """
    if tau_y < 0 or k_hb <= 0 or m <= 0 or radius <= 0 or length <= 0:
        raise ValueError("Require tau_y >= 0 and k_hb, m, radius, length > 0.")

    def _inv_one(q_val: float) -> float:
        if q_val == 0.0:
            return 0.0
        sign = 1.0 if q_val > 0 else -1.0
        q_target = abs(q_val)
        dp_yield = 2.0 * length * tau_y / radius
        a = 1.0 / m
        tw_pl = k_hb * ((q_target * (a + 3.0) / (np.pi * (radius ** 3))) ** m)
        tw_step = max(1.1 * tw_pl + tau_y, 1.0e-12 * max(tau_y, tw_pl), 1.0e-300)
        dp_hi = dp_yield + (2.0 * length / radius) * tw_step
        while float(herschel_bulkley_capillary_flow(dp_hi, tau_y, k_hb, m, radius, length)) < q_target:
            dp_hi *= 2.0

        xtol_scaled = 1.0e-13 * max(dp_yield, dp_hi, 1.0e-300)
        dp_sol = brentq(
            lambda dp: float(herschel_bulkley_capillary_flow(dp, tau_y, k_hb, m, radius, length)) - q_target,
            dp_yield,
            dp_hi,
            xtol=xtol_scaled,
            rtol=1.0e-13,
        )
        return sign * float(dp_sol)

    q_arr = np.asarray(q, dtype=float)
    if q_arr.ndim == 0:
        return _inv_one(float(q_arr))
    out = np.array([_inv_one(float(v)) for v in q_arr.ravel()], dtype=float).reshape(q_arr.shape)
    return _as_num(out)


def bingham_number(
    tau_y: float,
    k_hb: float,
    m: float,
    u_mean: ArrayLike,
    radius: float,
):
    """Dimensionless Bingham / Oldroyd number ``Bn = tau_y / (k_hb * (u_mean / radius)^m)``."""
    if tau_y < 0 or k_hb <= 0 or m <= 0 or radius <= 0:
        raise ValueError("Require tau_y >= 0 and k_hb, m, radius > 0.")
    u_arr = np.asarray(u_mean, dtype=float)
    if np.any(u_arr <= 0):
        raise ValueError("Characteristic mean velocity u_mean must be strictly positive.")
    return _as_num(tau_y / (k_hb * ((u_arr / radius) ** m)))


def papanastasiou_capillary_profile(
    delta_p: float,
    tau_y: float,
    k_hb: float,
    m: float,
    radius: float,
    length: float,
    *,
    n_cells: int = 128,
    reg_rate: float = 1.0e-3,
    tol: float = 1.0e-12,
    max_iter: int = 80,
) -> dict[str, Any]:
    """Solve the 1D radial Conservative Finite-Volume Herschel-Bulkley PDE via Papanastasiou regularisation.

    Discretizes ``(1/r) d(r tau_{rz})/dr = -delta_p / length`` on a uniform fixed
    grid ``r_i = i * h`` (``i = 0, ..., n_cells``, ``h = radius / n_cells``) with
    ``du_z/dr(0) = 0`` and ``u_z(radius) = 0`` WITHOUT tracking or inputting the
    plug radius ``r_plug``. Uses the Papanastasiou (1987) exponential yield-stress
    regularisation coupled with Carreau-Bercovier zero-rate regularisation at
    shear-rate scale ``reg_rate = 1 / t_reg > 0``:

        tau_reg(g) = k_hb * (g^2 + reg_rate^2)^((m - 1)/2) * g
                     + tau_y * sgn(g) * (1 - exp(-|g| / reg_rate)).

    Solved to machine precision by damped Newton-Raphson with exact tridiagonal
    Jacobian ``scipy.linalg.solve_banded``.
    """
    from scipy.linalg import solve_banded

    if tau_y < 0 or k_hb <= 0 or m <= 0 or radius <= 0 or length <= 0 or n_cells < 4 or reg_rate <= 0:
        raise ValueError("Invalid parameters for Papanastasiou FVM capillary PDE solver.")

    r_nodes = np.linspace(0.0, radius, n_cells + 1)
    h = radius / n_cells
    r_half = 0.5 * (r_nodes[:-1] + r_nodes[1:])
    dp_val = float(delta_p)
    if dp_val == 0.0:
        return {
            "r": r_nodes,
            "u_z": np.zeros_like(r_nodes),
            "gamma_dot_mid": np.zeros_like(r_half),
            "r_mid": r_half,
            "q": 0.0,
            "n_iter": 0,
            "residual_inf": 0.0,
        }

    sign = 1.0 if dp_val > 0 else -1.0
    dp_abs = abs(dp_val)
    # Exact conservative radial force source on control volumes [0, r_{1/2}] and [r_{i-1/2}, r_{i+1/2}]
    rhs = np.empty(n_cells, dtype=float)
    rhs[0] = (dp_abs / (2.0 * length)) * (r_half[0] ** 2)
    rhs[1:] = (dp_abs / (2.0 * length)) * ((r_half[1:] ** 2) - (r_half[:-1] ** 2))

    # Smooth initial guess and geometric homotopy continuation in reg_rate (Papanastasiou 1987):
    # stepping from a mild regularisation scale down to target reg_rate keeps every stage
    # inside Newton-Raphson's quadratic convergence basin even for stiff M_reg >= 10^6.
    tw = dp_abs * radius / (2.0 * length)
    gd_scale = max(float((tw / k_hb) ** (1.0 / m)), reg_rate, 1.0e-12)
    u0_scale = (radius / (1.0 / m + 1.0)) * gd_scale
    u = u0_scale * (1.0 - ((r_nodes[:-1] / radius) ** (1.0 / m + 1.0)))

    reg_start = max(reg_rate, 0.05 * gd_scale)
    if reg_start > reg_rate * 1.5:
        n_stages = max(2, int(np.ceil(np.log10(reg_start / reg_rate) * 1.5)) + 1)
        reg_schedule = np.geomspace(reg_start, reg_rate, n_stages)
    else:
        reg_schedule = np.array([reg_rate], dtype=float)

    def _tau_and_deriv(g: np.ndarray, reg_cur: float) -> tuple[np.ndarray, np.ndarray]:
        g2 = g * g + reg_cur * reg_cur
        pl_visc = k_hb * (g2 ** (0.5 * (m - 1.0)))
        tau_pl = pl_visc * g
        dtau_pl = k_hb * (g2 ** (0.5 * (m - 3.0))) * (m * g * g + reg_cur * reg_cur)
        abs_g = np.abs(g)
        scaled = np.minimum(abs_g / reg_cur, 700.0)
        tau_yp = tau_y * np.sign(g) * (-np.expm1(-scaled))
        dtau_yp = (tau_y / reg_cur) * np.exp(-scaled)
        return tau_pl + tau_yp, dtau_pl + dtau_yp

    def _residual_and_jac(u_vec: np.ndarray, reg_cur: float) -> tuple[np.ndarray, np.ndarray]:
        u_ext = np.empty(n_cells + 1, dtype=float)
        u_ext[:-1] = u_vec
        u_ext[-1] = 0.0
        g_mid = (u_ext[:-1] - u_ext[1:]) / h
        tau_m, dtau_m = _tau_and_deriv(g_mid, reg_cur)
        flux = r_half * tau_m
        res = np.empty(n_cells, dtype=float)
        res[0] = flux[0] - rhs[0]
        res[1:] = flux[1:] - flux[:-1] - rhs[1:]

        c_mid = r_half * dtau_m / h
        ab = np.zeros((3, n_cells), dtype=float)
        ab[1, 0] = c_mid[0]
        ab[1, 1:] = c_mid[1:] + c_mid[:-1]
        ab[0, 1:] = -c_mid[:-1]
        ab[2, :-1] = -c_mid[:-1]
        return res, ab

    tau_scale = max(float(radius * tw), 1.0e-300)
    total_it = 0
    res_inf = np.inf
    for idx_st, reg_cur in enumerate(reg_schedule):
        stage_tol = tol if idx_st == len(reg_schedule) - 1 else max(tol * 100.0, 1.0e-8)
        res, ab = _residual_and_jac(u, float(reg_cur))
        res_inf = float(np.max(np.abs(res))) / tau_scale
        st_it = 0
        while res_inf > stage_tol and st_it < max_iter:
            du = solve_banded((1, 1), ab, -res)
            u_scale = max(float(np.max(np.abs(u))), 1.0e-300)
            if float(np.max(np.abs(du))) <= 1.0e-14 * u_scale:
                break
            norm0 = float(np.linalg.norm(res))
            alpha = 1.0
            accepted = False
            while alpha >= 1.0e-8:
                u_try = u + alpha * du
                res_try, ab_try = _residual_and_jac(u_try, float(reg_cur))
                if float(np.linalg.norm(res_try)) < norm0:
                    u, res, ab = u_try, res_try, ab_try
                    accepted = True
                    break
                alpha *= 0.5
            st_it += 1
            total_it += 1
            res_inf = float(np.max(np.abs(res))) / tau_scale
            if not accepted or float(np.max(np.abs(alpha * du))) <= 1.0e-14 * u_scale:
                break
    n_it = total_it

    u_full = np.zeros(n_cells + 1, dtype=float)
    u_full[:-1] = sign * u
    gd_mid = np.abs(u_full[:-1] - u_full[1:]) / h
    integrand = u_full * r_nodes
    q_fvm = float(2.0 * np.pi * h * (0.5 * integrand[0] + np.sum(integrand[1:-1]) + 0.5 * integrand[-1]))
    return {
        "r": r_nodes,
        "u_z": u_full,
        "gamma_dot_mid": gd_mid,
        "r_mid": r_half,
        "q": q_fvm,
        "n_iter": n_it,
        "residual_inf": res_inf,
    }


def fit_herschel_bulkley_capillary(
    P_gf_cm2: ArrayLike,
    q_cm3_s: ArrayLike,
    d_cm: ArrayLike,
    l_cm: ArrayLike,
    *,
    g: float = G_STD,
    fix_tau_y_pa: float | None = None,
) -> dict[str, float]:
    """Fit modern SI Herschel-Bulkley parameters ``(tau_y_pa, K_HB_pa_s_m, m)`` to capillary data.

    Minimises log-flow residuals ``ln(q_model / q_obs)`` across one or multiple
    capillaries simultaneously using ``scipy.optimize.least_squares``.
    """
    p_pa = np.asarray(gf_cm2_to_pa(P_gf_cm2, g=g), dtype=float)
    q_m3 = np.asarray(q_cm3_s, dtype=float) * CM3_S_TO_M3_S
    r_m = 0.5 * np.asarray(d_cm, dtype=float) * 1.0e-2
    l_m = np.asarray(l_cm, dtype=float) * 1.0e-2
    min_pts = 2 if fix_tau_y_pa is not None else 3
    if p_pa.shape != q_m3.shape or p_pa.ndim != 1 or p_pa.size < min_pts:
        raise ValueError(f"P_gf_cm2 and q_cm3_s must be 1D arrays of equal length >= {min_pts}.")
    if g <= 0 or np.any(p_pa <= 0) or np.any(q_m3 <= 0) or np.any(r_m <= 0) or np.any(l_m <= 0):
        raise ValueError("Require positive pressures, flow rates, capillary dimensions, and gravity.")
    if r_m.ndim == 0:
        r_m = np.full_like(p_pa, float(r_m))
    if l_m.ndim == 0:
        l_m = np.full_like(p_pa, float(l_m))
    if r_m.shape != p_pa.shape or l_m.shape != p_pa.shape:
        raise ValueError("d_cm and l_cm must be scalars or 1D arrays matching P_gf_cm2.")

    tau_w_min = float(np.min(p_pa * r_m / (2.0 * l_m)))
    ln_q_obs = np.log(q_m3)

    def _model_q(tau_y: float, k_hb: float, m: float) -> np.ndarray:
        return np.asarray(herschel_bulkley_capillary_flow(p_pa, tau_y, k_hb, m, r_m, l_m), dtype=float)

    # Initial power-law estimate from W-R nominal wall stress vs apparent shear rate
    tw_all = p_pa * r_m / (2.0 * l_m)
    gd_nom = (4.0 * q_m3) / (np.pi * (r_m ** 3))
    m0, ln_k0 = np.polyfit(np.log(gd_nom), np.log(tw_all), 1)
    m0 = float(np.clip(m0, 0.25, 1.2))
    lnk_center = float(ln_k0)

    if fix_tau_y_pa is not None:
        if fix_tau_y_pa < 0 or fix_tau_y_pa >= tau_w_min:
            raise ValueError("Fixed tau_y_pa must satisfy 0 <= tau_y_pa < min(tau_w).")

        def _res_fixed(theta: np.ndarray) -> np.ndarray:
            k_hb, m_val = float(np.exp(theta[0])), float(theta[1])
            qm = _model_q(fix_tau_y_pa, k_hb, m_val)
            return np.log(np.maximum(qm, 1e-300)) - ln_q_obs

        sol = least_squares(
            _res_fixed,
            x0=np.array([lnk_center, m0]),
            bounds=([lnk_center - 25.0, 0.15], [lnk_center + 25.0, 2.0]),
            ftol=1e-12,
            xtol=1e-12,
            gtol=1e-12,
        )
        ty_hat = float(fix_tau_y_pa)
        k_hat = float(np.exp(sol.x[0]))
        m_hat = float(sol.x[1])
    else:
        ty_upper = (1.0 - 1.0e-7) * tau_w_min

        def _res_free(theta: np.ndarray) -> np.ndarray:
            ty_val, k_hb, m_val = float(theta[0]), float(np.exp(theta[1])), float(theta[2])
            qm = _model_q(ty_val, k_hb, m_val)
            return np.log(np.maximum(qm, 1e-300)) - ln_q_obs

        sol = least_squares(
            _res_free,
            x0=np.array([0.05 * tau_w_min, lnk_center, m0]),
            bounds=([0.0, lnk_center - 25.0, 0.15], [ty_upper, lnk_center + 25.0, 2.0]),
            ftol=1e-12,
            xtol=1e-12,
            gtol=1e-12,
        )
        ty_hat = float(sol.x[0])
        k_hat = float(np.exp(sol.x[1]))
        m_hat = float(sol.x[2])

    q_pred = _model_q(ty_hat, k_hat, m_hat)
    rel_rmse_pct = float(100.0 * np.sqrt(np.mean(((q_pred - q_m3) / q_m3) ** 2)))
    return {
        "tau_y_pa": ty_hat,
        "K_HB_pa_s_m": k_hat,
        "m": m_hat,
        "n_equiv_1926": 1.0 / m_hat,
        "rel_rmse_q_pct": rel_rmse_pct,
    }
