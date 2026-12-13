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
    if np.any(t <= 0) or C <= 0:
        raise ValueError("Flow time t_s and constant C must be positive.")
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
    if d_cm <= 0 or l_cm <= 0 or np.any(q <= 0):
        raise ValueError("Capillary dimensions and flow rate q_cm3_s must be positive.")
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
    p = np.asarray(P_gf_cm2, dtype=float)
    q = np.asarray(q_cm3_s, dtype=float)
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
    p = np.asarray(P_gf_cm2, dtype=float)
    q = np.asarray(q_cm3_s, dtype=float)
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
    d4l_exact = (d_val ** 4) / l_val
    d4l_used = d4l_exact if d4_over_l_cm3 is None else np.asarray(d4_over_l_cm3, dtype=float)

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
        if p.size < 3:
            raise ValueError(f"Need at least 3 points for method={method!r}.")
        ln_p = np.log(p)
        ln_q = np.log(q)
        order = np.argsort(ln_p)
        if method == "pchip":
            spline = PchipInterpolator(ln_p[order], ln_q[order])
            b_local = spline.derivative()(ln_p)
        else:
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
    radius: float,
    length: float,
):
    """Exact closed-form volumetric flow rate for a Herschel-Bulkley fluid in a tube.

    Constitutive model: ``tau = tau_y + k_hb * gamma_dot^m`` for ``tau > tau_y``,
    and ``gamma_dot = 0`` for ``tau <= tau_y`` (with ``tau_y >= 0``, ``k_hb > 0``,
    ``m > 0``). All inputs use any coherent unit system (e.g. SI: Pa, Pa*s^m, m -> m^3/s;
    or CGS: dyn/cm^2, dyn*s^m/cm^2, cm -> cm^3/s).

    Unifies:
    - Power-law / Dryden Eq. (9a) when ``tau_y = 0`` (with ``m = 1 / n``);
    - Buckingham-Reiner when ``m = 1`` (with ``k_hb = eta_p``);
    - Hagen-Poiseuille when ``tau_y = 0`` and ``m = 1``.
    """
    if tau_y < 0 or k_hb <= 0 or m <= 0 or radius <= 0 or length <= 0:
        raise ValueError("Require tau_y >= 0 and k_hb, m, radius, length > 0.")
    dp = np.asarray(delta_p, dtype=float)
    sign = np.sign(dp)
    tau_w = np.abs(dp) * radius / (2.0 * length)
    a = 1.0 / m

    q_mag = np.zeros_like(tau_w, dtype=float)
    mask = tau_w > tau_y
    if np.any(mask):
        tw = tau_w[mask]
        xi = tau_y / tw
        one_m_xi = 1.0 - xi
        bracket = (
            (one_m_xi ** 2) / (a + 3.0)
            + (2.0 * xi * one_m_xi) / (a + 2.0)
            + (xi ** 2) / (a + 1.0)
        )
        q_mag[mask] = (
            np.pi
            * (radius ** 3)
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
    if np.any((r_arr < 0) | (r_arr > radius + 1e-12)):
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
    delta_p: float,
    tau_y: float,
    k_hb: float,
    m: float,
    radius: float,
    length: float,
    *,
    n_cells: int = 256,
    method: str = "midpoint_ode",
) -> float:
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
    sign = float(np.sign(delta_p))
    tau_w = abs(float(delta_p)) * radius / (2.0 * length)
    if tau_w <= tau_y or tau_w == 0.0:
        return 0.0

    a = 1.0 / m
    r_plug = (tau_y / tau_w) * radius

    if method == "gauss_legendre":
        # Map r = r_plug + (R - r_plug) * u^2 (u in [0, 1]) to regularise the
        # weak endpoint branch point (r - r_plug)^a at r = r_plug.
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

    if method == "midpoint_ode":
        # Uniform grid on [0, radius] or [r_plug, radius] using midpoint rule O(h^2):
        # Integrate du/dr = -gamma_dot(r) backward from u(R) = 0 across n_cells cells on [r_plug, R]
        h = (radius - r_plug) / n_cells
        # Cell edges r_edges[0] = r_plug ... r_edges[n_cells] = radius
        r_edges = np.linspace(r_plug, radius, n_cells + 1)
        r_mid = 0.5 * (r_edges[:-1] + r_edges[1:])
        tau_mid = tau_w * (r_mid / radius)
        gd_mid = ((tau_mid - tau_y) / k_hb) ** a
        # u at edges via backward cumulative trapezoidal/midpoint sum from u(R) = 0
        du = gd_mid * h
        u_edges = np.zeros(n_cells + 1, dtype=float)
        u_edges[:-1] = np.cumsum(du[::-1])[::-1]
        u_plug_num = float(u_edges[0])
        # Trapezoidal rule for 2*pi * int_{r_plug}^R u(r) * r dr + plug flux pi * r_plug^2 * u_plug_num
        integrand = u_edges * r_edges
        q_annulus = 2.0 * np.pi * h * (0.5 * integrand[0] + np.sum(integrand[1:-1]) + 0.5 * integrand[-1])
        q_plug = np.pi * (r_plug ** 2) * u_plug_num
        return sign * float(q_plug + q_annulus)

    raise ValueError(f"Unknown numerical method {method!r}.")


def herschel_bulkley_pressure_for_flow(
    q: float,
    tau_y: float,
    k_hb: float,
    m: float,
    radius: float,
    length: float,
) -> float:
    """Invert ``herschel_bulkley_capillary_flow`` for driving pressure ``delta_p`` given ``q``."""
    if tau_y < 0 or k_hb <= 0 or m <= 0 or radius <= 0 or length <= 0:
        raise ValueError("Require tau_y >= 0 and k_hb, m, radius, length > 0.")
    if q == 0.0:
        return 0.0
    sign = 1.0 if q > 0 else -1.0
    q_target = abs(float(q))
    dp_yield = 2.0 * length * tau_y / radius
    # Upper bracket from pure power-law pressure + yield pressure:
    # For tau_y = 0: q = (pi R^3 / (1/m + 3)) * (tau_w / k_hb)^(1/m)
    a = 1.0 / m
    tw_pl = k_hb * ((q_target * (a + 3.0) / (np.pi * (radius ** 3))) ** m)
    dp_hi = dp_yield + (2.0 * length / radius) * (tw_pl + tau_y + 1.0)
    while float(herschel_bulkley_capillary_flow(dp_hi, tau_y, k_hb, m, radius, length)) < q_target:
        dp_hi *= 2.0

    dp_sol = brentq(
        lambda dp: float(herschel_bulkley_capillary_flow(dp, tau_y, k_hb, m, radius, length)) - q_target,
        dp_yield,
        dp_hi,
        xtol=1e-13,
        rtol=1e-13,
    )
    return sign * float(dp_sol)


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
    if np.any(p_pa <= 0) or np.any(q_m3 <= 0):
        raise ValueError("Require positive pressures and flow rates.")
    if r_m.ndim == 0:
        r_m = np.full_like(p_pa, float(r_m))
    if l_m.ndim == 0:
        l_m = np.full_like(p_pa, float(l_m))

    tau_w_min = float(np.min(p_pa * r_m / (2.0 * l_m)))
    ln_q_obs = np.log(q_m3)

    def _model_q(tau_y: float, k_hb: float, m: float) -> np.ndarray:
        out = np.empty_like(q_m3)
        for idx in range(p_pa.size):
            out[idx] = float(
                herschel_bulkley_capillary_flow(p_pa[idx], tau_y, k_hb, m, float(r_m[idx]), float(l_m[idx]))
            )
        return out

    # Initial power-law estimate from W-R nominal wall stress vs apparent shear rate
    tw_all = p_pa * r_m / (2.0 * l_m)
    gd_nom = (4.0 * q_m3) / (np.pi * (r_m ** 3))
    m0, ln_k0 = np.polyfit(np.log(gd_nom), np.log(tw_all), 1)
    m0 = float(np.clip(m0, 0.25, 1.2))
    k0 = float(np.exp(ln_k0))

    if fix_tau_y_pa is not None:
        if fix_tau_y_pa < 0 or fix_tau_y_pa >= tau_w_min:
            raise ValueError("Fixed tau_y_pa must satisfy 0 <= tau_y_pa < min(tau_w).")

        def _res_fixed(theta: np.ndarray) -> np.ndarray:
            k_hb, m_val = float(np.exp(theta[0])), float(theta[1])
            qm = _model_q(fix_tau_y_pa, k_hb, m_val)
            return np.log(np.maximum(qm, 1e-300)) - ln_q_obs

        sol = least_squares(
            _res_fixed,
            x0=np.array([np.log(k0), m0]),
            bounds=([-20.0, 0.15], [20.0, 2.0]),
            ftol=1e-12,
            xtol=1e-12,
            gtol=1e-12,
        )
        ty_hat = float(fix_tau_y_pa)
        k_hat = float(np.exp(sol.x[0]))
        m_hat = float(sol.x[1])
    else:
        def _res_free(theta: np.ndarray) -> np.ndarray:
            ty_val, k_hb, m_val = float(theta[0]), float(np.exp(theta[1])), float(theta[2])
            qm = _model_q(ty_val, k_hb, m_val)
            return np.log(np.maximum(qm, 1e-300)) - ln_q_obs

        sol = least_squares(
            _res_free,
            x0=np.array([0.05 * tau_w_min, np.log(k0), m0]),
            bounds=([0.0, -20.0, 0.15], [0.95 * tau_w_min, 20.0, 2.0]),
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
