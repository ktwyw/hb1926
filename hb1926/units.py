"""CGS (1926) and modern SI unit conversions for Herschel & Bulkley (1926).

Herschel & Bulkley explicitly state ``g = 981 cm/s^2`` under Eq. (1) (*Kolloid-Z.*
**39**, 291, 1926) when converting their manometer and hydrostatic pressures
(expressed in grams-force per square centimetre, ``gf/cm^2``) into CGS absolute
units (``dyn/cm^2`` and poise). Modern SI defines the gram-force via standard
gravity ``g_n = 980.665 cm/s^2`` (``1 gf/cm^2 = 98.0665 Pa``). Both constants are
provided explicitly so historical 1926 CGS reconstructions and modern SI
replotting never conflate the 0.034 % difference.
"""
from __future__ import annotations

import numpy as np
from numpy.typing import ArrayLike

G_HB1926: float = 981.0
"""Gravitational acceleration stated by Herschel & Bulkley (1926), in cm/s^2."""

G_STD: float = 980.665
"""Standard gravitational acceleration g_n (CGPM 1901), in cm/s^2."""

DYN_CM2_TO_PA: float = 0.1
"""Exact conversion: 1 dyn/cm^2 = 0.1 Pa."""

POISE_TO_PA_S: float = 0.1
"""Exact conversion: 1 P = 1 dyn*s/cm^2 = 0.1 Pa*s."""

MOBILITY_CGS_TO_SI: float = 10.0
"""Exact conversion: 1 cm^2/(dyn*s) = 1 P^-1 = 10 (Pa*s)^-1."""

CM3_S_TO_M3_S: float = 1.0e-6
"""Exact conversion: 1 cm^3/s = 10^-6 m^3/s."""


def _as_num(x: ArrayLike):
    arr = np.asarray(x, dtype=float)
    return float(arr) if arr.ndim == 0 else arr


def gf_cm2_to_dyn_cm2(p_gf_cm2: ArrayLike, *, g: float = G_HB1926):
    """Convert pressure in gf/cm^2 ('g. per sq. cm.') to dyn/cm^2."""
    if g <= 0:
        raise ValueError("Gravitational acceleration g must be positive.")
    return _as_num(np.asarray(p_gf_cm2, dtype=float) * g)


def dyn_cm2_to_gf_cm2(tau_dyn_cm2: ArrayLike, *, g: float = G_HB1926):
    """Convert stress/pressure in dyn/cm^2 to gf/cm^2."""
    if g <= 0:
        raise ValueError("Gravitational acceleration g must be positive.")
    return _as_num(np.asarray(tau_dyn_cm2, dtype=float) / g)


def gf_cm2_to_pa(p_gf_cm2: ArrayLike, *, g: float = G_STD):
    """Convert pressure in gf/cm^2 to pascals (Pa).

    At ``g = G_STD = 980.665 cm/s^2``, ``1 gf/cm^2 = 98.0665 Pa``
    (equivalently ``1 Pa = 1 / 98.0665 gf/cm^2 ≈ 0.01019716 gf/cm^2``).
    At ``g = G_HB1926 = 981.0 cm/s^2``, ``1 gf/cm^2 = 98.1 Pa``.
    """
    if g <= 0:
        raise ValueError("Gravitational acceleration g must be positive.")
    return _as_num(np.asarray(p_gf_cm2, dtype=float) * (g * DYN_CM2_TO_PA))


def pa_to_gf_cm2(p_pa: ArrayLike, *, g: float = G_STD):
    """Convert pressure/stress in pascals (Pa) to gf/cm^2."""
    if g <= 0:
        raise ValueError("Gravitational acceleration g must be positive.")
    return _as_num(np.asarray(p_pa, dtype=float) / (g * DYN_CM2_TO_PA))


def dyn_cm2_to_pa(tau_dyn_cm2: ArrayLike):
    """Convert stress in dyn/cm^2 to Pa (1 dyn/cm^2 = 0.1 Pa)."""
    return _as_num(np.asarray(tau_dyn_cm2, dtype=float) * DYN_CM2_TO_PA)


def pa_to_dyn_cm2(tau_pa: ArrayLike):
    """Convert stress in Pa to dyn/cm^2 (1 Pa = 10 dyn/cm^2)."""
    return _as_num(np.asarray(tau_pa, dtype=float) / DYN_CM2_TO_PA)


def poise_to_pa_s(eta_poise: ArrayLike):
    """Convert dynamic/plastic viscosity in poise (dyn*s/cm^2) to Pa*s."""
    return _as_num(np.asarray(eta_poise, dtype=float) * POISE_TO_PA_S)


def pa_s_to_poise(eta_pa_s: ArrayLike):
    """Convert dynamic/plastic viscosity in Pa*s to poise (dyn*s/cm^2)."""
    return _as_num(np.asarray(eta_pa_s, dtype=float) / POISE_TO_PA_S)


def mobility_cgs_to_si(mobility_cm2_per_dyn_s: ArrayLike):
    """Convert Bingham mobility in cm^2/(dyn*s) to (Pa*s)^-1."""
    return _as_num(np.asarray(mobility_cm2_per_dyn_s, dtype=float) * MOBILITY_CGS_TO_SI)


def mobility_si_to_cgs(mobility_per_pa_s: ArrayLike):
    """Convert Bingham mobility in (Pa*s)^-1 to cm^2/(dyn*s)."""
    return _as_num(np.asarray(mobility_per_pa_s, dtype=float) / MOBILITY_CGS_TO_SI)


def cm3_s_to_m3_s(q_cm3_per_s: ArrayLike):
    """Convert volumetric flow rate in cm^3/s to m^3/s."""
    return _as_num(np.asarray(q_cm3_per_s, dtype=float) * CM3_S_TO_M3_S)


def m3_s_to_cm3_s(q_m3_per_s: ArrayLike):
    """Convert volumetric flow rate in m^3/s to cm^3/s."""
    return _as_num(np.asarray(q_m3_per_s, dtype=float) / CM3_S_TO_M3_S)
