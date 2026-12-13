"""Centenary computational rheology package for Herschel & Bulkley (1926).

Core imports require only ``numpy`` and ``scipy``; ``hb1926.plotting`` is loaded
lazily on attribute access so ``import hb1926`` never imports ``matplotlib``.
"""
from __future__ import annotations

import importlib
from typing import Any

from .capillary import (
    apparent_viscosity_poise,
    apparent_wall_shear_rate,
    bingham_high_pressure_fit,
    bingham_number,
    buckingham_reiner_flow,
    buckingham_reiner_tangent_ratio,
    dryden_power_law_parameters,
    effective_pressure_gf_cm2,
    fit_hb1926_loglog,
    fit_herschel_bulkley_capillary,
    hb1926_empirical_flow,
    hb1926_empirical_I,
    herschel_bulkley_capillary_flow,
    herschel_bulkley_capillary_flow_numerical,
    herschel_bulkley_pressure_for_flow,
    herschel_bulkley_velocity_profile,
    instrument_constants,
    papanastasiou_capillary_profile,
    wall_shear_stress_dyn_cm2,
    wall_shear_stress_pa,
    weissenberg_rabinowitsch_shear_rate,
)
from .data import (
    CSV_FILES,
    data_path,
    load_records,
    load_table1,
    load_table2,
    load_table3,
    load_table4,
    load_viscometers,
)
from .units import (
    CM3_S_TO_M3_S,
    DYN_CM2_TO_PA,
    G_HB1926,
    G_STD,
    MOBILITY_CGS_TO_SI,
    POISE_TO_PA_S,
    cm3_s_to_m3_s,
    dyn_cm2_to_gf_cm2,
    dyn_cm2_to_pa,
    gf_cm2_to_dyn_cm2,
    gf_cm2_to_pa,
    m3_s_to_cm3_s,
    mobility_cgs_to_si,
    mobility_si_to_cgs,
    pa_s_to_poise,
    pa_to_dyn_cm2,
    pa_to_gf_cm2,
    poise_to_pa_s,
)

__version__ = "1.1.0"

__all__ = [
    "__version__",
    "CM3_S_TO_M3_S",
    "CSV_FILES",
    "DYN_CM2_TO_PA",
    "G_HB1926",
    "G_STD",
    "MOBILITY_CGS_TO_SI",
    "POISE_TO_PA_S",
    "apparent_viscosity_poise",
    "apparent_wall_shear_rate",
    "bingham_high_pressure_fit",
    "bingham_number",
    "buckingham_reiner_flow",
    "buckingham_reiner_tangent_ratio",
    "cm3_s_to_m3_s",
    "data_path",
    "dryden_power_law_parameters",
    "dyn_cm2_to_gf_cm2",
    "dyn_cm2_to_pa",
    "effective_pressure_gf_cm2",
    "fit_hb1926_loglog",
    "fit_herschel_bulkley_capillary",
    "gf_cm2_to_dyn_cm2",
    "gf_cm2_to_pa",
    "hb1926_empirical_I",
    "hb1926_empirical_flow",
    "herschel_bulkley_capillary_flow",
    "herschel_bulkley_capillary_flow_numerical",
    "herschel_bulkley_pressure_for_flow",
    "herschel_bulkley_velocity_profile",
    "instrument_constants",
    "load_records",
    "load_table1",
    "load_table2",
    "load_table3",
    "load_table4",
    "load_viscometers",
    "m3_s_to_cm3_s",
    "mobility_cgs_to_si",
    "mobility_si_to_cgs",
    "pa_s_to_poise",
    "pa_to_dyn_cm2",
    "pa_to_gf_cm2",
    "papanastasiou_capillary_profile",
    "plotting",
    "poise_to_pa_s",
    "wall_shear_stress_dyn_cm2",
    "wall_shear_stress_pa",
    "weissenberg_rabinowitsch_shear_rate",
]


def __getattr__(name: str) -> Any:
    if name == "plotting":
        return importlib.import_module(".plotting", __name__)
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
