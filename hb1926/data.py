"""Primary-source CSV dataset loaders for Herschel & Bulkley (1926).

All loaders operate purely on Python's standard library ``csv`` and ``numpy`` so
that ``import hb1926`` and ``hb1926.data`` work inside a minimal NumPy/SciPy
wheel without ``pandas``. Passing ``as_dataframe=True`` returns a
``pandas.DataFrame`` when ``pandas`` is installed.
"""
from __future__ import annotations

import csv
import pathlib
from typing import Any

PKG_DATA_DIR = pathlib.Path(__file__).resolve().parent / "_data"
REPO_DATA_DIR = pathlib.Path(__file__).resolve().parents[1] / "data"

CSV_FILES: dict[str, str] = {
    "table1": "table1_relative_time_of_flow.csv",
    "table2": "table2_viscometers.csv",
    "table3": "table3_flow_pressure.csv",
    "table4": "table4_constants.csv",
    "fig1_dotted": "fig1_van_rossem_dotted_curves_DIGITISED.csv",
    "fig2_ostwald": "fig2_ostwald_flow_pressure_DIGITISED.csv",
    "fig4_yield": "fig4_yield_shear_value_DIGITISED.csv",
    "fig5_stiffness": "fig5_stiffness_mobility_DIGITISED.csv",
}

_FLOAT_COLS: set[str] = {
    "rubber_pct",
    "relative_time_of_flow",
    "d_cm",
    "l_cm",
    "Q_cm3",
    "d4_over_l_cm3_printed",
    "conc_pct",
    "P_g_per_cm2",
    "q_cm3_per_s",
    "n",
    "I",
    "K_g_per_cm2",
    "f_dyn_per_cm2",
    "value",
}


def data_path(key: str) -> pathlib.Path:
    """Resolve the path to a primary or digitised CSV file by short key or filename."""
    fname = CSV_FILES.get(key, key)
    repo_candidate = REPO_DATA_DIR / fname
    if repo_candidate.is_file():
        return repo_candidate
    pkg_candidate = PKG_DATA_DIR / fname
    if pkg_candidate.is_file():
        return pkg_candidate
    raise FileNotFoundError(f"Dataset {fname!r} not found in {REPO_DATA_DIR} or {PKG_DATA_DIR}.")


def load_records(key: str, *, as_dataframe: bool = False) -> Any:
    """Load a dataset as a list of typed dictionaries (or a pandas DataFrame)."""
    path = data_path(key)
    rows: list[dict[str, Any]] = []
    with path.open("r", encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh)
        for raw in reader:
            parsed: dict[str, Any] = {}
            for k, v in raw.items():
                if k in _FLOAT_COLS:
                    parsed[k] = float(v)
                else:
                    parsed[k] = v
            rows.append(parsed)
    if as_dataframe:
        import pandas as pd

        return pd.DataFrame(rows)
    return rows


def load_table1(*, as_dataframe: bool = False) -> Any:
    """Load Table I (relative times of flow vs rubber concentration, 31 rows)."""
    return load_records("table1", as_dataframe=as_dataframe)


def load_table2(*, as_dataframe: bool = False) -> Any:
    """Load Table II / ASTM Table I (dimensions of the four viscometers, 4 rows)."""
    return load_records("table2", as_dataframe=as_dataframe)


def load_table3(*, as_dataframe: bool = False) -> Any:
    """Load Table III (Bingham No. 3 and No. 2 flow-pressure measurements, 113 rows)."""
    return load_records("table3", as_dataframe=as_dataframe)


def load_table4(*, as_dataframe: bool = False) -> Any:
    """Load Table IV (fitted exponent n, constant I, and initial pressure K, 22 rows)."""
    return load_records("table4", as_dataframe=as_dataframe)


def load_viscometers() -> dict[str, dict[str, Any]]:
    """Return Table II indexed by viscometer code ('O1', 'O2', 'B3', 'B2')."""
    out: dict[str, dict[str, Any]] = {}
    for row in load_table2(as_dataframe=False):
        v = str(row["viscometer"])
        r = dict(row)
        r["d4_over_l_cm3_exact"] = (float(r["d_cm"]) ** 4) / float(r["l_cm"])
        r["L_over_d"] = float(r["l_cm"]) / float(r["d_cm"])
        out[v] = r
    return out
