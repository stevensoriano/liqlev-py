"""Saturation properties in the units of the report.

Hydrogen uses the five curve fits printed in the report listing (p. B-6).
Every other fluid, or hydrogen on request, uses a table built with CoolProp.
"""

from __future__ import annotations

from functools import lru_cache
from typing import NamedTuple

import numpy as np
from CoolProp.CoolProp import PropsSI
from numba import njit

PSI_TO_PA = 6894.757293168361
KG_M3_TO_LBM_FT3 = 0.45359237**-1 * 0.3048**3
J_KG_TO_BTU_LBM = 1.0 / 2326.0
J_KGK_TO_BTU_LBMR = 1.0 / 4186.8
PROPERTY_MODELS = ("auto", "report", "coolprop")


class PropertyError(ValueError):
    """Raised when saturation properties cannot be supplied for a case."""


class SaturationTable(NamedTuple):
    """Saturation properties at increasing temperature."""

    temperature_R: np.ndarray
    liquid_density: np.ndarray  # lbm/ft^3
    vapor_density: np.ndarray  # lbm/ft^3
    liquid_heat_capacity: np.ndarray  # Btu/(lbm R)
    latent_heat: np.ndarray  # Btu/lbm
    dpdt: np.ndarray  # psi/R


@njit(cache=True, error_model="numpy")
def hydrogen_report_properties(t: float) -> tuple[float, float, float, float, float]:
    """Return RHOL, RHOV, CS, HFG and DPDTS from the listing at t in R."""
    rhol = (
        1.709e-1 + 7.454e-1 * t - 4.421e-2 * t**2
        + 1.248e-3 * t**3 - 1.738e-5 * t**4 + 9.424e-8 * t**5
    )
    rhov = (
        -2.511e-1 + 4.294e-2 * t - 2.860e-3 * t**2
        + 9.159e-5 * t**3 - 1.422e-6 * t**4 + 1.001e-8 * t**5
    )
    cs = 0.078 * (t - 34.0) + 2.12
    hfg = -2.0 * (t - 34.0) + 194.5
    dpdts = 2.49 - 0.22 * t + 0.00407 * t**2 + 0.0000522 * t**3
    return rhol, rhov, cs, hfg, dpdts


def uses_report_fits(fluid: str, property_model: str) -> bool:
    """Decide whether a case uses the hydrogen fits printed in the report."""
    if property_model not in PROPERTY_MODELS:
        raise PropertyError(f"property_model must be one of {PROPERTY_MODELS}")
    is_hydrogen = fluid.lower() == "hydrogen"
    if property_model == "report" and not is_hydrogen:
        raise PropertyError("the report gives property fits for hydrogen only")
    return is_hydrogen and property_model != "coolprop"


@lru_cache(maxsize=256)
def saturation_temperature(fluid: str, pressure_psia: float) -> float:
    """Return the CoolProp saturation temperature in R."""
    try:
        kelvin = PropsSI("T", "P", pressure_psia * PSI_TO_PA, "Q", 0, fluid)
    except ValueError as exc:
        raise PropertyError(
            f"no saturation temperature for {fluid} at {pressure_psia:g} psia"
        ) from exc
    return float(kelvin * 1.8)


@lru_cache(maxsize=64)
def saturation_table(
    fluid: str,
    t_low_R: float,
    t_high_R: float,
    points: int = 400,
) -> SaturationTable:
    """Build a CoolProp saturation table from t_low_R to t_high_R."""
    if not t_low_R < t_high_R or points < 3:
        raise PropertyError("the table needs t_low_R < t_high_R and 3 or more points")
    t = np.linspace(t_low_R, t_high_R, points)
    kelvin = t / 1.8
    dt = 1.0e-3
    try:
        rhol = PropsSI("Dmass", "T", kelvin, "Q", 0, fluid)
        rhov = PropsSI("Dmass", "T", kelvin, "Q", 1, fluid)
        cs = PropsSI("Cpmass", "T", kelvin, "Q", 0, fluid)
        hfg = PropsSI("Hmass", "T", kelvin, "Q", 1, fluid) - PropsSI(
            "Hmass", "T", kelvin, "Q", 0, fluid
        )
        slope = (
            PropsSI("P", "T", kelvin + dt, "Q", 0, fluid)
            - PropsSI("P", "T", kelvin - dt, "Q", 0, fluid)
        ) / (2.0 * dt)
    except ValueError as exc:
        raise PropertyError(
            f"no saturation table for {fluid} from {t_low_R:.2f} to {t_high_R:.2f} R"
        ) from exc
    table = SaturationTable(
        t,
        rhol * KG_M3_TO_LBM_FT3,
        rhov * KG_M3_TO_LBM_FT3,
        cs * J_KGK_TO_BTU_LBMR,
        hfg * J_KG_TO_BTU_LBM,
        slope / PSI_TO_PA / 1.8,
    )
    for name, values in zip(table._fields[1:], table[1:]):
        if not np.all(np.isfinite(values)) or np.any(values <= 0.0):
            raise PropertyError(f"{fluid} {name} is not finite and positive")
    return table


def table_for_case(
    fluid: str, p_low_psia: float, p_high_psia: float, t_initial_R: float
) -> SaturationTable:
    """Build a table that covers a vent-down, with a 2 K margin where possible."""
    try:
        t_min = PropsSI("Tmin", fluid) * 1.8 + 1.0e-2
        t_max = PropsSI("Tcrit", fluid) * 1.8 - 0.5
    except ValueError as exc:
        raise PropertyError(f"CoolProp does not know the fluid {fluid!r}") from exc
    ends = (
        saturation_temperature(fluid, p_low_psia),
        saturation_temperature(fluid, p_high_psia),
        t_initial_R,
    )
    if not t_min <= min(ends) <= max(ends) <= t_max:
        raise PropertyError(f"the case leaves the saturation range of {fluid}")
    return saturation_table(
        fluid, max(min(ends) - 3.6, t_min), min(max(ends) + 3.6, t_max)
    )


def liquid_density(fluid: str, property_model: str, t_R: float) -> float:
    """Return the saturated-liquid density in lbm/ft^3."""
    if uses_report_fits(fluid, property_model):
        return float(hydrogen_report_properties(t_R)[0])
    try:
        return float(PropsSI("Dmass", "T", t_R / 1.8, "Q", 0, fluid) * KG_M3_TO_LBM_FT3)
    except ValueError as exc:
        raise PropertyError(f"no liquid density for {fluid} at {t_R:g} R") from exc
