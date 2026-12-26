"""Transient LIQLEV solver.

The time step follows the program listing in Appendix B of NASA CR-109847.
Two boundary-layer solutions share that time step:

* a plain cylinder uses the series and constants of the listing;
* a :class:`~liqlev.geometry.TankGeometry` integrates the same film equation
  (Eqs. 4-22 and 4-26) numerically over the local area and perimeter.
"""

from __future__ import annotations

import math
import warnings
from dataclasses import dataclass

import numpy as np
import pandas as pd
from numba import njit

from .case import TankCase, sample_schedule
from .constants import (
    BALANCE_TOLERANCE,
    FT_PER_M,
    ITERATION_LIMIT,
    K1_GRAVITY,
    K1_LEADING,
    LBM_PER_KG,
    OUTFLOW_FACTOR,
    PSI_PER_KPA,
    RANKINE_PER_KELVIN,
    REPORT_PI,
    REPORT_PI_OVER_4,
    SERIES_TERMS,
)
from .geometry import area_at, boundary_layer, height_at, volume_at
from .properties import (
    hydrogen_report_properties,
    liquid_density,
    table_for_case,
    uses_report_fits,
)

# Values of the "status" column
CONVERGED = 0
ITERATION_LIMIT_REACHED = 1
LAYER_SOLUTION_FAILED = 2
TANK_FULL = 3

COLUMNS = (
    "time_s",
    "pressure_psia",
    "temperature_R",
    "liquid_mass_lbm",
    "ullage_mass_lbm",
    "height_ft",
    "height_rate_ft_s",
    "height_change_ft",
    "level_rise",
    "pressure_rate_psi_s",
    "pressure_change_psi",
    "epsilon",
    "beta",
    "layer_volume_ft3",
    "layer_thickness_ft",
    "k3",
    "vent_rate_lbm_s",
    "k1",
    "k2",
    "k2_over_k1",
    "layer_mass_lbm",
    "layer_outflow_lbm",
    "ullage_mass_from_volume_lbm",
    "iterations",
    "gravity_g",
    "balance_residual",
    "status",
)


class LiqlevWarning(RuntimeWarning):
    """A run finished, but one or more steps need attention."""


@njit(cache=True, error_model="numpy")
def layer_k1(
    lateral_spacing: float,
    vertical_spacing: float,
    gravity_g: float,
    liquid_density: float,
    vapor_density: float,
) -> float:
    """AK1 of the listing in ft^(1/2)/s. gravity_g is in multiples of standard gravity."""
    return K1_LEADING * math.sqrt(
        K1_GRAVITY
        * (1.0 + lateral_spacing)
        * (1.0 + vertical_spacing)
        * gravity_g
        * (liquid_density - vapor_density)
        / liquid_density
    )


@njit(cache=True, error_model="numpy")
def series_sums(delta: float, diameter: float) -> tuple[float, float]:
    """Return K3*Z and K3*V_BL for a film of thickness delta at height Z.

    These are Eqs. 4-36 and 4-38 with the coefficients printed in the listing
    (statements 2100 and 2600), which differ from the text of the report. See
    docs/theory.md.
    """
    height_sum = 0.0
    volume_sum = 0.0
    for n in range(1, SERIES_TERMS + 1):
        height_sum += 4.0 ** (n - 1) * delta ** (n + 0.5) / diameter**n / (2.0**n + 1.0)
        volume_sum += (2.0 * n + 1.0) * delta ** (n + 1.5) / (n + 1.5) / diameter ** (n - 1)
    return 8.0 * height_sum, REPORT_PI * volume_sum


@njit(cache=True, error_model="numpy")
def _next_trial(low, f_low, high, f_high):
    """Secant point inside a bracket, or the midpoint if that falls outside."""
    trial = high - f_high * (high - low) / (f_high - f_low)
    return trial if low < trial < high else 0.5 * (low + high)


@njit(cache=True, error_model="numpy")
def _solve_series(k1, k2, dt, z1, volume1, mass1, dmass, rhol, diameter, section):
    """Close the vapor balance of the listing for a plain cylinder.

    The listing iterates on K3 and finds the film thickness inside that loop.
    Here x = delta**1.5 is the unknown. For a given thickness the height, the
    layer volume and K3 follow directly, because V_BL/Z = K3*V_BL / (K3*Z) and
        Z = z1 + (V_BL - V_BL1 + dmass/rhol)/section
    are linear in V_BL. The equations and constants are those of the listing.
    Returns layer volume, thickness, K3, iterations, residual and status.
    """
    source = k2 * mass1 * dt / rhol
    base_height = z1 + (dmass / rhol - volume1) / section
    low, f_low = 0.0, -source - volume1
    high, f_high = 0.0, 0.0
    x_max = (0.25 * diameter) ** 1.5
    volume2 = delta = k3 = 0.0
    residual = np.inf
    trial = x_max
    side = 0
    for count in range(1, ITERATION_LIMIT + 1):
        delta = trial ** (2.0 / 3.0)
        height_sum, volume_sum = series_sums(delta, diameter)
        ratio = volume_sum / height_sum
        z2 = base_height / (1.0 - ratio / section)
        volume2 = ratio * z2
        k3 = height_sum / z2
        outflow = OUTFLOW_FACTOR * k1 * diameter * trial * dt
        f = volume2 - volume1 - source + outflow
        if count == 1 and not f > 0.0:
            # The film would have to be thicker than a quarter of the diameter.
            return volume1, 0.0, 0.0, count, np.inf, LAYER_SOLUTION_FAILED
        residual = abs(f) / (source + outflow)
        if residual <= BALANCE_TOLERANCE:
            return volume2, delta, k3, count, residual, CONVERGED
        # Regula falsi with the Illinois weighting, so neither end can stick
        if f > 0.0:
            high, f_high = trial, f
            if side == 1:
                f_low *= 0.5
            side = 1
        else:
            low, f_low = trial, f
            if side == -1:
                f_high *= 0.5
            side = -1
        trial = _next_trial(low, f_low, high, f_high)
    return volume2, delta, k3, ITERATION_LIMIT, residual, ITERATION_LIMIT_REACHED


@njit(cache=True, error_model="numpy")
def _solve_profile(k1, k2, previous_k3, dt, top, volume1, mass1, rhol, height, area, volume):
    """Close the same vapor balance for a tabulated tank, with K3 as the unknown."""
    source = k2 * mass1 * dt / rhol
    low, f_low = 0.0, -source - volume1
    high, f_high = np.inf, 0.0
    trial = previous_k3 if previous_k3 > 0.0 else k2 / k1
    volume2 = delta = q = 0.0
    residual = np.inf
    side = 0
    for count in range(1, ITERATION_LIMIT + 1):
        delta, volume2, q = boundary_layer(trial, top, height, area, volume)
        outflow = k1 * q * dt
        f = volume2 - volume1 - source + outflow
        if not math.isfinite(f):
            return volume1, 0.0, 0.0, count, np.inf, LAYER_SOLUTION_FAILED, 0.0
        residual = abs(f) / (source + outflow)
        if residual <= BALANCE_TOLERANCE:
            return volume2, delta, trial, count, residual, CONVERGED, q
        if f > 0.0:
            high, f_high = trial, f
            if side == 1:
                f_low *= 0.5
            side = 1
        else:
            low, f_low = trial, f
            if side == -1:
                f_high *= 0.5
            side = -1
        trial = 2.0 * low if math.isinf(high) else _next_trial(low, f_low, high, f_high)
    if math.isinf(high):
        # The film is at its largest everywhere and still cannot pass the vapor.
        return volume1, 0.0, 0.0, ITERATION_LIMIT, residual, LAYER_SOLUTION_FAILED, 0.0
    return volume2, delta, trial, ITERATION_LIMIT, residual, ITERATION_LIMIT_REACHED, q


@njit(cache=True, error_model="numpy")
def _march(
    t0, dt_nominal, t_end, p_final, p0, temperature0, h0, m0, tank_volume,
    vent, epsilon, spacing_l, spacing_v, gravity,
    report_fits, table_t, table_rhol, table_rhov, table_cs, table_hfg, table_dpdt,
    diameter, geom_h, geom_a, geom_v, geom_w,
):
    steps = len(vent)
    out = np.empty((steps, 27))
    profile = diameter <= 0.0
    section = REPORT_PI_OVER_4 * diameter * diameter
    p1, t1, h1, m1 = p0, temperature0, h0, m0
    layer1 = rate = k3 = ullage1 = 0.0
    time1 = t0
    done = 0
    for step in range(steps):
        time2 = t_end if step == steps - 1 else t0 + (step + 1) * dt_nominal
        dt = t_end - time1 if step == steps - 1 else dt_nominal

        if report_fits:
            rhol, rhov, cs, hfg, dpdts = hydrogen_report_properties(t1)
        else:
            rhol = np.interp(t1, table_t, table_rhol)
            rhov = np.interp(t1, table_t, table_rhov)
            cs = np.interp(t1, table_t, table_cs)
            hfg = np.interp(t1, table_t, table_hfg)
            dpdts = np.interp(t1, table_t, table_dpdt)
        if step == 0:
            ullage1 = (tank_volume - m1 / rhol) * rhov

        # Depressurization, Eq. 4-45, and flash evaporation
        dtdps = 1.0 / dpdts
        dpdt = -vent[step] / (m1 * cs * dtdps / hfg + ullage1 * (1.0 / p1 - dtdps / t1))
        dp = dpdt * dt
        p2 = p1 + dp
        t2 = t1 + dtdps * dp
        dmass = m1 * cs * (t2 - t1) / hfg
        m2 = m1 + dmass

        # Fraction of the vapor that forms at the wall, Eq. 4-25 or a schedule
        eps = epsilon[step]
        if eps < 0.0:
            if profile:
                wall = np.interp(h1, geom_h, geom_w)
                eps = wall / (wall + area_at(h1, geom_h, geom_a, geom_v))
            else:
                wall = REPORT_PI * diameter * h1
                eps = wall / (wall + section)

        k1 = layer_k1(spacing_l[step], spacing_v[step], gravity[step], rhol, rhov)
        k2 = -eps * cs * rhol * dtdps * dpdt / rhov / hfg
        if profile:
            top = min(max(h1 + rate * dt, geom_h[1]), geom_h[-1])
            layer2, delta, k3, count, residual, status, q = _solve_profile(
                k1, k2, k3, dt, top, layer1, m1, rhol, geom_h, geom_a, geom_v
            )
            outflow = k1 * q * dt * rhov
        else:
            layer2, delta, k3, count, residual, status = _solve_series(
                k1, k2, dt, h1, layer1, m1, dmass, rhol, diameter, section
            )
            outflow = OUTFLOW_FACTOR * k1 * diameter * delta**1.5 * dt * rhov

        # Liquid level, Eq. 4-42 with the evaporated liquid volume included
        if status == LAYER_SOLUTION_FAILED:
            h2 = h1
        else:
            change = (layer2 - layer1) + dmass / rhol
            if profile:
                filled = volume_at(h1, geom_h, geom_a, geom_v) + change
                h2 = height_at(filled, geom_h, geom_a, geom_v)
                if filled >= geom_v[-1]:
                    status = TANK_FULL
            else:
                h2 = h1 + change / section
                if h2 * section >= tank_volume:
                    status = TANK_FULL
        rate = (h2 - h1) / dt
        ullage2 = ullage1 - (1.0 - eps) * dmass - vent[step] * dt + outflow

        row = out[step]
        row[0] = time2
        row[1] = p2
        row[2] = t2
        row[3] = m2
        row[4] = ullage2
        row[5] = h2
        row[6] = rate
        row[7] = h2 - h1
        row[8] = (h2 - h0) / h0
        row[9] = dpdt
        row[10] = dp
        row[11] = eps
        row[12] = layer2 * rhov / m0 / (1.0 - math.exp(-cs * (temperature0 - t2) / hfg))
        row[13] = layer2
        row[14] = delta
        row[15] = k3
        row[16] = vent[step]
        row[17] = k1
        row[18] = k2
        row[19] = k2 / k1
        row[20] = layer2 * rhov
        row[21] = outflow
        row[22] = (tank_volume - m2 / rhol - layer2) * rhov
        row[23] = count
        row[24] = gravity[step]
        row[25] = residual
        row[26] = status
        done = step + 1

        if status >= LAYER_SOLUTION_FAILED or p2 <= p_final:
            break
        p1, t1, h1, m1 = p2, t2, h2, m2
        time1, ullage1, layer1 = time2, ullage2, layer2
    return out[:done]


@dataclass(frozen=True, eq=False)
class Result:
    """History of one run with a short summary."""

    case: TankCase
    history: pd.DataFrame

    @property
    def stop_reason(self) -> str:
        """final_pressure, end_time, tank_full or layer_solution_failed."""
        last = self.history.iloc[-1]
        if last["status"] == LAYER_SOLUTION_FAILED:
            return "layer_solution_failed"
        if last["status"] == TANK_FULL:
            return "tank_full"
        return "final_pressure" if last["pressure_psia"] <= self.case.p_final_psia else "end_time"

    @property
    def peak_level_rise(self) -> float:
        """Largest (h - h0)/h0, not less than the starting value of zero."""
        return max(0.0, float(self.history["level_rise"].max()))

    @property
    def peak_height_ft(self) -> float:
        return max(self.case.liquid_height_ft, float(self.history["height_ft"].max()))

    @property
    def time_of_peak_s(self) -> float:
        if self.peak_level_rise == 0.0:
            return self.case.start_time_s
        return float(self.history.loc[self.history["level_rise"].idxmax(), "time_s"])

    @property
    def unconverged_steps(self) -> int:
        """Steps whose vapor balance misses the tolerance."""
        return int((~(self.history["balance_residual"] <= BALANCE_TOLERANCE)).sum())

    def summary(self) -> dict[str, float | int | str]:
        last = self.history.iloc[-1]
        return {
            "peak_level_rise": self.peak_level_rise,
            "peak_height_ft": self.peak_height_ft,
            "time_of_peak_s": self.time_of_peak_s,
            "final_time_s": float(last["time_s"]),
            "final_pressure_psia": float(last["pressure_psia"]),
            "stop_reason": self.stop_reason,
            "steps": len(self.history),
            "unconverged_steps": self.unconverged_steps,
        }


def step_count(start: float, end: float, dt: float) -> int:
    """Number of steps to the end time; the last one may be shorter."""
    return max(1, math.ceil((end - start) / dt - 1.0e-9))


def simulate(case: TankCase) -> Result:
    """Run one case until the final pressure, the end time or a stop condition."""
    start, end, dt = float(case.start_time_s), float(case.end_time_s), float(case.time_step_s)
    steps = step_count(start, end, dt)
    edges = start + dt * np.arange(steps + 1, dtype=np.float64)
    edges[-1] = end
    middle = 0.5 * (edges[:-1] + edges[1:])

    def sampled(name: str) -> np.ndarray:
        return sample_schedule(name, getattr(case, name), middle, start, end)

    vent = sampled("vent_rate_lbm_s")
    gravity = sampled("gravity_g")
    lateral = sampled("lateral_spacing")
    vertical = sampled("vertical_spacing")
    if case.epsilon is None:
        epsilon = np.full(steps, -1.0)
    else:
        epsilon = sampled("epsilon")
        if np.any(epsilon <= 0.0) or np.any(epsilon > 1.0):
            raise ValueError("epsilon must be above 0 and at most 1 at every step midpoint")
    if np.any(vent <= 0.0):
        raise ValueError("vent_rate_lbm_s must be positive at every step midpoint")
    if np.any(gravity <= 0.0):
        raise ValueError("gravity_g must be positive at every step midpoint")
    if np.any(lateral <= -1.0) or np.any(vertical <= -1.0):
        raise ValueError("bubble spacings must be above -1")

    t_initial = float(case.initial_temperature_R)
    report_fits = uses_report_fits(case.fluid, case.property_model)
    if report_fits:
        table = tuple(np.zeros(2) for _ in range(6))
    else:
        table = table_for_case(
            case.fluid, float(case.p_final_psia), float(case.p_initial_psia), t_initial
        )
    mass = float(case.initial_liquid_mass_lbm)
    tank = case.geometry
    if tank is None:
        diameter, tank_volume = float(case.diameter_ft), float(case.tank_volume_ft3)
        arrays = tuple(np.zeros(2) for _ in range(4))
    else:
        diameter, tank_volume = 0.0, tank.total_volume_ft3
        arrays = (tank.height_ft, tank.area_ft2, tank.volume_ft3, tank.wall_area_ft2)
    if mass / liquid_density(case.fluid, case.property_model, t_initial) >= tank_volume:
        raise ValueError("the liquid mass does not fit in the tank")

    rows = _march(
        start, dt, end, float(case.p_final_psia), float(case.p_initial_psia), t_initial,
        float(case.liquid_height_ft), mass, tank_volume,
        vent, epsilon, lateral, vertical, gravity,
        report_fits, *table, diameter, *arrays,
    )
    if rows[-1, 1] <= 0.0:
        raise ValueError("one step empties the ullage; use a smaller time_step_s or vent rate")
    history = pd.DataFrame(rows, columns=list(COLUMNS))
    history[["iterations", "status"]] = history[["iterations", "status"]].astype(int)
    result = Result(case, history)
    if result.stop_reason == "layer_solution_failed":
        warnings.warn(
            f"the boundary-layer solution failed at {history['time_s'].iloc[-1]:g} s; "
            "the run stopped there with the level held",
            LiqlevWarning,
            stacklevel=2,
        )
    elif result.unconverged_steps:
        warnings.warn(
            f"{result.unconverged_steps} of {len(history)} steps miss the vapor-balance "
            "tolerance; see the balance_residual column",
            LiqlevWarning,
            stacklevel=2,
        )
    return result


_SI_COLUMNS = {
    "pressure_psia": ("pressure_kPa", 1.0 / PSI_PER_KPA),
    "temperature_R": ("temperature_K", 1.0 / RANKINE_PER_KELVIN),
    "liquid_mass_lbm": ("liquid_mass_kg", 1.0 / LBM_PER_KG),
    "ullage_mass_lbm": ("ullage_mass_kg", 1.0 / LBM_PER_KG),
    "height_ft": ("height_m", 1.0 / FT_PER_M),
    "height_rate_ft_s": ("height_rate_m_s", 1.0 / FT_PER_M),
    "height_change_ft": ("height_change_m", 1.0 / FT_PER_M),
    "pressure_rate_psi_s": ("pressure_rate_kPa_s", 1.0 / PSI_PER_KPA),
    "pressure_change_psi": ("pressure_change_kPa", 1.0 / PSI_PER_KPA),
    "layer_volume_ft3": ("layer_volume_m3", FT_PER_M**-3),
    "layer_thickness_ft": ("layer_thickness_m", 1.0 / FT_PER_M),
    "vent_rate_lbm_s": ("vent_rate_kg_s", 1.0 / LBM_PER_KG),
    "k1": ("k1_m0.5_s", FT_PER_M**-0.5),
    "k3": ("k3_m-0.5", FT_PER_M**0.5),
    "k2_over_k1": ("k2_over_k1_m-0.5", FT_PER_M**0.5),
    "layer_mass_lbm": ("layer_mass_kg", 1.0 / LBM_PER_KG),
    "layer_outflow_lbm": ("layer_outflow_kg", 1.0 / LBM_PER_KG),
    "ullage_mass_from_volume_lbm": ("ullage_mass_from_volume_kg", 1.0 / LBM_PER_KG),
}


def history_to_si(history: pd.DataFrame) -> pd.DataFrame:
    """Return a copy of a history in SI units with matching column names."""
    converted = history.copy()
    for name, (_, factor) in _SI_COLUMNS.items():
        converted[name] = converted[name] * factor
    return converted.rename(columns={name: new for name, (new, _) in _SI_COLUMNS.items()})
