"""Input description for one vent-down."""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
from typing import Any, Union

import numpy as np

from . import geometry as geo
from .constants import (
    FT_PER_M,
    LBM_PER_KG,
    PSI_PER_KPA,
    RANKINE_PER_KELVIN,
    REPORT_PI_OVER_4,
)
from .properties import liquid_density, saturation_temperature, uses_report_fits

Schedule = Union[float, tuple[Sequence[float], Sequence[float]]]
SHAPES = (
    "cylinder",
    "flat_cylinder",
    "sphere",
    "hemispherical_heads",
    "elliptical_heads",
)


@dataclass(frozen=True)
class TankCase:
    """One vent-down in the units of the report.

    A schedule is either a constant or a pair (times_s, values) that covers the
    whole run. Without ``geometry`` the tank is the plain cylinder of the report
    and needs ``diameter_ft`` and ``tank_volume_ft3``. With ``geometry`` those two
    must be left out.
    """

    liquid_height_ft: float
    p_initial_psia: float
    p_final_psia: float
    vent_rate_lbm_s: Schedule
    gravity_g: Schedule  # multiples of standard gravity, as GGO in the report
    end_time_s: float
    time_step_s: float
    diameter_ft: float | None = None
    tank_volume_ft3: float | None = None
    geometry: geo.TankGeometry | None = None
    liquid_mass_lbm: float | None = None  # default: saturated liquid to liquid_height_ft
    t_initial_R: float | None = None  # default: saturation temperature at p_initial_psia
    epsilon: Schedule | None = None  # default: wall area ratio, Eq. 4-25
    lateral_spacing: Schedule = 1.0
    vertical_spacing: Schedule = 1.0
    fluid: str = "Hydrogen"
    property_model: str = "auto"
    start_time_s: float = 0.0
    title: str = ""

    def __post_init__(self) -> None:
        for name in ("liquid_height_ft", "p_initial_psia", "p_final_psia", "time_step_s"):
            _check_positive(name, getattr(self, name))
        for name in ("diameter_ft", "tank_volume_ft3", "liquid_mass_lbm", "t_initial_R"):
            if getattr(self, name) is not None:
                _check_positive(name, getattr(self, name))
        if self.p_final_psia >= self.p_initial_psia:
            raise ValueError("p_final_psia must be below p_initial_psia")
        if not (np.isfinite(self.start_time_s) and np.isfinite(self.end_time_s)):
            raise ValueError("start_time_s and end_time_s must be finite")
        if self.end_time_s <= self.start_time_s:
            raise ValueError("end_time_s must be after start_time_s")
        uses_report_fits(self.fluid, self.property_model)
        if self.geometry is None:
            if self.diameter_ft is None or self.tank_volume_ft3 is None:
                raise ValueError("give diameter_ft and tank_volume_ft3, or geometry")
        elif self.diameter_ft is not None or self.tank_volume_ft3 is not None:
            raise ValueError("leave out diameter_ft and tank_volume_ft3 when geometry is given")
        if self.liquid_height_ft >= self.tank_height_ft:
            raise ValueError("liquid_height_ft must be below the top of the tank")

    @property
    def tank_height_ft(self) -> float:
        """Tank height; for the plain cylinder, volume divided by section area."""
        if self.geometry is not None:
            return self.geometry.total_height_ft
        return self.tank_volume_ft3 / (REPORT_PI_OVER_4 * self.diameter_ft**2)

    @property
    def initial_temperature_R(self) -> float:
        if self.t_initial_R is not None:
            return self.t_initial_R
        return saturation_temperature(self.fluid, self.p_initial_psia)

    @property
    def initial_liquid_mass_lbm(self) -> float:
        if self.liquid_mass_lbm is not None:
            return self.liquid_mass_lbm
        if self.geometry is not None:
            volume = self.geometry.volume(self.liquid_height_ft)
        else:
            volume = REPORT_PI_OVER_4 * self.diameter_ft**2 * self.liquid_height_ft
        return volume * liquid_density(
            self.fluid, self.property_model, self.initial_temperature_R
        )


def _check_positive(name: str, value: Any) -> None:
    if isinstance(value, bool) or not isinstance(value, (int, float, np.number)):
        raise ValueError(f"{name} must be a number")
    if not (np.isfinite(value) and value > 0.0):
        raise ValueError(f"{name} must be positive")


def sample_schedule(
    name: str, schedule: Schedule, times: np.ndarray, start: float, end: float
) -> np.ndarray:
    """Evaluate a schedule by straight-line interpolation at the given times."""
    if isinstance(schedule, (int, float, np.number)) and not isinstance(schedule, bool):
        values = np.full(len(times), float(schedule))
    else:
        try:
            table_t, table_v = (np.asarray(part, dtype=np.float64) for part in schedule)
        except (TypeError, ValueError) as exc:
            raise ValueError(f"{name} must be a number or (times, values)") from exc
        if table_t.ndim != 1 or table_t.shape != table_v.shape or len(table_t) < 2:
            raise ValueError(f"{name} needs equal-length times and values, 2 or more")
        if not (np.all(np.isfinite(table_t)) and np.all(np.isfinite(table_v))):
            raise ValueError(f"{name} must be finite")
        if np.any(np.diff(table_t) <= 0.0):
            raise ValueError(f"{name} times must increase")
        if table_t[0] > start or table_t[-1] < end:
            raise ValueError(f"{name} must cover the run from {start:g} to {end:g} s")
        values = np.interp(times, table_t, table_v)
    if not np.all(np.isfinite(values)):
        raise ValueError(f"{name} must be finite")
    return values


def build_case(
    *,
    diameter_ft: float,
    liquid_height_ft: float | None = None,
    tank_height_ft: float | None = None,
    fill_fraction: float | None = None,
    shape: str = "cylinder",
    head_aspect_ratio: float = 2.0,
    **inputs: Any,
) -> TankCase:
    """Build a case from a shape name and simple dimensions.

    Give two of ``liquid_height_ft``, ``tank_height_ft`` and ``fill_fraction``
    (fraction of the tank volume). A sphere takes its height from the diameter.
    Other keyword arguments go to :class:`TankCase`. ``shape="cylinder"`` uses
    the boundary-layer series printed in the report; every other shape uses the
    numerical film integration.
    """
    if shape not in SHAPES:
        raise ValueError(f"shape must be one of {SHAPES}")
    _check_positive("diameter_ft", diameter_ft)
    for name, value in (
        ("liquid_height_ft", liquid_height_ft),
        ("tank_height_ft", tank_height_ft),
    ):
        if value is not None:
            _check_positive(name, value)
    if fill_fraction is not None and not 0.0 < fill_fraction < 1.0:
        raise ValueError("fill_fraction must be between 0 and 1")
    if shape == "sphere":
        if tank_height_ft is not None:
            raise ValueError("a sphere takes its height from diameter_ft")
        tank_height_ft = diameter_ft
    given = [value is not None for value in (liquid_height_ft, tank_height_ft, fill_fraction)]
    if sum(given) != 2:
        raise ValueError(
            "give exactly two of liquid_height_ft, tank_height_ft and fill_fraction"
        )
    if tank_height_ft is None:
        if shape not in ("cylinder", "flat_cylinder"):
            raise ValueError(f"{shape} needs tank_height_ft")
        tank_height_ft = liquid_height_ft / fill_fraction

    if shape == "cylinder":
        if liquid_height_ft is None:
            liquid_height_ft = fill_fraction * tank_height_ft
        return TankCase(
            diameter_ft=diameter_ft,
            tank_volume_ft3=REPORT_PI_OVER_4 * diameter_ft**2 * tank_height_ft,
            liquid_height_ft=liquid_height_ft,
            **inputs,
        )
    if shape == "flat_cylinder":
        tank = geo.cylinder(diameter_ft, tank_height_ft)
    elif shape == "sphere":
        tank = geo.sphere(diameter_ft)
    elif shape == "hemispherical_heads":
        tank = geo.hemispherical_heads(diameter_ft, tank_height_ft)
    else:
        tank = geo.elliptical_heads(diameter_ft, tank_height_ft, head_aspect_ratio)
    if liquid_height_ft is None:
        liquid_height_ft = tank.height(fill_fraction * tank.total_volume_ft3)
    return TankCase(geometry=tank, liquid_height_ft=liquid_height_ft, **inputs)


# SI name -> (report-unit name, factor)
_SI_NAMES = {
    "diameter_m": ("diameter_ft", FT_PER_M),
    "liquid_height_m": ("liquid_height_ft", FT_PER_M),
    "tank_height_m": ("tank_height_ft", FT_PER_M),
    "p_initial_kPa": ("p_initial_psia", PSI_PER_KPA),
    "p_final_kPa": ("p_final_psia", PSI_PER_KPA),
    "t_initial_K": ("t_initial_R", RANKINE_PER_KELVIN),
    "liquid_mass_kg": ("liquid_mass_lbm", LBM_PER_KG),
    "vent_rate_kg_s": ("vent_rate_lbm_s", LBM_PER_KG),
}


def from_si(inputs: dict[str, Any]) -> dict[str, Any]:
    """Rename and convert SI inputs. Names already in report units pass through."""
    converted: dict[str, Any] = {}
    for name, value in inputs.items():
        target, factor = _SI_NAMES.get(name, (name, None))
        if target in converted:
            raise ValueError(f"{target} is given twice")
        if factor is not None and value is not None:
            if isinstance(value, (list, tuple)) and len(value) == 2 and np.ndim(value[0]) == 1:
                value = (value[0], [factor * item for item in value[1]])
            elif np.ndim(value) == 1:
                value = [factor * item for item in value]
            else:
                value = factor * value
        converted[target] = value
    return converted
