import os
import subprocess
import sys

import numpy as np
import pytest

from liqlev import LiqlevWarning, TankCase, build_case, from_si, history_to_si, simulate
from liqlev.solver import COLUMNS


def test_history(small_tank):
    history = simulate(build_case(**small_tank)).history
    assert tuple(history.columns) == COLUMNS
    assert np.isfinite(history.to_numpy()).all()
    assert np.all(np.diff(history["pressure_psia"]) < 0.0)
    assert np.all(np.diff(history["liquid_mass_lbm"]) < 0.0)


@pytest.mark.parametrize("fluid", ["Nitrogen", "Methane", "Hydrogen"])
def test_coolprop_fluids(small_tank, fluid):
    result = simulate(build_case(fluid=fluid, property_model="coolprop", **small_tank))
    assert result.unconverged_steps == 0
    assert result.peak_level_rise > 0.0


def test_schedules(small_tank):
    constant = simulate(build_case(**small_tank))
    small_tank["vent_rate_lbm_s"] = ([0.0, 600.0], [0.5, 0.5])
    small_tank["gravity_g"] = ([0.0, 600.0], [1.0e-3, 1.0e-3])
    assert simulate(build_case(**small_tank)).peak_level_rise == pytest.approx(
        constant.peak_level_rise, rel=1.0e-12
    )
    small_tank["vent_rate_lbm_s"] = ([0.0, 60.0], [0.5, 0.5])
    with pytest.raises(ValueError, match="must cover the run"):
        simulate(build_case(**small_tank))


def test_last_step_is_shortened(small_tank):
    small_tank["end_time_s"] = 5.0
    assert simulate(build_case(**small_tank)).history["time_s"].tolist() == [2.0, 4.0, 5.0]


def test_tank_full_stops_the_run(small_tank):
    small_tank["tank_height_ft"] = 10.5
    result = simulate(build_case(**small_tank))
    assert result.stop_reason == "tank_full"
    assert result.peak_height_ft >= 10.5


def test_layer_failure_is_reported():
    """At almost no gravity the vapor needs a film wider than the tank."""
    case = build_case(
        diameter_ft=0.5, liquid_height_ft=1.0, tank_height_ft=2.0, fluid="Nitrogen",
        p_initial_psia=20.0, p_final_psia=15.0, vent_rate_lbm_s=0.001, gravity_g=1.0e-9,
        time_step_s=1.0, end_time_s=600.0,
    )
    with pytest.warns(LiqlevWarning, match="boundary-layer solution failed"):
        result = simulate(case)
    assert result.stop_reason == "layer_solution_failed"
    assert result.unconverged_steps == 1


@pytest.mark.filterwarnings("ignore")
def test_every_search_ends(small_tank):
    """Extreme inputs finish or raise ValueError; none may loop forever."""
    del small_tank["tank_height_ft"]
    for diameter in (0.2, 30.0):
        for vent in (1.0e-6, 1.0, 1.0e3):
            for gravity in (1.0e-12, 1.0, 1.0e6):
                for shape in ("cylinder", "flat_cylinder"):
                    inputs = {**small_tank, "diameter_ft": diameter, "fill_fraction": 0.5}
                    inputs.update(vent_rate_lbm_s=vent, gravity_g=gravity, shape=shape)
                    inputs["end_time_s"] = 60.0
                    try:
                        result = simulate(build_case(**inputs))
                    except ValueError:
                        continue
                    assert result.stop_reason in (
                        "final_pressure", "end_time", "tank_full", "layer_solution_failed"
                    )


def test_input_checks(small_tank):
    for name, value in (
        ("diameter_ft", 0.0),
        ("p_final_psia", 25.0),
        ("gravity_g", 0.0),
        ("vent_rate_lbm_s", -1.0),
        ("fluid", "Unobtainium"),
        ("shape", "cube"),
        ("liquid_height_ft", 21.0),
    ):
        with pytest.raises(ValueError):
            simulate(build_case(**{**small_tank, name: value}))
    with pytest.raises(ValueError, match="or geometry"):
        TankCase(
            liquid_height_ft=1.0, p_initial_psia=20.0, p_final_psia=15.0, vent_rate_lbm_s=0.1,
            gravity_g=1.0e-3, end_time_s=10.0, time_step_s=1.0,
        )


def test_si_round_trip(small_tank):
    si = dict(small_tank)
    for old, new, factor in (
        ("diameter_ft", "diameter_m", 0.3048),
        ("liquid_height_ft", "liquid_height_m", 0.3048),
        ("tank_height_ft", "tank_height_m", 0.3048),
        ("p_initial_psia", "p_initial_kPa", 6.894757293168361),
        ("p_final_psia", "p_final_kPa", 6.894757293168361),
        ("vent_rate_lbm_s", "vent_rate_kg_s", 0.45359237),
    ):
        si[new] = si.pop(old) * factor
    base = simulate(build_case(**small_tank))
    other = simulate(build_case(**from_si(si)))
    assert other.peak_level_rise == pytest.approx(base.peak_level_rise, rel=1.0e-9)
    metric = history_to_si(base.history)
    assert metric["height_m"].iloc[-1] == pytest.approx(
        0.3048 * base.history["height_ft"].iloc[-1]
    )


def test_pure_python_path():
    """Numba's own switch runs the same code without compiling."""
    code = (
        "from liqlev import simulate; from liqlev.cases.as203 import as203_case;"
        "print(repr(simulate(as203_case(2.2)).peak_level_rise))"
    )
    done = subprocess.run(
        [sys.executable, "-c", code], env={**os.environ, "NUMBA_DISABLE_JIT": "1"},
        capture_output=True, text=True, check=True,
    )
    assert float(done.stdout) == pytest.approx(0.1129128, abs=2.0e-7)
