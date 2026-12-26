import math

import numpy as np
import pytest

from liqlev import (
    build_case,
    cylinder,
    elliptical_heads,
    from_profile,
    hemispherical_heads,
    simulate,
    sphere,
)
from liqlev.geometry import boundary_layer


@pytest.mark.parametrize(
    "tank, volume",
    [
        (cylinder(10.0, 20.0), math.pi * 25.0 * 20.0),
        (sphere(10.0), math.pi * 1000.0 / 6.0),
        (hemispherical_heads(10.0, 20.0), math.pi * (1000.0 / 6.0 + 25.0 * 10.0)),
        (elliptical_heads(10.0, 20.0), math.pi * (1000.0 / 12.0 + 25.0 * 15.0)),
        (from_profile([0.0, 6.0], [2.0, 4.0]), math.pi * 6.0 * (4.0 + 8.0 + 16.0) / 3.0),
    ],
    ids=["cylinder", "sphere", "hemispherical", "elliptical", "cone"],
)
def test_total_volume(tank, volume):
    assert tank.total_volume_ft3 == pytest.approx(volume, rel=1.0e-9)


def test_sphere_wall_area():
    assert sphere(10.0).wall_area(10.0) == pytest.approx(math.pi * 100.0, rel=1.0e-3)
    assert sphere(10.0).wall_area(5.0) == pytest.approx(math.pi * 50.0, rel=1.0e-3)


@pytest.mark.parametrize("h", [0.5, 3.0, 5.0, 9.7])
def test_sphere_volume_area_and_inverse(h):
    tank = sphere(10.0)
    assert tank.volume(h) == pytest.approx(math.pi * h * h * (15.0 - h) / 3.0, rel=1.0e-5)
    assert tank.area(h) == pytest.approx(math.pi * h * (10.0 - h), rel=1.0e-3)
    assert tank.height(tank.volume(h)) == pytest.approx(h, abs=1.0e-10)


def test_film_integration_matches_the_closed_form():
    """Eq. 4-35 is the exact film shape in a cylinder."""
    diameter, top = 10.0, 8.0
    tank = cylinder(diameter, 20.0)
    for delta in (0.05, 0.4, 1.0):
        y = math.sqrt(delta)
        left = -y / 4.0 + math.sqrt(diameter) / 8.0 * math.atanh(2.0 * y / math.sqrt(diameter))
        k3 = 8.0 * left / top
        got, volume, _ = boundary_layer(k3, top, tank.height_ft, tank.area_ft2, tank.volume_ft3)
        assert got == pytest.approx(delta, rel=1.0e-3)
        # Eq. 4-38 with its general term
        total = sum(
            4.0 ** (n - 1) * delta ** (n + 1.5) / (2 * n + 3) / diameter ** (n - 1)
            for n in range(1, 60)
        )
        assert volume == pytest.approx(8.0 * math.pi / k3 * total, rel=2.0e-3)


@pytest.mark.parametrize("shape", ["flat_cylinder", "hemispherical_heads", "elliptical_heads"])
def test_shapes_run(small_tank, shape):
    result = simulate(build_case(shape=shape, **small_tank))
    assert result.stop_reason == "final_pressure"
    assert result.unconverged_steps == 0
    assert 0.05 < result.peak_level_rise < 0.5


def test_sphere_and_fill_fraction(small_tank):
    del small_tank["tank_height_ft"], small_tank["liquid_height_ft"]
    small_tank["vent_rate_lbm_s"] = 0.2
    case = build_case(shape="sphere", fill_fraction=0.5, **small_tank)
    assert case.liquid_height_ft == pytest.approx(5.0, abs=1.0e-9)
    assert simulate(case).unconverged_steps == 0


def test_layer_vapor_balance_closes(small_tank):
    """Vapor made at the wall equals layer growth plus outflow, step by step."""
    for shape in ("cylinder", "hemispherical_heads"):
        case = build_case(shape=shape, **small_tank)
        history = simulate(case).history
        mass = np.concatenate(([case.initial_liquid_mass_lbm], history["liquid_mass_lbm"]))
        made = -np.diff(mass) * history["epsilon"]
        layer = np.concatenate(([0.0], history["layer_volume_ft3"]))
        rhov = history["layer_mass_lbm"] / history["layer_volume_ft3"]
        used = np.diff(layer) * rhov + history["layer_outflow_lbm"]
        np.testing.assert_allclose(used, made, rtol=1.0e-7)


def test_bad_shapes():
    with pytest.raises(ValueError):
        cylinder(10.0, -1.0)
    with pytest.raises(ValueError):
        hemispherical_heads(10.0, 8.0)
    with pytest.raises(ValueError):
        from_profile([0.0, 2.0, 1.0], [1.0, 1.0, 1.0])
    with pytest.raises(ValueError):
        sphere(10.0).volume(11.0)
