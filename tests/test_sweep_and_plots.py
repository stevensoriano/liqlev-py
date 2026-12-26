import pandas as pd
import pytest

from liqlev import build_case, run_sweep, simulate
from liqlev.plotting import plot_level_rise, plot_sweep_contour, plot_sweep_lines


def without(inputs, *names):
    return {key: value for key, value in inputs.items() if key not in names}


def test_pool_matches_serial_and_single_runs(small_tank):
    grid = {"diameter_ft": [8.0, 12.0], "vent_rate_lbm_s": [0.3, 0.6]}
    base = without(small_tank, *grid)
    serial = run_sweep(base, grid, workers=1)
    pd.testing.assert_frame_equal(serial, run_sweep(base, grid, workers=2))
    assert serial["diameter_ft"].tolist() == [8.0, 8.0, 12.0, 12.0]
    single = simulate(build_case(**{**small_tank, "diameter_ft": 12.0, "vent_rate_lbm_s": 0.3}))
    assert serial["peak_level_rise"].iloc[2] == single.peak_level_rise


def test_all_required_axes(small_tank):
    grid = {
        "diameter_ft": [8.0, 10.0],
        "liquid_height_ft": [6.0, 9.0],
        "vent_rate_lbm_s": [0.3],
        "gravity_g": [1.0e-3, 1.0e-2],
        "fluid": ["Hydrogen", "Nitrogen"],
    }
    table = run_sweep(without(small_tank, *grid), grid, workers=1)
    assert len(table) == 16
    assert (table["error"] == "").all()
    assert (table["unconverged_steps"] == 0).all()
    assert table["peak_level_rise"].nunique() == 16


def test_bad_point_does_not_stop_the_others(small_tank):
    table = run_sweep(
        without(small_tank, "liquid_height_ft"), {"liquid_height_ft": [10.0, 30.0]}, workers=1
    )
    assert table["error"].iloc[0] == ""
    assert "below the top" in table["error"].iloc[1]


def test_sweep_input_checks(small_tank):
    with pytest.raises(ValueError, match="both base and grid"):
        run_sweep(small_tank, {"diameter_ft": [8.0]})
    with pytest.raises(ValueError, match="at least one"):
        run_sweep(small_tank, {})
    with pytest.raises(ValueError, match="workers"):
        run_sweep(without(small_tank, "diameter_ft"), {"diameter_ft": [8.0]}, workers=0)


def test_plots(small_tank, tmp_path):
    grid = {"diameter_ft": [8.0, 10.0, 12.0], "gravity_g": [1.0e-3, 1.0e-2]}
    table = run_sweep(without(small_tank, *grid), grid, workers=1)
    figures = [
        plot_sweep_contour(table, "diameter_ft", "gravity_g"),
        plot_sweep_lines(table, "diameter_ft", group="gravity_g"),
        plot_level_rise({"run": simulate(build_case(**small_tank))}),
    ]
    for number, figure in enumerate(figures):
        path = tmp_path / f"{number}.png"
        figure.savefig(path)
        assert path.stat().st_size > 5000
    with pytest.raises(ValueError, match="appears once"):
        plot_sweep_lines(table, "diameter_ft")
