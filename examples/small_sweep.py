"""Sweep tank diameter and vent rate for liquid hydrogen, then gravity and fluid."""

import argparse
from pathlib import Path

import numpy as np

from liqlev import run_sweep
from liqlev.plotting import plot_sweep_contour, plot_sweep_lines


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("results"))
    parser.add_argument("--workers", type=int, default=None)
    options = parser.parse_args()
    options.out.mkdir(parents=True, exist_ok=True)

    base = {
        "liquid_height_ft": 10.0,
        "tank_height_ft": 20.0,
        "p_initial_psia": 20.0,
        "p_final_psia": 15.0,
        "time_step_s": 2.0,
        "end_time_s": 600.0,
    }

    table = run_sweep(
        {**base, "gravity_g": 1.0e-3},
        {
            "diameter_ft": np.linspace(8.0, 20.0, 9).tolist(),
            "vent_rate_lbm_s": np.linspace(0.2, 1.0, 9).tolist(),
        },
        options.workers,
    )
    table.to_csv(options.out / "sweep_diameter_vent_rate.csv", index=False)
    plot_sweep_contour(table, "diameter_ft", "vent_rate_lbm_s").savefig(
        options.out / "sweep_diameter_vent_rate.png", dpi=200
    )

    table = run_sweep(
        {**base, "diameter_ft": 10.0, "vent_rate_lbm_s": 0.5},
        {
            "gravity_g": np.geomspace(1.0e-4, 1.0e-2, 9).tolist(),
            "fluid": ["Hydrogen", "Methane", "Nitrogen"],
        },
        options.workers,
    )
    table.to_csv(options.out / "sweep_gravity_fluid.csv", index=False)
    plot_sweep_lines(table, "gravity_g", group="fluid").savefig(
        options.out / "sweep_gravity_fluid.png", dpi=200
    )
    print(table[["gravity_g", "fluid", "peak_level_rise", "time_of_peak_s", "stop_reason"]])
    print(f"wrote tables and figures to {options.out}")


if __name__ == "__main__":
    main()
