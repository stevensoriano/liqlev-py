"""Compare the AS-203 cases with the curves and printed output of the report.

Writes as203_comparison.png and prints the differences.
"""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from liqlev import simulate
from liqlev.cases.as203 import VENT_RATES_LBM_S, appendix_b_case, as203_case
from liqlev.plotting import plot_level_rise

DATA = Path(__file__).resolve().parents[1] / "data"


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("results"))
    options = parser.parse_args()

    figure_data = pd.read_csv(DATA / "cr109847_fig_4-14_level_rise.csv", comment="#")
    results, reference = {}, {}
    print("vent rate  peak rise       time of peak (s)   rms         largest")
    print("(lbm/s)    model   figure  model   figure     difference  difference")
    for rate in VENT_RATES_LBM_S:
        label = f"{rate:g} lbm/s"
        result = simulate(as203_case(rate))
        curve = figure_data[figure_data["vent_rate_lbm_s"] == rate]
        model = np.interp(curve["time_s"], result.history["time_s"], result.history["level_rise"])
        error = model - curve["level_rise"]
        peak = curve.loc[curve["level_rise"].idxmax()]
        print(
            f"{rate:<9g}  {result.peak_level_rise:.4f}  {peak['level_rise']:.4f}"
            f"  {result.time_of_peak_s:<6.0f}  {peak['time_s']:<6.0f}"
            f"     {np.sqrt((error**2).mean()):.4f}      {error.abs().max():.4f}"
        )
        results[label] = result
        reference[label] = (curve["time_s"], curve["level_rise"])

    printed = pd.read_csv(DATA / "cr109847_appendix_b_output.csv", comment="#")
    history = simulate(appendix_b_case()).history
    print("\nAppendix B sample case, largest difference from the printed output:")
    for symbol, column, unit in (
        ("P2", "pressure_psia", "psi"),
        ("H2", "height_ft", "ft"),
        ("HRATIO", "level_rise", ""),
        ("DELBLZ", "layer_thickness_ft", "ft"),
        ("VBL2", "layer_volume_ft3", "ft^3"),
    ):
        print(f"  {symbol:7s} {(history[column] - printed[symbol]).abs().max():.5f} {unit}")

    options.out.mkdir(parents=True, exist_ok=True)
    path = options.out / "as203_comparison.png"
    plot_level_rise(results, reference, "CR-109847 Fig. 4-14").savefig(path, dpi=200)
    print(f"\nwrote {path}")


if __name__ == "__main__":
    main()
