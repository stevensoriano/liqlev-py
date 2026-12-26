"""The data files name their source and agree with each other."""

import numpy as np
import pandas as pd
import pytest
from conftest import ROOT

FILES = sorted((ROOT / "data").glob("*.csv"))


@pytest.mark.parametrize("path", FILES, ids=lambda path: path.stem)
def test_source_is_stated(path):
    header = [line for line in path.read_text(encoding="utf-8").splitlines() if line[0] == "#"]
    text = " ".join(header)
    assert "CR-109847" in text and " p" in text
    assert path.name in (ROOT / "data" / "README.md").read_text(encoding="utf-8")


def test_all_files_present():
    assert len(FILES) == 3


def test_figure_curve_agrees_with_printed_output(figure_data, printed_output):
    """The 3.3 lbm/s curve of Fig. 4-14 against the printed sample case."""
    curve = figure_data[figure_data["vent_rate_lbm_s"] == 3.3]
    printed = np.interp(curve["time_s"], printed_output["THETA2"], printed_output["HRATIO"])
    assert np.abs(curve["level_rise"] - printed).max() < 0.0015


def test_curves_cover_the_runs(figure_data):
    ends = figure_data.groupby("vent_rate_lbm_s")["time_s"].agg(["min", "max", "count"])
    assert ends["min"].tolist() == [40, 40, 40]
    assert ends["max"].tolist() == [398, 279, 190]
    assert ends["count"].tolist() == [37, 25, 16]


def test_printed_height_and_ratio_agree(printed_output):
    ratio = printed_output["H2"] / 14.416 - 1.0
    np.testing.assert_allclose(ratio, printed_output["HRATIO"], rtol=0, atol=6.0e-5)


def test_gravity_curve_falls():
    table = pd.read_csv(ROOT / "data" / "cr109847_fig_4-18_gravity.csv", comment="#")
    assert (np.diff(table["level_rise"]) < 0.0).all()
