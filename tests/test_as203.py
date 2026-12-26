"""The solver against the report: printed output, figure curves and tables."""

import numpy as np
import pytest

from liqlev import simulate
from liqlev.cases.as203 import (
    REPORT_FINAL_PRESSURE_PSIA,
    REPORT_FINAL_TIME_S,
    VENT_RATES_LBM_S,
    appendix_b_case,
    as203_case,
)

# Report symbol, solver column, allowance: one unit of the last printed digit
PRINTED = [
    ("P2", "pressure_psia", 0.001),
    ("T2", "temperature_R", 0.001),
    ("XML2", "liquid_mass_lbm", 0.1),
    ("XMVAP2", "ullage_mass_lbm", 0.01),
    ("H2", "height_ft", 0.0001),
    ("HRATIO", "level_rise", 0.0001),
    ("BETA", "beta", 0.0001),
    ("DELBLZ", "layer_thickness_ft", 0.001),
    ("AK3", "k3", 0.00001),
    ("XMDTBL", "layer_outflow_lbm", 0.001),
    ("XMVAP3", "ullage_mass_from_volume_lbm", 0.001),
    ("AK1", "k1", 0.0001),
]


@pytest.mark.parametrize("symbol, column, allowance", PRINTED)
def test_appendix_b_printed_output(printed_output, symbol, column, allowance):
    history = simulate(appendix_b_case()).history
    np.testing.assert_array_equal(history["time_s"], printed_output["THETA2"])
    np.testing.assert_allclose(history[column], printed_output[symbol], rtol=0, atol=allowance)


def test_appendix_b_layer_volume(printed_output):
    # The 1970 iteration stopped at a looser tolerance, visible in the last digit.
    volume = simulate(appendix_b_case()).history["layer_volume_ft3"]
    np.testing.assert_allclose(volume, printed_output["VBL2"], rtol=0, atol=0.02)


@pytest.mark.parametrize(
    "rate, peak", [(1.1, 0.0661168), (2.2, 0.1129128), (3.3, 0.1354588)]
)
def test_figure_cases(figure_data, rate, peak):
    result = simulate(as203_case(rate))
    assert result.peak_level_rise == pytest.approx(peak, abs=2.0e-7)
    assert result.unconverged_steps == 0
    curve = figure_data[figure_data["vent_rate_lbm_s"] == rate]
    model = np.interp(curve["time_s"], result.history["time_s"], result.history["level_rise"])
    error = model - curve["level_rise"]
    assert np.sqrt((error**2).mean()) < 0.001
    assert error.abs().max() < 0.002


@pytest.mark.parametrize("rate", VENT_RATES_LBM_S)
def test_final_time_and_pressure(rate):
    last = simulate(as203_case(rate)).history.iloc[-1]
    assert last["time_s"] == REPORT_FINAL_TIME_S[rate]
    assert last["pressure_psia"] == pytest.approx(REPORT_FINAL_PRESSURE_PSIA[rate], abs=0.0051)


@pytest.mark.parametrize("dt", [5.0, 1.0, 0.1])
def test_result_settles_with_time_step(dt):
    result = simulate(as203_case(2.2, time_step_s=dt))
    assert result.unconverged_steps == 0
    assert result.peak_level_rise == pytest.approx(0.1148, abs=0.001)
