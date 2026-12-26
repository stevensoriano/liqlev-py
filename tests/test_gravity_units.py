"""Gravity goes in as multiples of standard gravity (GGO in the report)."""

import math

import numpy as np
import pytest

from liqlev import layer_k1, simulate
from liqlev.cases.as203 import GRAVITY_G, as203_case
from liqlev.constants import STANDARD_GRAVITY_FT_S2


def test_default_is_the_report_value():
    assert GRAVITY_G == 3.0e-4
    assert as203_case().gravity_g == 3.0e-4


def test_k1_against_the_printed_value():
    # Hand calculation of the listing formula with gravity in g's
    rhol, rhov = 4.36, 0.1097
    by_hand = 1.089 * math.sqrt(10.80 * 2.0 * 2.0 * 3.1e-4 * (rhol - rhov) / rhol)
    assert layer_k1(1.0, 1.0, 3.1e-4, rhol, rhov) == pytest.approx(by_hand, rel=1e-12)
    assert by_hand == pytest.approx(0.1244, abs=1.0e-4)  # AK1, p. B-10


def test_ratio_to_equation_4_30():
    """Eq. 4-30 uses g in ft/s^2; the listing constant is about 2.4 times smaller."""
    gravity_g = 3.0e-4
    equation = 1.5 * 0.73 * math.sqrt(
        6.0 / math.pi * 4.0 * (4.36 - 0.11) / 4.36 * gravity_g * STANDARD_GRAVITY_FT_S2
    )
    assert equation / layer_k1(1.0, 1.0, gravity_g, 4.36, 0.11) == pytest.approx(2.398, abs=0.001)


@pytest.mark.parametrize("factor", [STANDARD_GRAVITY_FT_S2, 1.0 / STANDARD_GRAVITY_FT_S2])
@pytest.mark.parametrize("rate", [1.1, 2.2, 3.3])
def test_wrong_units_cannot_match_the_report(figure_data, rate, factor):
    """Gravity off by 32.174 in either direction misses the curve many times over."""
    curve = figure_data[figure_data["vent_rate_lbm_s"] == rate]

    def rms(gravity_g):
        history = simulate(as203_case(rate, gravity_g=gravity_g)).history
        model = np.interp(curve["time_s"], history["time_s"], history["level_rise"])
        return float(np.sqrt(((model - curve["level_rise"]) ** 2).mean()))

    assert rms(3.0e-4) < 0.001
    assert rms(3.0e-4 * factor) > 0.02


def test_more_gravity_means_less_rise():
    peaks = [simulate(as203_case(2.2, gravity_g=g)).peak_level_rise for g in (1e-4, 3e-4, 1e-3)]
    assert peaks == sorted(peaks, reverse=True)
