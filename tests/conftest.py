from pathlib import Path

import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture(scope="session")
def figure_data() -> pd.DataFrame:
    return pd.read_csv(ROOT / "data" / "cr109847_fig_4-14_level_rise.csv", comment="#")


@pytest.fixture(scope="session")
def printed_output() -> pd.DataFrame:
    return pd.read_csv(ROOT / "data" / "cr109847_appendix_b_output.csv", comment="#")


@pytest.fixture
def small_tank() -> dict:
    """An invented hydrogen tank with round numbers."""
    return {
        "diameter_ft": 10.0,
        "liquid_height_ft": 10.0,
        "tank_height_ft": 20.0,
        "p_initial_psia": 20.0,
        "p_final_psia": 15.0,
        "vent_rate_lbm_s": 0.5,
        "gravity_g": 1.0e-3,
        "time_step_s": 2.0,
        "end_time_s": 600.0,
    }
