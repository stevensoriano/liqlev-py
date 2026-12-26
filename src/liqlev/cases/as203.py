"""Saturn S-IVB AS-203 hydrogen tank cases from NASA CR-109847.

Every input is taken from the report. "p. B-9" is the sample card deck that
follows the program listing; "p. 4-26" is the text of Section 4.3.2.
"""

from __future__ import annotations

from ..case import TankCase

DIAMETER_FT = 21.667  # DTANK, p. B-9 (21.67 ft on p. 4-26)
LIQUID_HEIGHT_FT = 14.416  # HTZERO, p. B-9 (14.4 ft on p. 4-26)
TANK_VOLUME_FT3 = 10392.0  # VOLT, p. B-9
LIQUID_MASS_LBM = 16300.0  # XMLZRO, p. B-9 (also pp. 4-2 and 4-15)
P_INITIAL_PSIA = 19.5  # PINIT, p. B-9 (also p. 4-26)
P_FINAL_PSIA = 13.8  # PFINAL, p. B-9 (also p. 4-26)
T_INITIAL_R = 38.3  # TINIT, p. B-9
TIME_STEP_S = 10.0  # DELTA, p. B-9
BUBBLE_SPACING = 1.0  # XSPACL and XSPACV, p. B-9 (also p. 4-27)

# GGO. Page 4-26 gives "approximately 3 X 10-4 g's" for the parametric study.
# The sample card deck on p. B-9 has .00031.
GRAVITY_G = 3.0e-4
SAMPLE_GRAVITY_G = 3.1e-4

# TEPS and XEPS, p. B-9: fraction of the vapor formed at the wall
EPSILON_TIMES_S = (0.0, 20.0, 40.0, 60.0, 80.0, 100.0, 120.0, 140.0, 160.0, 180.0, 1000.0)
EPSILON_VALUES = (0.0, 0.0513, 0.178, 0.280, 0.362, 0.422, 0.470, 0.520, 0.560, 0.60, 0.60)

VENT_RATES_LBM_S = (1.1, 2.2, 3.3)  # p. 4-26 and Fig. 4-14

# Final time and pressure printed in the table inside Fig. 4-15, p. 4-29
REPORT_FINAL_TIME_S = {1.1: 400.0, 2.2: 280.0, 3.3: 190.0}
REPORT_FINAL_PRESSURE_PSIA = {1.1: 15.34, 2.2: 13.74, 3.3: 13.64}


def as203_case(
    vent_rate_lbm_s: float = 2.2,
    *,
    gravity_g: float = GRAVITY_G,
    time_step_s: float = TIME_STEP_S,
    end_time_s: float | None = None,
    **changes: object,
) -> TankCase:
    """Return an AS-203 case. Other TankCase inputs can be changed by name.

    The 1.1 lbm/s case ends at 400 s, as it does in the report. The others run
    to the final pressure.
    """
    if end_time_s is None:
        end_time_s = 400.0 if vent_rate_lbm_s == 1.1 else 1000.0
    inputs: dict[str, object] = {
        "title": f"AS-203, {vent_rate_lbm_s:g} lbm/s",
        "diameter_ft": DIAMETER_FT,
        "liquid_height_ft": LIQUID_HEIGHT_FT,
        "tank_volume_ft3": TANK_VOLUME_FT3,
        "liquid_mass_lbm": LIQUID_MASS_LBM,
        "p_initial_psia": P_INITIAL_PSIA,
        "p_final_psia": P_FINAL_PSIA,
        "t_initial_R": T_INITIAL_R,
        "vent_rate_lbm_s": vent_rate_lbm_s,
        "gravity_g": gravity_g,
        "epsilon": (EPSILON_TIMES_S, EPSILON_VALUES),
        "lateral_spacing": BUBBLE_SPACING,
        "vertical_spacing": BUBBLE_SPACING,
        "fluid": "Hydrogen",
        "property_model": "report",
        "time_step_s": time_step_s,
        "end_time_s": end_time_s,
    }
    inputs.update(changes)
    return TankCase(**inputs)


def appendix_b_case() -> TankCase:
    """Return the sample case printed on p. B-9: 3.3 lbm/s at 3.1e-4 g."""
    return as203_case(3.3, gravity_g=SAMPLE_GRAVITY_G, title="CR-109847 Appendix B sample")
