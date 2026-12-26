"""Unit factors and the numerical constants printed in the report listing."""

# Unit conversion
STANDARD_GRAVITY_FT_S2 = 32.174
FT_PER_M = 1.0 / 0.3048
LBM_PER_KG = 1.0 / 0.45359237
PSI_PER_KPA = 1.0 / 6.894757293168361
RANKINE_PER_KELVIN = 1.8

# Constants exactly as printed in the listing (CR-109847, pp. B-5 to B-8)
REPORT_PI = 3.1416
REPORT_PI_OVER_4 = 0.7854
K1_LEADING = 1.089
K1_GRAVITY = 10.80
OUTFLOW_FACTOR = 2.1

SERIES_TERMS = 10

# Convergence of the vapor balance in each step. The listing accepts an error of
# 0.001 times the layer volume; the tighter relative limit here is on the vapor
# that enters and leaves the layer in the step.
BALANCE_TOLERANCE = 1.0e-9
ITERATION_LIMIT = 100
