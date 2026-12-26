# Validation

Run `python examples/as203_comparison.py` to repeat the main comparison.

## Inputs of the AS-203 cases

Every input is in the report. The case file `src/liqlev/cases/as203.py` gives the
page beside each value.

| Input | Value | Source |
|---|---|---|
| Tank diameter | 21.667 ft | p. B-9, p. 4-26 |
| Liquid height | 14.416 ft | p. B-9, p. 4-26 |
| Tank volume | 10392 ft^3 | p. B-9 |
| Liquid mass | 16300 lbm | p. B-9 |
| Pressure | 19.5 to 13.8 psia | p. B-9, p. 4-26 |
| Initial temperature | 38.3 R | p. B-9 |
| Vent rates | 1.1, 2.2, 3.3 lbm/s | p. 4-26, Fig. 4-14 |
| Gravity | 3e-4 g; 3.1e-4 g for the sample case | p. 4-26; p. B-9 |
| Epsilon schedule | 0 to 0.60 in 180 s, then constant | p. B-9 |
| Bubble spacing | 1.0 | p. B-9 |
| Time step | 10 s | p. B-9 |

The report does not state the time step of the figure cases. 10 s is the value of
the sample case and fits the final times in Fig. 4-15.

## Printed sample case

3.3 lbm/s, 3.1e-4 g, 19 steps, pp. B-10 to B-12:

| Quantity | Largest difference | Last printed digit |
|---|---|---|
| Pressure | 0.0005 psi | 0.001 |
| Temperature | 0.0005 R | 0.001 |
| Liquid mass | 0.05 lbm | 0.1 |
| Ullage vapor mass | 0.006 lbm | 0.01 |
| Liquid height | 0.00005 ft | 0.0001 |
| Level rise | 0.00005 | 0.0001 |
| Film thickness | 0.0005 ft | 0.001 |
| Film volume | 0.012 ft^3 | 0.01 |
| K1 | 0.00005 | 0.0001 |

The film volume differs by one digit in the last place at 190 s, where the volume
is 815.61 ft^3. The 1970 program used a looser tolerance.

## Curves of Fig. 4-14

Gravity 3e-4 g, 10 s steps. The flight vent rate was 2.2 lbm/s (p. 4-27). The figure was digitized with an estimated
uncertainty of 0.001.

| Vent rate (lbm/s) | Peak, model | Peak, figure | RMS difference | Largest difference |
|---|---|---|---|---|
| 1.1 | 0.0661 | 0.0649 | 0.0007 | 0.0016 |
| 2.2 | 0.1129 | 0.1118 | 0.0007 | 0.0011 |
| 3.3 | 0.1355 | 0.1336 | 0.0007 | 0.0019 |

At 3.1e-4 g, the value of the sample case, the RMS differences drop to 0.0003,
0.0005 and 0.0006. The figure may have been drawn at that value.

Final pressures agree with the table inside Fig. 4-15: 15.34, 13.74 and 13.64
psia at 400, 280 and 190 s.

## Gravity units

The input card is described as "Gravity level, g's" (p. B-2). With gravity in
g's the listing formula gives the printed K1 of 0.1244. The table shows the peak
rise when the value is off by a factor of 32.174 either way.

| Vent rate (lbm/s) | Multiplied | Correct | Divided |
|---|---|---|---|
| 1.1 | 0.0160 | 0.0661 | 0.1839 |
| 2.2 | 0.0256 | 0.1129 | 0.2734 |
| 3.3 | 0.0350 | 0.1355 | 0.2625 |

`tests/test_gravity_units.py` fails in both directions.

## Other parameters

All at 2.2 lbm/s and 3e-4 g, end of the run. These figure values were read by eye.

| Case | Model | Figure |
|---|---|---|
| Epsilon 0.4 | 0.082 | 0.081 (Fig. 4-13) |
| Epsilon 0.625 | 0.120 | 0.118 (Fig. 4-13) |
| Epsilon 0.8 | 0.146 | 0.142 (Fig. 4-13) |
| Spacing 2.0 | 0.083 | 0.082 (Fig. 4-16) |
| Spacing 4.0 | 0.054 | 0.053 (Fig. 4-16) |

The gravity trend does not agree:

| Gravity (g) | Model | Fig. 4-18 |
|---|---|---|
| 1e-4 | 0.162 | 0.141 |
| 3e-4 | 0.113 | 0.112 |
| 1e-3 | 0.071 | 0.086 |
| 1e-2 | 0.023 | 0.041 |

In the equations and in the listing, gravity appears only as the product
g (1+S_l)(1+S_v), and page 4-27 makes the same point. A change of spacing and the matching change of gravity must
therefore give the same rise. The spacing curves of Fig. 4-16 agree with the
listing, so Fig. 4-18 is not consistent with Fig. 4-16. The report gives no
reason. Treat predictions far from 3e-4 g with care.

## Time step

Peak rise of the AS-203 cases:

| Time step (s) | 2.2 lbm/s | 3.3 lbm/s |
|---|---|---|
| 10 | 0.1129 | 0.1355 |
| 5 | 0.1140 | 0.1351 |
| 1 | 0.1147 | 0.1375 |
| 0.1 | 0.1148 | 0.1379 |
| 0.01 | 0.1148 | 0.1380 |

Runs that end at the final pressure stop at the first step at or below it, which
adds scatter to the coarse values. Every step of every run in this table meets
the vapor-balance tolerance.

## What has not been validated

- No comparison with a measured level. The report says that the flight
  photographs did not show a significant level rise (p. 4-1), and its temperature
  sensors could not tell liquid from vapor.
- Tank shapes other than the cylinder, and fluids other than hydrogen, have only
  been checked for conservation, against exact volumes and against the closed-form
  film shape.
