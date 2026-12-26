# liqlev

`liqlev` predicts how far the liquid level rises when a cryogenic tank vents in
low gravity. Venting lowers the pressure, the saturated liquid boils, and the
vapor that collects along the wall pushes the level up.

The package implements the LIQLEV boundary-layer model of NASA CR-109847 (1970).
It adds tanks with rounded ends, other fluids, parallel sweeps and plots.

This is an independent implementation. It is not an official NASA release, and
NASA has not reviewed or endorsed it.

![Level rise of the AS-203 cases against the curves of the report](docs/as203_comparison.png)

The lines are this package and the circles are Fig. 4-14 of the report, for the
Saturn AS-203 hydrogen tank at 3e-4 g.

## Install

Python 3.10 to 3.13:

```
git clone https://github.com/stevensoriano/liqlev-python
cd liqlev-python
python -m pip install .
```

## Quick start

```python
from liqlev import build_case, simulate

case = build_case(
    shape="hemispherical_heads", diameter_ft=10.0, tank_height_ft=20.0, fill_fraction=0.5,
    fluid="Hydrogen", p_initial_psia=20.0, p_final_psia=15.0,
    vent_rate_lbm_s=0.5, gravity_g=1.0e-3, time_step_s=2.0, end_time_s=600.0,
)
result = simulate(case)
print(result.summary())
result.history.to_csv("history.csv", index=False)
```

Gravity is in multiples of standard gravity, not ft/s^2.

From the command line:

```
liqlev as203 --plot rise.png
liqlev run examples/sphere_case.json --out history.csv
liqlev sweep examples/sweep_config.json --out table.csv --contour contour.png
```

The first run of a session takes a few extra seconds while Numba compiles.

## Validation

Printed output of the report's sample case (3.3 lbm/s, 3.1e-4 g, pp. B-10 to
B-12): all 19 steps agree with the printed digits. The level agrees within
0.0001 ft.

Curves of Fig. 4-14, digitized from the scanned page:

| Vent rate (lbm/s) | Peak rise, model | Peak rise, figure | Time of peak, model (s) | Time of peak, figure (s) | RMS difference |
|---|---|---|---|---|---|
| 1.1 | 0.0661 | 0.0649 | 400 | 370 | 0.0007 |
| 2.2 | 0.1129 | 0.1118 | 280 | 279 | 0.0007 |
| 3.3 | 0.1355 | 0.1336 | 190 | 190 | 0.0007 |

Rise is (h - h0)/h0. The 1.1 lbm/s curve is almost flat after 330 s, so its time
of peak is not well defined.

These checks show that the package reproduces the 1970 program. They do not show
that the model matches a real tank: the report has no level history from the
flight. See [docs/validation.md](docs/validation.md).

## Limitations

- The model assumes saturated liquid, one bulk temperature, a vapor film on the
  wall and no slosh, heat leak or liquid entrainment.
- The program listing and the equations of the report differ in several places.
  The largest is the bubble-velocity constant K1, 2.4 times smaller in the
  listing. The package follows the listing. Using the equation instead would
  about halve the AS-203 rise.
- `shape="cylinder"` uses the series of the listing. Every other shape uses a
  numerical film integration, which gives 40 to 54 percent more rise for the
  AS-203 cylinder. Compare shapes with `flat_cylinder`, not with `cylinder`.
- The report's gravity trend (Fig. 4-18) is weaker than its own listing gives.
- Each step reports its vapor-balance residual. A run warns about any step that
  misses the tolerance and stops if the film solution fails.

[docs/limitations.md](docs/limitations.md) has the details.

## Documentation

- [Usage](docs/usage.md): inputs, shapes, schedules, sweeps, SI units, outputs
- [Theory](docs/theory.md): equations, symbols and the order of a time step
- [Validation](docs/validation.md): measured differences
- [Limitations](docs/limitations.md)
- [Data](data/README.md): how the curves were digitized

## Tests

```
python -m pip install -e ".[test]"
python -m pytest
```

## Reference

R. D. Bradshaw, *Evaluation and Application of Data From Low-Gravity Orbital
Experiment, Phase I - Final Report*, NASA CR-109847 (GDC-DDB-70-003), General
Dynamics Convair Division, 1 April 1970.
<https://ntrs.nasa.gov/citations/19700017832>

To cite this package, see [CITATION.cff](CITATION.cff). The license is
[MIT](LICENSE).
