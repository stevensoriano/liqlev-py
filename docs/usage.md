# Usage

## Describe a tank

`build_case` takes a shape and simple dimensions:

| `shape` | Tank | Film solution |
|---|---|---|
| `cylinder` (default) | Plain cylinder | Series of the report listing |
| `flat_cylinder` | Plain cylinder | Numerical integration |
| `hemispherical_heads` | Cylinder with hemispherical heads | Numerical integration |
| `elliptical_heads` | Cylinder with elliptical heads, `head_aspect_ratio` 2 by default | Numerical integration |
| `sphere` | Sphere | Numerical integration |

Give `diameter_ft` and exactly two of `liquid_height_ft`, `tank_height_ft` and
`fill_fraction`. `tank_height_ft` is the total height with the heads. A sphere
needs only one of `liquid_height_ft` and `fill_fraction`.

For any other tank of revolution, give radius against height:

```python
from liqlev import TankCase, from_profile, simulate

tank = from_profile(height_ft=[0.0, 2.0, 12.0, 14.0], radius_ft=[2.0, 5.0, 5.0, 2.0])
case = TankCase(
    geometry=tank, liquid_height_ft=7.0, p_initial_psia=20.0, p_final_psia=15.0,
    vent_rate_lbm_s=0.4, gravity_g=1.0e-3, time_step_s=1.0, end_time_s=600.0,
)
result = simulate(case)
```

## Other inputs

| Input | Unit | Default |
|---|---|---|
| `p_initial_psia`, `p_final_psia` | psia | required |
| `vent_rate_lbm_s` | lbm/s | required |
| `gravity_g` | multiples of standard gravity | required |
| `time_step_s`, `end_time_s` | s | required |
| `fluid` | CoolProp name | `Hydrogen` |
| `property_model` | `auto`, `report` or `coolprop` | `auto`: report fits for hydrogen, CoolProp for the rest |
| `t_initial_R` | R | saturation at `p_initial_psia` |
| `liquid_mass_lbm` | lbm | from the liquid height |
| `epsilon` | fraction of vapor formed at the wall | area ratio of Eq. 4-25 |
| `lateral_spacing`, `vertical_spacing` | bubble diameters | 1.0 |

`vent_rate_lbm_s`, `gravity_g`, `epsilon` and the spacings can change with time.
Give `(times, values)` that cover the whole run:

```python
vent_rate_lbm_s=([0.0, 60.0, 600.0], [0.5, 0.2, 0.2])
```

## SI units

`from_si` converts `diameter_m`, `liquid_height_m`, `tank_height_m`,
`p_initial_kPa`, `p_final_kPa`, `t_initial_K`, `liquid_mass_kg` and
`vent_rate_kg_s`. JSON files for the command line accept the same names.
`history_to_si` converts a result.

```python
from liqlev import build_case, from_si, history_to_si, simulate

result = simulate(build_case(**from_si({
    "diameter_m": 3.0, "liquid_height_m": 3.0, "tank_height_m": 6.0,
    "p_initial_kPa": 138.0, "p_final_kPa": 103.0, "vent_rate_kg_s": 0.2,
    "gravity_g": 1.0e-3, "time_step_s": 2.0, "end_time_s": 600.0,
})))
print(history_to_si(result.history)[["time_s", "height_m"]])
```

## Results

`result.history` is a pandas table with one row per step.
[theory.md](theory.md) lists the columns. `result.summary()` gives the peak rise,
its time, the final state, the stop reason and the number of unconverged steps.
The row at time zero is not included.

## AS-203 cases

```python
from liqlev import simulate
from liqlev.cases.as203 import as203_case, appendix_b_case

result = simulate(as203_case(2.2))
other = simulate(as203_case(2.2, gravity_g=1.0e-4, epsilon=0.6))
sample = simulate(appendix_b_case())
```

## Sweeps

```python
from liqlev import run_sweep
from liqlev.plotting import plot_sweep_contour

if __name__ == "__main__":
    table = run_sweep(
        base={
            "liquid_height_ft": 10.0, "tank_height_ft": 20.0, "gravity_g": 1.0e-3,
            "p_initial_psia": 20.0, "p_final_psia": 15.0,
            "time_step_s": 2.0, "end_time_s": 600.0,
        },
        grid={"diameter_ft": [8.0, 12.0, 16.0], "vent_rate_lbm_s": [0.25, 0.5, 1.0]},
    )
    table.to_csv("table.csv", index=False)
    plot_sweep_contour(table, "diameter_ft", "vent_rate_lbm_s").savefig("contour.png")
```

Any input of `build_case` can be in the grid, including `fluid`, `gravity_g`,
`liquid_height_ft` and `shape`. The points run in separate processes. Each process
compiles or loads the solver once, so `workers=1` is often faster for small grids.
A point that cannot run has a message in the `error` column.

Check `stop_reason` before comparing peaks. A run that ends at `end_time` had not
reached the final pressure, and one that ends at `tank_full` or
`layer_solution_failed` was cut short.

![Peak level rise over tank diameter and vent rate](sweep_diameter_vent_rate.png)

This figure is from `examples/small_sweep.py`: liquid hydrogen, 10 ft of liquid,
1e-3 g, 20 to 15 psia.

## Command line

```
liqlev as203 [--vent-rate 1.1 2.2] [--gravity-g 3e-4] [--time-step 10] [--out folder] [--plot file]
liqlev run case.json [--out history.csv] [--plot file]
liqlev sweep sweep.json --out table.csv [--workers 4] [--contour file] [--lines file]
```

`examples/sphere_case.json` and `examples/sweep_config.json` show both file formats.

## Without compilation

Set the environment variable `NUMBA_DISABLE_JIT=1` to run the solver as plain
Python. Results are the same and runs are slower. This helps when debugging.
