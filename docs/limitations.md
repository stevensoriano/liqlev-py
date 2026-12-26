# Limitations

## Model

- The liquid is saturated and has one temperature. Heat leak, superheat,
  stratification, slosh and droplet carryover are not modeled.
- Vapor made in the bulk leaves the liquid at once. Only the wall film raises the
  level.
- The bubble velocity law is stated for bubble Reynolds numbers above 5000
  (p. 4-20).
- The film must be thinner than a quarter of the diameter, or A/P for other
  shapes. The report's own study uses films thinner than about 2 ft in a 21.7 ft
  tank.
- The level update includes the evaporated liquid but not the contraction of the
  remaining liquid as it cools.
- Epsilon matters as much as gravity. The AS-203 schedule came from another
  program of the 1970 study and applies to that case. Without a schedule the
  package uses the area ratio of Eq. 4-25, a first approximation in the words of
  the report.

## Differences inside the report

- K1 in the listing is 2.4 times smaller than in Eq. 4-30. With the K1 of the
  equation the AS-203 peaks are 0.033, 0.056 and 0.075 in place of 0.066, 0.113
  and 0.135.
- The gravity trend of Fig. 4-18 does not follow from the listing. See
  [validation.md](validation.md).
- The AS-203 inputs do not agree with each other. 16300 lbm of hydrogen fills
  about 3740 ft^3, while a cylinder of the given diameter filled to 14.416 ft
  holds about 5315 ft^3. The report uses the mass for the pressure and the height
  for the film, and so does this package when both are given.

## Shapes

`cylinder` uses the series of the listing. `flat_cylinder` describes the same tank
but integrates the film equation. The results differ:

| Vent rate (lbm/s) | `cylinder` | `flat_cylinder` |
|---|---|---|
| 1.1 | 0.066 | 0.100 |
| 2.2 | 0.113 | 0.173 |
| 3.3 | 0.135 | 0.190 |

Most of the difference comes from the coefficients in the listing's volume
series. To study the effect of shape, compare with `flat_cylinder`.

## Fluids

With CoolProp properties in place of the report's hydrogen fits, the AS-203 peaks
become 0.069, 0.119 and 0.143. No other fluid has been compared with any data.

## Convergence

Each step solves a vapor balance on the film. The `balance_residual` column holds
the error divided by the vapor that enters and leaves the film in the step, and
`iterations` holds the number of trials.

| `status` | Meaning | What the run does |
|---|---|---|
| 0 | Balance met within 1e-9 | Continues |
| 1 | 100 trials used, tolerance missed | Continues and warns |
| 2 | No film thinner than the limit can carry the vapor | Stops, holds the level, warns |
| 3 | The level reached the top of the tank | Stops |

`result.unconverged_steps` counts the steps that miss the tolerance, and sweeps
carry it as a column. It is zero for every AS-203 case. A run with status 2 has no
valid rise after that time; its peak is only the peak up to the failure. Status 2
is expected at very low gravity, high vent rate or small diameter.

The program of 1970 stopped the run after 80 trials.

`simulate` raises `ValueError` when one step would remove all the ullage gas. Use
a smaller time step.
