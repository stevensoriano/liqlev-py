# Data

All values come from one public report:

R. D. Bradshaw, *Evaluation and Application of Data From Low-Gravity Orbital
Experiment, Phase I - Final Report*, NASA CR-109847 (GDC-DDB-70-003), General
Dynamics Convair Division, April 1970.
[NTRS 19700017832](https://ntrs.nasa.gov/citations/19700017832)

The curves are model results of the 1970 program, not flight measurements.

| File | Content | Source |
|---|---|---|
| `cr109847_fig_4-14_level_rise.csv` | Level rise against time at 1.1, 2.2 and 3.3 lbm/s | Fig. 4-14, p. 4-28 (PDF page 78) |
| `cr109847_fig_4-18_gravity.csv` | Level rise against gravity | Fig. 4-18, p. 4-30 (PDF page 80) |
| `cr109847_appendix_b_output.csv` | Printed output of the sample case | pp. B-10 to B-12 (PDF pages 195 to 197) |

Level rise is (h - h0)/h0, with h0 = 14.416 ft.

## How Fig. 4-14 was digitized

The page image (300 dpi, 2480 by 3178 pixels) was taken from the PDF. A script
followed the center of each ink line pixel column by pixel column. Pixels were
converted with the printed grid lines, by straight-line interpolation between
neighboring lines. This also removes the slight tilt of the scan.

Calibration points, in pixels from the top left corner:

| Time (s) | x near the top | x near the bottom |
|---|---|---|
| 0 | 517.5 | 518.5 |
| 100 | 870 | 871 |
| 200 | 1223 | 1224 |
| 300 | 1580.5 | 1584 |
| 400 | 1943.5 | 1948 |

| Level rise | y at the left | y at the right |
|---|---|---|
| 0 | 2697 | 2698.5 |
| 0.05 | 2339 | 2339.5 |
| 0.10 | 1980.5 | 1982 |
| 0.15 | 1622.5 | 1623 |

Values are listed every 10 s. Below 40 s the three curves run together with the
axis and are left out.

Estimated uncertainty: 0.001 in level rise and 1 s in time. One pixel is 0.00014
in level rise and 0.28 s in time. An independent check supports the estimate: the
3.3 lbm/s curve differs from the printed sample case by 0.0006 RMS and 0.0011 at
most. The figure may have been drawn at 3.0e-4 g while the sample case has
3.1e-4 g, which accounts for up to 0.0013 of difference.

## How Fig. 4-18 was digitized

The same method was used on PDF page 80, with the printed decade lines of the
logarithmic gravity axis. Estimated uncertainty is 0.001 in level rise and 1
percent in gravity.

## Printed output

The table was transcribed by eye from the scan. Some digits are faint; those were
checked against the neighboring steps and the relations between columns, such as
H2 against HRATIO. Column names are the symbols of the report.

## Flight data

The report has no flight record of liquid level or tank pressure that can be
digitized cleanly. It gives the second depressurization as 19.5 to 13.8 psia in
180 s with 360 lbm vented (p. 4-2), says that the photographs did not show a
significant level rise (p. 4-1), and shows temperature sensors that could not
tell liquid from vapor. For that reason no flight data file is included.
