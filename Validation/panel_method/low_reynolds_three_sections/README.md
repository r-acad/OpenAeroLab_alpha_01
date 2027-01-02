# Drag and largest lift at Reynolds numbers of 100 000 to 300 000

**In one sentence:** at the Reynolds numbers of model aircraft and small drones the panel method's drag is off by 7 % on average, less than with XFOIL's equations, but its largest lift is worse than with them, and one wrong answer was called converged.

## What is tested
At these low speeds the laminar flow often leaves the surface and lies down again behind a bubble. Drag and largest lift depend on it. The default equations of the program were made for thick sections at high Reynolds numbers; this case asks what they do here.

## The reference
Measurements of the University of Illinois on models of the sections E387, FX 63-137 and SD7037, nine cases. The stream's turbulence was below 0.1 %, the stated uncertainty is 1.5 % in lift and, from differences along the span alone, 1.5 to 3 % in drag. We use the tables as the university revised them in 1997. See [the sources](reference/SOURCES.md).

## Our calculation
| | |
|---|---|
| Solver | panel method JXfoil, main version of 1 January 2027, run by an independent reviewer without changes |
| Equations | **the default (XFOIL's with [three published changes](../largest_lift_twelve_sections/reference/SOURCES.md))**; the same runs with XFOIL's own as further rows |
| Panels, stream | 160 panels, disturbance level Ncrit 9, Mach 0 |
| Angles | 0 to 24 degrees, then down to -4, in steps of 1. The largest lift is the first top of the curve |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Drag at the measured lift, E387, Re 102 000 | see figure | see figure | 7.31 % (mean of 8 points) | 10.0 % | agrees |
| Drag at the measured lift, E387, Re 153 000 | see figure | see figure | 6.98 % (mean of 7 points) | 10.0 % | agrees |
| Drag at the measured lift, E387, Re 204 000 | see figure | see figure | 5.53 % (mean of 7 points) | 10.0 % | agrees |
| Drag at the measured lift, E387, Re 305 000 | see figure | see figure | 7.60 % (mean of 7 points) | 10.0 % | agrees |
| Drag at the measured lift, FX 63-137, Re 204 000 | see figure | see figure | 5.71 % (mean of 7 points) | 10.0 % | agrees |
| Drag at the measured lift, FX 63-137, Re 306 000 | see figure | see figure | 4.74 % (mean of 6 of 7 points) | 10.0 % | agrees |
| Drag at the measured lift, SD7037, Re 102 000 | see figure | see figure | 11.8 % (mean of 6 points) | 10.0 % | **does not agree** |
| Drag at the measured lift, SD7037, Re 204 000 | see figure | see figure | 9.30 % (mean of 7 points) | 10.0 % | agrees |
| Drag at the measured lift, SD7037, Re 304 000 | see figure | see figure | 5.51 % (mean of 7 points) | 10.0 % | agrees |
| Largest lift, nine cases | see figure | see figure | 11.2 % (mean of 9 points) | 5.00 % | **does not agree** |
| Angle of the largest lift, nine cases | see figure | see figure | 3.78 degrees (mean of 9 points) | 1.50 degrees | **does not agree** |
| Largest lift, worst case: the wrong answer | see figure | see figure | +51.8 % (largest of 9 points) | for information |  |
| Largest lift without the wrong answer | see figure | see figure | 6.10 % (mean of 8 points) | for information |  |
| Largest lift without the wrong answer, worst case | see figure | see figure | +11.7 % (largest of 8 points) | for information |  |
| XFOIL's equations: largest lift, nine cases | see figure | see figure | 4.25 % (mean of 9 points) | for information |  |
| XFOIL's equations: angle of the largest lift | see figure | see figure | 2.12 degrees (mean of 9 points) | for information |  |
| Drag at all lifts that both sets reach | see figure | see figure | 7.15 % (mean of 61 points) | for information |  |
| The same, worst point | see figure | see figure | +29.5 % (largest of 61 points) | for information |  |
| XFOIL's equations: drag at the same lifts | see figure | see figure | 11.1 % (mean of 61 points) | for information |  |
| Against the first tables, of 1995: drag | see figure | see figure | 12.4 % (mean of 61 points) | for information |  |
| Against the first tables, of 1995: drag, XFOIL's equations | see figure | see figure | 18.1 % (mean of 61 points) | for information |  |
<!-- end of results -->

Limits: none was written before the runs, so this folder's common limits apply.

![Drag against lift](results/drag.png)

![Largest lift, and the wrong answer](results/largest_lift.png)

## What to keep in mind
- **One wrong answer was called converged.** E387, Re 203 800, 13 degrees: lift 1.86 with a drag of 0.0085, after 1.45 and 0.064 at 12 degrees. No real flow does that. In steps of a quarter degree the lift falls instead, to 1.34 at 12.75 degrees. The answer counts here as the computed largest lift, 52 % too high, because a user would have taken it. That of the [NACA 0009](../largest_lift_twelve_sections/README.md) is of the same kind. **Answers of this kind near the stall are still possible in the main version.** A first cure let one through for the E387 at 203 000, a second one for the NACA 0009 at 6.45 million; a third is under test (2 January 2027). The first cure leaves 1,502 of the 1,504 angles of this case and of the [ten sections](../largest_lift_ten_more_sections/README.md) as they are; the other two are the wrong one and the one behind it. Look at the drag beside the lift all the same: a sudden gain of lift with a fall in drag is never right near the stall.
- **For the largest lift XFOIL's equations are better here:** 4.3 % against 11 %, or against 6.1 % without the wrong answer.
- **The first top is a shaky measure for the E387.** At Re 102 000 and 153 000 its computed curve dips by 4 and 2 % at 9 degrees, then rises again to a second top 14 to 15 % above the measured one.
- **The gain in drag has an exception.** At low lift the default gives too much: SD7037 at Re 102 000 and lift 0.3 by 30 %, at Re 204 000 and lift 0.2 by 26 %. In 11 of 61 points XFOIL's equations are nearer.
- **Two versions of the measurements.** The book of 1995 prints drags that are 8 % higher on average. The university replaced them in 1997 and calls them obsolete. The last two rows use them: both sets of equations look worse, the order stays the same.
- **The limits are judged with values read after the runs.** The reviewer had read the drag from the book before the runs, and as the largest lift the last point of each drag run, which lies below the top. The tables of 1997 were read for this page afterwards; the runs were not changed.
- **The E387 model was not quite an E387.** The book says that it had less camber and a slight twist. We computed the section as designed.
- The reviewer's figures against the book of 1995 were computed a second time, with the same result. The number of panels was not varied.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables, repeated a part of the calculation with the same result.

## Repeat it
From the repository's folder, one processor core, a few minutes for each section:

```
julia --project=third_party/JXfoil Validation/panel_method/low_reynolds_three_sections/setup/run_polars.jl my_results "SD7037"
```

Without a name all three run. Settings: [`setup/run.toml`](setup/run.toml).
