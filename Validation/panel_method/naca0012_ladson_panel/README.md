# NACA 0012 at Re 2 to 9 million, panel method against Ladson's tunnel data

**In one sentence:** with strips the panel method finds the drag of the NACA 0012 within 5 % in the root mean square and the largest lift at Re 2 and 4 million within 3 %; without strips the drag is within 6 % at Re 2 million, but 6 to 27 % off at 4 to 9 million; and the lift rises 6 to 9 % too steeply with the angle, so that it is up to 0.09 too high at 10 degrees.

## What is tested
Lift, drag, largest lift and pitching moment of the best measured section there is, at four Reynolds numbers, with transition fixed by strips and free.

## The reference
Ladson's measurements in NASA Langley's low-turbulence pressure tunnel, NASA TM 4074, as printed in the report's tables. See [the sources](reference/SOURCES.md).

## Our calculation
| | |
|---|---|
| Solver | panel method JXfoil, the version in the repository on 1 January 2027 |
| Equations | **the default (XFOIL's with [three published changes](../largest_lift_twelve_sections/reference/SOURCES.md))**; the last rows with XFOIL's own |
| Strips | transition forced at 5 % of the chord on both sides, where the tunnel's grit was |
| Panels, stream | 160 panels, Mach 0.15, disturbance level Ncrit 9 |
| When | 1 January 2027. The same runs of 11 December 2026 used XFOIL's equations, then the default; the limits are those written for them |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Re 6 million, strips: lift to 10 degrees, root mean square | 0 | 0.0321 | +0.0321 | 0.0300 | **does not agree** |
| Re 6 million, strips: lift to 10 degrees, worst | 0 | 0.0606 | +0.0606 | 0.0500 | **does not agree** |
| Re 6 million, strips: slope of the lift | 0.109 | 0.116 | +6.24 % | 5.00 % | **does not agree** |
| Re 6 million, strips: drag to 8 degrees, root mean square | 0 per cent | 4.76 per cent | +4.76 per cent | 8.00 per cent | agrees |
| Re 6 million, strips: drag to 8 degrees, worst | 0 per cent | 10.6 per cent | +10.6 per cent | 15.0 per cent | agrees |
| Re 2 and 4 million, strips: lift, root mean square | 0 | 0.0429 | +0.0429 | 0.0300 | **does not agree** |
| Re 2 and 4 million, strips: lift, worst | 0 | 0.0866 | +0.0866 | 0.0500 | **does not agree** |
| Re 2 and 4 million, strips: slope, worse one | 0.105 | 0.114 | +8.57 % | 5.00 % | **does not agree** |
| Re 2 and 4 million, strips: drag, root mean square | 0 per cent | 4.78 per cent | +4.78 per cent | 8.00 per cent | agrees |
| Re 2 and 4 million, strips: drag, worst | 0 per cent | 8.82 per cent | +8.82 per cent | 15.0 per cent | agrees |
| Re 2 million, free: lift, root mean square | 0 | 0.0426 | +0.0426 | 0.0300 | **does not agree** |
| Re 2 million, free: lift, worst | 0 | 0.0905 | +0.0905 | 0.0500 | **does not agree** |
| Re 2 million, free: slope | 0.103 | 0.111 | +7.06 % | 5.00 % | **does not agree** |
| Re 2 million, free: drag, root mean square | 0 per cent | 6.13 per cent | +6.13 per cent | 12.0 per cent | agrees |
| Re 2 million, free: drag, worst | 0 per cent | -9.98 per cent | -9.98 per cent | 20.0 per cent | agrees |
| Re 4, 6, 9 million, free: lift near 10 degrees, worst | see figure | see figure | +0.0740 (largest of 3 points) | 0.0500 | **does not agree** |
| Re 4, 6, 9 million, free: drag near 0 degrees, worst | see figure | see figure | -17.0 % (largest of 3 points) | 20.0 % | agrees |
| Re 4, 6, 9 million, free: drag near 10 degrees, worst | see figure | see figure | +27.4 % (largest of 3 points) | 20.0 % | **does not agree** |
| Moment about the quarter chord near 10 degrees, worst of 9 | see figure | see figure | -0.00650 (largest of 9 points) | 0.00600 | **does not agree** |
| Re 2 million, strips: largest lift | 1.37 | 1.41 | +2.33 % | 5.00 % | agrees |
| Re 2 million, strips: its angle | 15.2 degrees | 15.2 degrees | 0 degrees | 1.50 degrees | agrees |
| Re 4 million, strips: largest lift | 1.57 | 1.55 | -0.937 % | 5.00 % | agrees |
| Re 4 million, strips: its angle | 17.3 degrees | 16.1 degrees | -1.11 degrees | 1.50 degrees | agrees |
| Re 6 million, strips: largest lift (used to choose the equations) | 1.62 | 1.63 | +0.244 % | for information |  |
| Re 6 million, strips: its angle | 17.2 degrees | 16.3 degrees | -0.837 degrees | for information |  |
| Re 4 million, strips of finer grit (No. 120): largest lift | 1.59 | 1.55 | -2.48 % | for information |  |
| The same: its angle | 17.3 degrees | 16.2 degrees | -1.04 degrees | for information |  |
| Re 2 million, free: largest lift | 1.41 | 1.41 | -0.0639 % | for information |  |
| Re 4, 6, 9 million, free: drag, root mean square of all six points | 0 per cent | 16.2 per cent | +16.2 per cent | for information |  |
| XFOIL's equations, Re 6 million, strips: lift, worst | 0 | 0.0634 | +0.0634 | for information |  |
| XFOIL's equations, Re 6 million, strips: drag, root mean square | 0 per cent | 2.96 per cent | +2.96 per cent | for information |  |
| XFOIL's equations, Re 6 million, strips: largest lift | 1.62 | 1.75 | +7.74 % | for information |  |
| XFOIL's equations, Re 2 million, strips: largest lift | 1.37 | 1.51 | +10.0 % | for information |  |
| XFOIL's equations, Re 4 million, strips: largest lift | 1.57 | 1.68 | +6.74 % | for information |  |
| XFOIL's equations, Re 2 million, free: drag, root mean square | 0 per cent | 10.2 per cent | +10.2 per cent | for information |  |
<!-- end of results -->

Limits: written on 11 December 2026 before the first runs and kept for the repeated ones, with two additions of the evening of 1 January 2027. The largest lift at Re 2 and 4 million has this folder's common limits ([list](../../README.md)); the December text had none for it, and 10 % at 6 million. The drag near 10 degrees without strips has the limit written for the drag near 0 degrees.

![Lift and drag](results/polar_re6m.png)

## What to keep in mind
- **Every limit on the lift and its slope is missed**, the first by little. XFOIL's equations miss them too, and the program XFOIL gives the same lift ([comparison](../xfoil_polars/README.md)): this is the method, not our way of solving it. The tunnel's values are corrected for its walls by about 2 %.
- **Largest lift, for the program:** with strips it is 2 % too high at Re 2 million, and at 4 million 1 % too low against one grit and 2 % too low against a finer one, at most 1.1 degrees early; without strips at 2 million it is right within 0.1 %. XFOIL's equations give 10 and 7 % too much with strips. These measured values had no part in choosing the equations. **Against it:** the same section at 6 million was one of the seven that did (its row has no limit), so this is no proof for other sections. On sections that had no part the largest lift comes out 9 % too high on average ([twelve sections](../largest_lift_twelve_sections/README.md)).
- **Behind the top the two part.** With strips the tunnel's lift falls from 1.37 to 1.07 within one degree at Re 2 million, and from 1.57 to 0.99 at 4 million; ours falls slowly, to 1.34 and 1.45 at the same angles.
- **Drag near 10 degrees without strips, against the program:** 27 % too high at Re 4 million, 6 % at 6 and 9 million. The tunnel scatters there: its drag at 10.02 degrees, 0.00934, lies below its own value at 8.17 degrees, 0.00985. How much of the 27 % this explains cannot be said from the table.
- **Against the same data XFOIL's equations give the better drag with strips** (3.0 instead of 4.8 %), and the worse drag without (10.2 instead of 6.1 %).
- Without strips the drag near zero lift is 14 to 17 % too low at 4 to 9 million. The report says that the stream was probably more turbulent than it had been; our Ncrit 9 supposes a quiet one.
- The moment misses its limit at one of nine points, by 0.0005.
- Above 15 degrees the stagnation point on the lower side moves behind the strip. The program then treats the whole lower side as laminar, which the tunnel's model surely was not. Our largest lifts with strips at 4 and 6 million are of this kind, the one at 2 million is not.
- The December comparison at 6 million was recomputed by an independent reviewer.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables, compared a sample of the reference values with their source, worked out derived figures again and repeated the calculation with the same result. The corrections asked for were made the same day and have not been reviewed again.

## Repeat it
From the repository's folder, one processor core, about three minutes:

```
julia --project=third_party/JXfoil Validation/panel_method/naca0012_ladson_panel/setup/run_polars.jl my_results
```

The settings are in `setup/run.toml`.
