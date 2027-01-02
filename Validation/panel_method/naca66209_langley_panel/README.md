# NACA 66-209 at Re 3 to 9 million, smooth and rough, panel method against the Langley tunnel

**In one sentence:** on the smooth section the panel method finds the drag within about 3 % at Re 6 and 9 million and misses the limit narrowly at 3 million; with a rough nose its drag is 19 % too low, because it can make the flow turbulent early but knows nothing of the grains themselves.

## What is tested
Drag at a given lift of a thin section of the 66 series, the family many hydrofoils come from. This one is close to the [9 % section](../../hydrofoil_and_cavitation/naca66mod_9pc_wetted/README.md) whose drag in a water tunnel lies far above ours. The same shape of section in a quiet wind tunnel shows whether our drag or that tunnel is the odd one out.

## The reference
The low-turbulence pressure tunnel of NASA's forerunner at Langley, printed in 1945 as one page per section. Read from the printed curves, to about 0.0001 in drag and 0.01 in lift. "Rough" means grains of 0.011 inch on a 24-inch chord over the first 8 % of the surface on both sides. See [the sources](reference/SOURCES.md).

## Our calculation
| | |
|---|---|
| Solver | panel method JXfoil, the version in the repository on 1 January 2027 |
| Equations | **the default (XFOIL's with [three published changes](../largest_lift_twelve_sections/reference/SOURCES.md))**; the last rows with XFOIL's own |
| Section | the report's table of ordinates, joined by a smooth curve, sharp trailing edge |
| Smooth | transition predicted, disturbance level Ncrit 9 |
| Rough | a smooth surface, turbulent from 1 % of the chord on both sides |
| Panels, stream | 160 panels, Mach 0, -4.5 to 10 degrees |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Drag at the same lift, smooth, Re 3 million | see figure | see figure | 10.5 % (mean of 10 of 12 points) | 10.0 % | **does not agree** |
| Drag at the same lift, smooth, Re 6 million | see figure | see figure | 2.87 % (mean of 6 points) | 10.0 % | agrees |
| Drag at the same lift, smooth, Re 9 million | see figure | see figure | 3.29 % (mean of 5 points) | 10.0 % | agrees |
| Drag at the same lift, rough nose, Re 6 million | see figure | see figure | 18.9 % (mean of 8 points) | 10.0 % | **does not agree** |
| Smooth, Re 3 million, above the low-drag range (lift from 0.44 up) | see figure | see figure | 3.08 % (mean of 4 points) | for information |  |
| XFOIL's equations, smooth, Re 3 million | see figure | see figure | 7.94 % (mean of 10 of 12 points) | for information |  |
| XFOIL's equations, smooth, Re 6 million | see figure | see figure | 6.59 % (mean of 6 points) | for information |  |
| XFOIL's equations, smooth, Re 9 million | see figure | see figure | 7.99 % (mean of 5 points) | for information |  |
| XFOIL's equations, rough nose, Re 6 million | see figure | see figure | 22.6 % (mean of 8 points) | for information |  |
<!-- end of results -->

Limits: the common ones of this folder ([list](../../README.md)).

![Drag against lift](results/drag.png)

## What to keep in mind
- **This answers the question about the water tunnel in part, for a smooth nose.** At a lift of about 0.6 the wind tunnel measured 0.0080 on this smooth section at Re 3 million; the water tunnel of 1987 measured 0.0132 on its smooth section at Re 2 million. The gap is 65 %; the lower Reynolds number is worth about 8 % by the usual rule for friction. Our program stands with the wind tunnel.
- **The sections are alike, not the same:** both are 9 % thick, but the camber line, the camber and the edge differ.
- **Roughness is a real gap in all our solvers.** Turbulent flow from the nose is not enough: the grains add drag of their own, 13 to 22 % up to a lift of 0.56 and 36 % at 0.75. At the lifts of the water tunnel's rough model at 2 and 4 degrees that is 0.0017 and 0.0036 of drag, against a gap of 0.0035 and 0.0042 there: half of it or more.
- At Re 3 million nearly all of the error sits in the narrow range of low drag, where long laminar flow is kept (lift 0.05 to 0.36): there ours is up to 46 % too high. Outside it the error is 3 %.
- The dip of our rough curve at a lift of 0.85 is not physical: there the point where the stream divides moves behind the place where the flow is made turbulent. No measured point lies there.
- XFOIL's own equations give less drag than the default at every point: better at Re 3 million, worse at 6 and 9 million and with roughness.
- Points the curves of the other Reynolds numbers hide were not read. At 6 and 9 million the table therefore starts at a lift of 0.44.
- Lift at a given angle is in the report but was not read and is not compared.
- Nobody else has checked the points read from the curves.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables, compared a sample of the reference values with their source and repeated a part of the calculation with the same result.

## Repeat it
From the repository's folder, one processor core, about five minutes:

```
julia --project=third_party/JXfoil Validation/panel_method/naca66209_langley_panel/setup/run_polars.jl my_results
```

The settings are in `setup/run.toml`.
