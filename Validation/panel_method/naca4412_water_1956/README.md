# NACA 4412 in a water tunnel at Re 0.8 to 1.3 million, without vapour, panel method

**In one sentence:** in attached flow the panel method does not agree with this tunnel: its lift is 13 to 22 % higher and its drag mostly lower, and part of both gaps may belong to the tunnel's small model and unknown stream; the largest lift, at Re 0.8 million, comes out 3 % too low and 2 degrees early.

## What is tested
Lift and drag of a well-known section in water before any vapour appears, and its largest lift at one speed. The question behind it: is an older water tunnel a better judge of our drag than the [one of 1987](../../hydrofoil_and_cavitation/naca66mod_9pc_wetted/README.md)?

## The reference
Tests of 1956 in the High Speed Water Tunnel of the California Institute of Technology: a smooth model of 3 inches chord and only 2.9 inches width between two walls, on a force balance. The author corrected for the tunnel and for the drag of the mounting disk. Points measured again at 0 degrees differ by up to a quarter in drag. See [the sources](reference/SOURCES.md).

## Our calculation
| | |
|---|---|
| Solver | panel method JXfoil with its default equations, the version in the repository on 1 January 2027 |
| Transition | predicted; disturbance level Ncrit 9 (a quiet stream), and for information 3 (a turbulent one), because the tunnel's level is not known to us |
| Panels, stream | 160 panels, Mach 0, no tunnel walls |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Lift at the same angle, Re 0.80 million | see figure | see figure | 21.8 % (mean of 11 points) | 5.00 % | **does not agree** |
| Drag at the same lift, Re 0.80 million | see figure | see figure | 40.6 % (mean of 11 points) | 10.0 % | **does not agree** |
| Lift at the same angle, Re 1.09 million | see figure | see figure | 15.0 % (mean of 11 points) | 5.00 % | **does not agree** |
| Drag at the same lift, Re 1.09 million | see figure | see figure | 19.2 % (mean of 11 points) | 10.0 % | **does not agree** |
| Lift at the same angle, Re 1.31 million | see figure | see figure | 13.0 % (mean of 10 points) | 5.00 % | **does not agree** |
| Drag at the same lift, Re 1.31 million | see figure | see figure | 12.4 % (mean of 10 points) | 10.0 % | **does not agree** |
| Largest lift, Re 0.80 million | 1.38 | 1.34 | -2.88 % | 5.00 % | agrees |
| Angle of the largest lift, Re 0.80 million | 15.0 degrees | 13.0 degrees | -2.00 degrees | 1.50 degrees | **does not agree** |
| Lift at the same angle, Re 0.80 million, turbulent stream (Ncrit 3) | see figure | see figure | 14.1 % (mean of 11 points) | for information |  |
| Drag at the same lift, Re 0.80 million, turbulent stream (Ncrit 3) | see figure | see figure | 30.2 % (mean of 11 points) | for information |  |
| Lift at the same angle, Re 1.09 million, turbulent stream (Ncrit 3) | see figure | see figure | 8.82 % (mean of 11 points) | for information |  |
| Drag at the same lift, Re 1.09 million, turbulent stream (Ncrit 3) | see figure | see figure | 11.8 % (mean of 11 points) | for information |  |
| Lift at the same angle, Re 1.31 million, turbulent stream (Ncrit 3) | see figure | see figure | 6.54 % (mean of 10 points) | for information |  |
| Drag at the same lift, Re 1.31 million, turbulent stream (Ncrit 3) | see figure | see figure | 15.7 % (mean of 10 points) | for information |  |
| Largest lift, Re 0.80 million, turbulent stream (Ncrit 3) | 1.38 | 1.35 | -2.16 % | for information |  |
| Angle of the largest lift, Re 0.80 million, turbulent stream (Ncrit 3) | 15.0 degrees | 14.5 degrees | -0.500 degrees | for information |  |
<!-- end of results -->

Limits: the common ones of this folder ([list](../../README.md)).

![Lift and drag at Re 1.31 million](results/loads.png)

## What to keep in mind
- **No confirmation of our drag.** At Re 1.3 million and a lift below 0.6 it lies within a few per cent of most points; above a lift of 0.7 the tunnel's drag grows much faster, and at 0.8 million everything is far off.
- **The one row that agrees is no sign of a good curve.** At Re 0.8 million our lift is 0.16 too high at 5 degrees and 0.08 at 10; it crosses the measured curve at about 13 degrees, where ours has its top, and is 0.06 too low at 15, where the tunnel has its own (1.377, measured twice). Our top is flat, within 1 % from 12 to 14.5 degrees, so its angle means little. Our drag there is well below the tunnel's: at 15 degrees 0.054 against 0.09.
- **The stream decides much.** With a turbulent stream the lift error halves and the drag error changes its sign at 1.3 million. Since the true level is unknown, neither row proves anything, and the better one must not be picked.
- **The same pattern as in the other water tests:** less lift and, as lift grows, more drag than we compute. Side walls less than one chord apart act on the whole model.
- The report finds its drag in very good agreement with a wind tunnel up to 5 degrees and somewhat higher beyond; that wind-tunnel curve belongs to a higher Reynolds number.
- On the same section in a [wind tunnel at Re 3 million](../../low_speed/naca4412_re3m/README.md) our low-speed solver can be judged better.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables, compared a sample of the reference values with their source and repeated the calculation with the same result. The corrections asked for were made the same day and have not been reviewed again.

## Repeat it
From the repository's folder, one processor core, about four minutes:

```
julia --project=third_party/JXfoil Validation/panel_method/naca4412_water_1956/setup/run_polars.jl my_results
```

The settings are in `setup/run.toml`.
