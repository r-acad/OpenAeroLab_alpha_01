# NACA 0012: wall pressure in the NPL tunnel, Re 2.9 million

**In one sentence:** behind the first 5 % of the chord the computed pressure on the upper side follows the measured one closely at 0, 10 and 15 degrees; at the nose, where it changes fastest, single readings differ by 0.2 to 0.6 in pressure coefficient at 10 degrees and by up to 1.1 at 15, and at 10 degrees this takes the mean distance to 0.077 where 0.05 is allowed.

## What is tested
The pressure along the upper side of a well-known section, without lift, at a moderate angle and close to the stall. Pressure shows where lift comes from, and whether it is right for the right reason.

## The reference
Tests by Gregory and O'Reilly in the 13 by 9 foot tunnel of the National Physical Laboratory (ARC R&M 3726, 1970), smooth surface, as read from a photocopy by NASA's Turbulence Modeling Resource. Upper side only. See [the sources](reference/SOURCES.md).

## Our calculation
| | |
|---|---|
| Solver | low-speed solver, SST turbulence model |
| Run at 10 degrees | 10.00 degrees, turbulent from the nose, run in November 2026 with the time march of that version until nothing changed any more (1,481 steps) |
| Further runs | 0, 10.20 and 15.13 degrees with predicted transition, disturbance level Ncrit 6, steady march, 26 December 2026 |
| Stream | Re 2.88 million |
| Mesh | Airfoil Lab's Standard mesh, 73,728 cells, sharp trailing edge, far boundary open |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| 10 degrees, turbulent from the nose: pressure coefficient, mean distance | see figure | see figure | 0.0768 (mean of 22 of 24 points) | 0.0500 | **does not agree** |
| 10 degrees, turbulent from the nose: lowest pressure coefficient | -5.24 | -5.44 | -0.198 | 0.250 | agrees |
| 0 degrees, predicted transition: pressure coefficient, mean distance | see figure | see figure | 0.0338 (mean of 23 of 25 points) | 0.0500 | agrees |
| 10 degrees, predicted transition (ours at 10.2): pressure coefficient, mean distance | see figure | see figure | 0.0593 (mean of 22 of 24 points) | for information |  |
| 10 degrees, predicted transition (ours at 10.2): lowest pressure coefficient | -5.24 | -5.64 | -0.403 | for information |  |
| 15 degrees, predicted transition (ours at 15.13): pressure coefficient, mean distance | see figure | see figure | 0.169 (mean of 22 of 24 points) | for information |  |
| 15 degrees, predicted transition (ours at 15.13), behind 5 % of the chord: mean distance | see figure | see figure | 0.0348 (mean of 16 points) | for information |  |
| 15 degrees, predicted transition (ours at 15.13): lowest pressure coefficient | -10.2 | -10.7 | -0.510 | for information |  |
<!-- end of results -->

Limits: for the mean distance the common one of this folder, 0.05 ([list](../../README.md)). It judges the two runs that stand at the tunnel's own angle: 10 degrees, turbulent from the nose, and 0 degrees with predicted transition. The others are for information, because their angle is not the tunnel's; both would miss it. For the run at 10 degrees wider limits had been written before it, meant as a coarse sieve: 0.10 for the mean distance and 0.25 for the lowest pressure. It met both. The second stands in the table, because the common list has none for a single pressure.

![Pressure along the upper side](results/pressure.png)

![The same near the nose](results/pressure_nose.png)

## What to keep in mind
- All of the excess at 10 degrees comes from the nose: over the first tenth of the chord the mean distance at 10 degrees is 0.20, behind it 0.02. The readings were taken from a photocopy, and near the nose a shift of 0.002 of the chord alone changes the pressure coefficient by about 0.2. At 10 degrees 22 of the 24 readings can be compared; the first and the last lie outside our outermost wall points.
- At 15 degrees two neighbouring readings near 1.5 % of the chord differ by 2.5. A laminar bubble was seen there in the tunnel. Our model has no bubble: it starts the turbulence where the laminar layer separates. At the trailing edge the tunnel's pressure stays flat at this angle, a sign that the flow has begun to separate there; ours still rises.
- With predicted transition no run at 10 or 15 degrees is on file, only at 10.20 and 15.13. Runs at exactly 0, 10 and 15 degrees, on the Standard and the Fine mesh, are queued; until then there is no mesh check.
- The run at 10 degrees is turbulent from the nose, the tunnel's surface was smooth. Transition there lies between 1 and 2 % of the chord; what this changes in the pressure the queued run will show.
- Only the upper side can be compared; the source gives no lower side.
- Ours is incompressible, the tunnel ran at Mach 0.16. Converted to that Mach number our lowest pressure at 10 degrees would be about 5 % stronger, further from the measured one.
-; the plan of the run at 10 degrees was reviewed before it.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables, compared a sample of the reference values with their source. The corrections asked for were made the same day and have not been reviewed again.

## Repeat it
From the repository's folder, with an NVIDIA card (about one minute an angle):

```
julia --project=third_party/JXfoil Validation/tools/run_low_speed.jl low_speed/naca0012_pressure_npl my_results
```

This gives predicted transition with today's version at the tunnel's own angles. For the run at 10 degrees in the table set `lowspeed_transition = "turbulent"`; the time march of November is no longer the program's way, the steady march reaches the same equations' solution. In Airfoil Lab: load [`setup/naca0012.dat`](setup/naca0012.dat), choose the low-speed solver and the same settings.
