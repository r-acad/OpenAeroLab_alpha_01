# RAE 2822, Case 9: supercritical section with a strong shock, Mach 0.73

**In one sentence:** at the usual free-air conditions of this standard case the solver gives the lift within 2 %, the drag within 3 % and the shock within 2 % of the chord; only the pitching moment misses its limit, by 5 % of that limit, and it does so against the measured value as printed, which holds no correction for the tunnel walls.

## What is tested
A standard test of programs for transonic sections. The flow over the upper side becomes supersonic at the nose, stays so over half the chord and ends in a strong shock, behind which the boundary layer grows quickly.

## The reference
Cook, McDonald and Firmin, AGARD AR-138 (1979): wall pressures, normal force, moment and, from the wake, drag, in the 8 ft by 6 ft tunnel at Farnborough. Transition was fixed at 3 % of the chord. See [the sources](reference/SOURCES.md).

## Our calculation
| | |
|---|---|
| Solver | transonic solver, steady march (implicit, double precision, on the processor), SST turbulence model, Airfoil Lab's face flux |
| Flow | Mach 0.734, 2.79 degrees, Re 6.5 million: the free-air conditions most programs use for this case, against Mach 0.730 and 3.19 degrees in the tunnel |
| Transition | fixed at 3 % of the chord on both sides |
| Mesh | 196,608 cells, far boundary at 30 chords |
| Runs | 180 steps on this mesh, 23 minutes with 8 threads on a busy machine; remaining imbalance of the flow equations 1e-8 to 1e-7 of its starting value. The same on 786,432 cells: 245 steps, 87 minutes |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Normal force | 0.803 | 0.790 | -1.66 % | 5.00 % | agrees |
| Drag | 0.0168 | 0.0172 | +2.33 % | 10.0 % | agrees |
| Pitching moment about the quarter chord | -0.0990 | -0.0885 | +0.0105 | 0.0100 | **does not agree** |
| Shock position, upper side | 0.597 chord | 0.581 chord | -0.0166 chord | 0.0300 chord | agrees |
| Pressure coefficient, all taps | see figure | see figure | 0.0334 (mean of 102 points) | 0.0500 | agrees |
| Pressure coefficient, taps of the upper side | see figure | see figure | 0.0540 (mean of 52 points) | for information |  |
| Pressure coefficient, upper side, worst tap (near the nose, at 0.027 of the chord) | see figure | see figure | -0.283 (largest of 52 points) | for information |  |
| Lowest pressure coefficient on the upper side | -1.31 | -1.30 | +0.0146 | for information |  |
| Normal force, against the tunnel's value corrected for its walls | 0.786 | 0.790 | +0.456 % | for information |  |
| Pitching moment, against the tunnel's value corrected for its walls | -0.0948 | -0.0885 | +0.00630 | for information |  |
| Mesh check: lift on 196,608 cells against 49,152 | 0.784 | 0.790 | +0.716 % | for information |  |
| Mesh check: drag on 196,608 cells against 49,152 | 0.0170 | 0.0172 | +1.35 % | for information |  |
| Mesh check: shock position on 196,608 cells against 49,152 | 0.577 chord | 0.581 chord | +0.00340 chord | for information |  |
| Mesh of 786,432 cells: normal force | 0.803 | 0.790 | -1.66 % | for information |  |
| Mesh of 786,432 cells: drag | 0.0168 | 0.0172 | +2.19 % | for information |  |
| Mesh of 786,432 cells: pitching moment | -0.0990 | -0.0883 | +0.0107 | for information |  |
| Mesh of 786,432 cells: shock position | 0.597 chord | 0.581 chord | -0.0163 chord | for information |  |
<!-- end of results -->

Limits: the common ones ([list](../../README.md)), written down for this case before the run.

![Wall pressure](results/pressures.png)

![Mach number around the section](results/mach.png)

## What to keep in mind
- **The pressure behind the shock recovers too fast.** From the shock to the trailing edge our pressure on the upper side lies above the measured one, and the shock stands 1.7 % of the chord too far forward. Both take nose-down moment away. From 0.04 of the chord to the shock, and on the lower side, the curves lie close to the taps. The worst tap, at 0.027 of the chord, stands out from its own neighbours.
- **The wind tunnel's walls.** The angle in the tunnel was 3.19 degrees. The report's own formula for the influence of the walls (page A6-6, item 6.2.1) turns it into 2.78, which supports the 2.79 used here. The Mach number 0.734 instead of 0.730 is the custom of later users, not the report's, whose entry for the blockage is "set to zero by selecting slot width" (item 6.2.2).
- **Like against like, every quantity would be inside.** Item 6.2.1 corrects the measured lift and moment as well, and the report's tables are without it (item 6.3.4): normal force 0.786 instead of 0.803, moment -0.0948 instead of -0.0990. Since our angle is the corrected one, this is the comparison of like with like: the lift is then 0.5 % too high and the moment 0.0063 off. The report has no such correction for the single pressures. We saw this only after the results were known, so the printed values still decide and the verdict stays. The constants of the correction are printed for Mach 0.725, not 0.730.
- **How much the mesh adds is not settled.** On four times as many cells the lift moves by 0.01 %, the drag by 0.1 %, the shock by 0.03 % of the chord and the moment by 0.0002; against the printed value the moment stays outside its limit. But that mesh is not finer everywhere: its cells along the nose are only 5 % shorter and those at the trailing edge 13 %, and the cells grow away from the wall as fast as before. A mesh that is alike everywhere, with half as many cells each way, gives 0.47 % less lift and 1.4 % less drag, and its run was stopped before the loads had settled.
- The same solver does worse on [Case 6](../rae2822_case6/README.md): there the shock stands 3 to 4 % of the chord too far forward at either of two angles.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables, compared a sample of the reference values with their source, traced a sample of our numbers to the raw files and worked out derived figures again. The corrections asked for were made the same day and have not been reviewed again.

## Repeat it
From the repository's folder, on the processor, about 25 minutes with 8 threads:

```
bash Validation/transonic/rae2822_case9/setup/run.sh my_results 8
```
