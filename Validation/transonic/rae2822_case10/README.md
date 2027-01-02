# RAE 2822, Case 10: a stronger shock, Mach 0.75

**In one sentence:** the solver gives the lift within 2 %, the drag within 1 % and the shock within 2 % of the chord, and the pitching moment misses its limit by a hair; against the measured values corrected for the tunnel walls, the comparison of like with like, the lift is 4 % too high and the moment inside.

## What is tested
The highest Mach number of the three cases of this section in this folder. The shock is strong enough to separate the boundary layer: in our flow it leaves the wall at 0.571 of the chord and comes back at 0.686, against 0.554 to 0.587 in [Case 9](../rae2822_case9/README.md).

## The reference
Cook, McDonald and Firmin, AGARD AR-138 (1979): wall pressures, normal force, moment and, from the wake, drag, in the 8 ft by 6 ft tunnel at Farnborough. Transition was fixed at 3 % of the chord. See [the sources](reference/SOURCES.md).

## Our calculation
| | |
|---|---|
| Solver | transonic solver, steady march (implicit, double precision, on the processor), SST turbulence model, Airfoil Lab's face flux |
| Flow | Mach 0.750 as in the tunnel, 2.81 degrees (the tunnel's 3.19 with the report's own correction for its walls), Re 6.2 million |
| Transition | fixed at 3 % of the chord on both sides |
| Mesh | 196,608 cells, far boundary at 30 chords |
| Runs | two: Mach 0.750, and Mach 0.754 as often used for this case. The second took 173 steps on the finest mesh, 23 minutes with 8 threads on a busy machine; remaining imbalance of the flow equations 1e-8 of its starting value |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Normal force | 0.743 | 0.756 | +1.80 % | 5.00 % | agrees |
| Drag | 0.0242 | 0.0242 | -0.158 % | 10.0 % | agrees |
| Pitching moment about the quarter chord | -0.106 | -0.0953 | +0.0107 | 0.0100 | **does not agree** |
| Shock position, upper side | 0.616 chord | 0.631 chord | +0.0146 chord | 0.0300 chord | agrees |
| Pressure coefficient, all taps | see figure | see figure | 0.0466 (mean of 103 points) | 0.0500 | agrees |
| Pressure coefficient, taps of the upper side | see figure | see figure | 0.0708 (mean of 52 points) | for information |  |
| Pressure coefficient, upper side, worst tap (near the nose, at 0.027 of the chord) | see figure | see figure | -0.363 (largest of 52 points) | for information |  |
| Normal force, against the tunnel's value corrected for its walls | 0.726 | 0.756 | +4.14 % | for information |  |
| Pitching moment, against the tunnel's value corrected for its walls | -0.102 | -0.0953 | +0.00645 | for information |  |
| At Mach 0.754: normal force | 0.743 | 0.742 | -0.178 % | for information |  |
| At Mach 0.754: drag | 0.0242 | 0.0257 | +6.36 % | for information |  |
| At Mach 0.754: pitching moment about the quarter chord | -0.106 | -0.0964 | +0.00961 | for information |  |
| At Mach 0.754: shock position, upper side | 0.623 chord | 0.638 chord | +0.0150 chord | for information |  |
| At Mach 0.754: pressure coefficient, all taps | see figure | see figure | 0.0395 (mean of 103 points) | for information |  |
| At Mach 0.754: pressure coefficient, taps of the upper side | see figure | see figure | 0.0635 (mean of 52 points) | for information |  |
| At Mach 0.754: pressure coefficient, upper side, worst tap (near the nose, at 0.027 of the chord) | see figure | see figure | -0.328 (largest of 52 points) | for information |  |
| At Mach 0.754: lowest pressure coefficient on the upper side | -1.26 | -1.28 | -0.0200 | for information |  |
| Mesh check at Mach 0.754: lift on 196,608 cells against 49,152 | 0.738 | 0.741 | +0.483 % | for information |  |
| Mesh check at Mach 0.754: drag on 196,608 cells against 49,152 | 0.0255 | 0.0257 | +1.05 % | for information |  |
| Mesh check at Mach 0.754: shock position on 196,608 cells against 49,152 | 0.637 chord | 0.638 chord | +0.000600 chord | for information |  |
<!-- end of results -->

Limits: the common ones ([list](../../README.md)), written down for this case before the run.

![Wall pressure](results/pressures.png)

![Mach number around the section](results/mach.png)

## What to keep in mind
- **The lift is less good than it looks.** The steep rise of the pressure stands about 2 % of the chord too far back, which adds lift; from 0.7 of the chord to the trailing edge the pressure recovers too far, which takes lift and nose-down moment away. Against the printed value the two errors nearly cancel in the lift; against the corrected one too much lift remains.
- **The measured lift and moment carry no wall correction** (item 6.3.4). Item 6.2.1 gives it: normal force 0.726 instead of 0.743, moment -0.1018 instead of -0.1060, with constants printed for Mach 0.725, not 0.750. Since our angle is the corrected one, this is the comparison of like with like. The lift is then 4.1 % too high and the moment 0.0065 off; every quantity would be inside. The report has no such correction for the single pressures. We saw this only after the results were known, so the printed values still decide and the verdict stays.
- The worst tap, at 0.027 of the chord, stands out from its own neighbours.
- **Two Mach numbers, and why the verdict uses the less kind one.** The report's own formula for the tunnel walls (page A6-6) turns the 3.19 degrees of the tunnel into the 2.81 used here. It gives no correction of the Mach number; its entry for the blockage is "set to zero by selecting slot width" (item 6.2.2). The plan written before the runs had it the other way round: 0.754 was to decide, because Cases 6 and 9 are commonly computed 0.004 above the tunnel's value, and 0.750 was for information. We found no source for 0.754 in this case and changed the plan when both results were known. At 0.754 all five measures lie inside their limits, the moment by 0.0004; at 0.750 the moment misses by 0.0007.
- The picture of the flow and the mesh check are from the runs at Mach 0.754.
- "Shock position" is where the pressure passes the sonic value. In this case that lies in the slow rise behind the steep one, for the taps as well as for us.
- From 49,152 to 196,608 cells the lift moves by 0.5 %, the drag by 1 % and the shock not at all.
- Other runs of this case with this solver were known before this one and lay inside the limits; the limits are the folder's common ones.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables, compared a sample of the reference values with their source, traced a sample of our numbers to the raw files and worked out derived figures again. The corrections asked for were made the same day and have not been reviewed again.

## Repeat it
From the repository's folder, on the processor, about 25 minutes with 8 threads:

```
bash Validation/transonic/rae2822_case10/setup/run.sh my_results 8
```
