# RAE 2822, Case 6: supercritical section with a shock, Mach 0.73

**In one sentence:** at the free-air conditions usually taken for this case the solver finds the right kind of flow and a drag within 8 %, but the lift is 6 % too low and the shock stands 4 % of the chord too far forward; at the angle that the report's own wall formula gives, the lift is right, but the shock still stands 3 % too far forward, and why is open.

## What is tested
A section for fast flight, just above its design point: the flow over the upper side is supersonic up to the middle of the chord and ends in a shock. Lift, drag and moment depend on where that shock stands.

## The reference
Cook, McDonald and Firmin, AGARD AR-138 (1979): wall pressures at 103 holes, normal force, moment and, from the wake, drag, in the 8 ft by 6 ft tunnel at Farnborough. Transition was fixed at 3 % of the chord. Setting errors 0.01 degrees and 0.001 in Mach number, without the influence of the tunnel walls. See [the sources](reference/SOURCES.md).

## Our calculation
| | |
|---|---|
| Solver | transonic solver, steady march (implicit, double precision, on the processor), SST turbulence model, Airfoil Lab's face flux |
| Flow | Mach 0.729, 2.31 degrees, Re 6.5 million: NASA's free-air conditions for this case, against Mach 0.725 and 2.92 degrees in the tunnel. A second run at 2.54 degrees, the angle of the report's own formula |
| Transition | fixed at 3 % of the chord on both sides |
| Mesh | 196,608 cells, far boundary at 30 chords, first cell 2.9e-6 chords high |
| Run | 133 steps on the finest mesh, 530 s with 12 threads; remaining imbalance of the flow equations 5e-8 of its starting value. At 2.54 degrees: 141 steps, 18 minutes with 8 threads, 3e-8 |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Normal force | 0.743 | 0.700 | -5.82 % | 5.00 % | **does not agree** |
| Drag | 0.0127 | 0.0117 | -7.63 % | 10.0 % | agrees |
| Pitching moment about the quarter chord | -0.0950 | -0.0853 | +0.00975 | 0.0100 | agrees |
| Shock position, upper side | 0.578 chord | 0.537 chord | -0.0410 chord | 0.0200 chord | **does not agree** |
| Pressure coefficient, all taps | see figure | see figure | 0.0354 (mean of 103 points) | 0.0500 | agrees |
| Pressure coefficient, taps of the upper side | see figure | see figure | 0.0588 (mean of 53 of 54 points) | for information |  |
| Pressure coefficient, upper side, worst tap (at the shock) | see figure | see figure | +0.381 (largest of 53 of 54 points) | for information |  |
| Lowest pressure coefficient on the upper side | -1.22 | -1.15 | +0.0673 | 0.100 | agrees |
| Normal force, against the tunnel's value corrected for its walls | 0.728 | 0.700 | -3.83 % | for information |  |
| Pitching moment, against the tunnel's value corrected for its walls | -0.0912 | -0.0853 | +0.00595 | for information |  |
| At 2.54 degrees: normal force | 0.743 | 0.744 | +0.121 % | for information |  |
| At 2.54 degrees: normal force, against the corrected value | 0.728 | 0.744 | +2.24 % | for information |  |
| At 2.54 degrees: drag | 0.0127 | 0.0131 | +2.85 % | for information |  |
| At 2.54 degrees: pitching moment | -0.0950 | -0.0851 | +0.00995 | for information |  |
| At 2.54 degrees: pitching moment, against the corrected value | -0.0912 | -0.0851 | +0.00615 | for information |  |
| At 2.54 degrees: shock position | 0.578 chord | 0.545 chord | -0.0327 chord | for information |  |
| At 2.54 degrees: pressure coefficient, all taps | see figure | see figure | 0.0398 (mean of 103 points) | for information |  |
| Option, Spalart-Allmaras model: normal force | 0.743 | 0.710 | -4.43 % | for information |  |
| Option, Spalart-Allmaras model: drag | 0.0127 | 0.0123 | -3.38 % | for information |  |
| Option, Spalart-Allmaras model: shock position | 0.578 chord | 0.542 chord | -0.0363 chord | for information |  |
| Mesh check: lift on 196,608 cells against 49,152 | 0.696 | 0.700 | +0.597 % | for information |  |
| Mesh check: shock position on 196,608 cells against 49,152 | 0.535 chord | 0.537 chord | +0.00220 chord | for information |  |
<!-- end of results -->

Limits: for the pressures, the suction peak and the shock they were written before the run (shock 0.02 of the chord, stricter than this folder's common 0.03, which it misses as well). For normal force, drag and moment the common limits apply ([list](../../README.md)).

![Wall pressure](results/pressures.png)

![Mach number around the section](results/mach.png)

## What to keep in mind
- **The angle explains the lift, but only a fifth of the shock's error.** With the report's own formula for the slotted walls (page A6-6, item 6.2.1) the tunnel's 2.92 degrees become 2.54, not the 2.31 of NASA's page. At 2.54 degrees the lift is right within 0.2 % and the drag within 3 %, but the shock still stands 0.033 of the chord too far forward instead of 0.041, and the pressures as a whole lie further from the taps (0.040 on average instead of 0.035). The rest is open. The run at 2.31 degrees decides, as it did before the other one was made.
- **The measured lift and moment carry no wall correction** (item 6.3.4). Item 6.2.1 gives it: normal force 0.728 instead of 0.743, moment -0.0912 instead of -0.0950, with constants printed for Mach 0.725, the tunnel's here. Our stream has no walls, so the corrected values are the comparison of like with like: the lift is then 3.8 % too low at 2.31 degrees and 2.2 % too high at 2.54. The report has no such correction for the single pressures. We saw this only after the results were known, so the printed values still decide. The shock misses its limit either way.
- The Mach number 0.729 is NASA's. The report gives no reason for going 0.004 above the tunnel's: its entry for the blockage is "set to zero by selecting slot width" (item 6.2.2).
- The mesh is not the reason: from 49,152 to 196,608 cells the lift moves by 0.6 % and the shock by 0.2 % of the chord.
- Nor is the turbulence model the whole reason: the Spalart-Allmaras model moves the shock back by only 0.5 % of the chord.
- The mean pressure distance over all taps is inside its limit because the lower side fits well. On the upper side alone it is 0.059, and at the tap at 0.525 of the chord, which lies in our shock but still ahead of the tunnel's, 0.38.
- With the older face flux (the command-line program's default when these runs were made) the shock stands another 0.4 % of the chord further forward and the drag is 1.5 % higher.
- The measured force is the normal force; ours is compared as a normal force too. It differs from the lift by 0.01 % here.
- The method, the script and the reading of this comparison were reviewed independently before the option was published, but the numbers of this page have not been recomputed by the reviewer.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables, compared a sample of the reference values with their source, traced a sample of our numbers to the raw files and worked out derived figures again. The corrections asked for were made the same day and have not been reviewed again.

## Repeat it
From the repository's folder, on the processor, about 10 minutes with 12 threads:

```
bash Validation/transonic/rae2822_case6/setup/run.sh my_results 12
```
For the run at 2.54 degrees set `export JOB_ALPHA=2.54` first. The script names the face flux and every setting. It writes `summary.toml` (loads, mesh levels, residuals) and `surface.csv` (wall pressure and friction).
