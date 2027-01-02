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
| Runs | 180 steps on this mesh, 23 minutes with 8 threads on a busy machine; remaining imbalance of the flow equations 1e-8 to 1e-7 of its starting value. |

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
| Mesh family: lift on 196,608 cells against 49,152 | 0.787 | 0.791 | +0.458 % | for information |  |
| Mesh family: drag on 196,608 cells against 49,152 | 0.0170 | 0.0172 | +1.06 % | for information |  |
| Mesh family: shock position on 196,608 cells against 49,152 | 0.578 chord | 0.581 chord | +0.00250 chord | for information |  |
| Mesh family: lift on 786,432 cells against 196,608 | 0.791 | 0.791 | +0.0331 % | for information |  |
| Mesh family: drag on 786,432 cells against 196,608 | 0.0172 | 0.0173 | +0.412 % | for information |  |
| Mesh family: shock position on 786,432 cells against 196,608 | 0.581 chord | 0.581 chord | +0.000400 chord | for information |  |
<!-- end of results -->

Limits: the common ones ([list](../../README.md)), written down for this case before the run.

![Wall pressure](results/pressures.png)

![Mach number around the section](results/mach.png)

## What to keep in mind
- **The pressure behind the shock recovers too fast.** From the shock to the trailing edge our pressure on the upper side lies above the measured one, and the shock stands 1.7 % of the chord too far forward. Both take nose-down moment away. From 0.04 of the chord to the shock, and on the lower side, the curves lie close to the taps. The worst tap, at 0.027 of the chord, stands out from its own neighbours.
- **The wind tunnel's walls.** The angle in the tunnel was 3.19 degrees. The report's own formula for the influence of the walls (page A6-6, item 6.2.1) turns it into 2.78, which supports the 2.79 used here. The Mach number 0.734 instead of 0.730 is the custom of later users, not the report's, whose entry for the blockage is "set to zero by selecting slot width" (item 6.2.2).
- **Like against like, every quantity would be inside.** Item 6.2.1 corrects the measured lift and moment as well, and the report's tables are without it (item 6.3.4): normal force 0.786 instead of 0.803, moment -0.0948 instead of -0.0990. Since our angle is the corrected one, this is the comparison of like with like: the lift is then 0.5 % too high and the moment 0.0063 off. The report has no such correction for the single pressures. We saw this only after the results were known, so the printed values still decide and the verdict stays. The constants of the correction are printed for Mach 0.725, not 0.730.
- **The mesh adds little.** Three meshes that are alike everywhere, each with half as many cells both ways as the next:

  | Cells | Lift | Drag | Moment | Shock |
  |---:|---:|---:|---:|---:|
  | 49,152 | 0.7870 | 0.01705 | -0.0879 | 0.5781 |
  | 196,608 | 0.7906 | 0.01723 | -0.0887 | 0.5807 |
  | 786,432 | 0.7909 | 0.01730 | -0.0888 | 0.5810 |

  The middle mesh is close to this page's and to the one Airfoil Lab uses. Its error is about 1.0 % of the drag and 0.0007 chord for the shock. For the lift the rules written before the runs allow no such estimate: the difference shrinks fourteen times from one step to the next, more than the method can do in earnest. They then ask for three times the largest difference, 1.5 %, which misses the limits we had set, 1 % for the middle mesh and 0.5 % for the finest. The moment shrinks almost as oddly. The friction's part of the drag comes to rest more slowly than the whole: its own error on the finest mesh is about 1.8 % of the total drag.
- **What the tunnel's flow leaves open** covers our differences in lift and drag, not those in the shock and the moment. Nobody knows the angle and the Mach number of the free stream that match this tunnel run exactly. We moved the angle by 0.1 degree either way and the Mach number from 0.734 to 0.730, the printed one, and looked at how far our values can go:

  | | Tunnel | Ours, finest mesh | Error of the mesh | Ours over that range | The tunnel's value |
  |---|---:|---:|---:|---:|---|
  | Lift, corrected for the walls | 0.786 | 0.791 | 0.012 | 0.776 to 0.807 | inside |
  | Drag | 0.0168 | 0.0173 | 0.0001 | 0.0146 to 0.0184 | inside |
  | Shock, chords | 0.597 | 0.581 | 0.0002 | 0.558 to 0.584 | 0.013 behind the range |
  | Moment, corrected for the walls | -0.0948 | -0.0888 | 0.0025 | -0.0888 to -0.0864 | 0.006 outside |

  In lift and drag this case cannot judge a program more closely than we already agree. **The shock too far forward and the moment too small are differences of ours:** the printed Mach number would make both larger, with the shock 0.036 chord too far forward, past this page's limit. The tunnel's shock itself is known to about 0.0125 chord, half the distance between two taps. Why 0.1 degree: the main constant of the report's wall correction is known to 8 %, which is 0.04 degree, and it is printed for Mach 0.725; carried on to 0.730 it would change by another 0.05 to 0.06 degree, towards a larger angle.
- **The cause of the moment is open.** One run with the other turbulence model, Spalart-Allmaras, lies nearer to the tunnel in moment (-0.0932) and shock (0.586), but further off in lift (+3.4 %) and drag (+6.4 %). It did not fully settle in 600 steps (the lift still moved in the fifth decimal), and between its two meshes the moment changed by 0.0027, more than half of what the model changes. The mesh of our own runs is not the reason, nor is the angle.
- The same solver does worse on [Case 6](../rae2822_case6/README.md): there the shock stands 3 to 4 % of the chord too far forward at either of two angles.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables, compared a sample of the reference values with their source, traced a sample of our numbers to the raw files and worked out derived figures again. The corrections asked for were made the same day and have not been reviewed again. The mesh family and the table of what the tunnel's flow leaves open were added on 2 January and read by another independent reviewer, who worked out all their numbers again. An earlier wording said that the unknown flow also covers the shock and that the turbulence model is the likely cause of the moment; the reviewer showed that neither holds. The new wording has not been reviewed again.

## Repeat it
From the repository's folder, on the processor, about 25 minutes with 8 threads:

```
bash Validation/transonic/rae2822_case9/setup/run.sh my_results 8
```

The three meshes, about two hours:

```
bash Validation/transonic/rae2822_case9/setup/mesh_family.sh my_results 8
```

It writes lift and drag of all three meshes, but the pressure along the wall, from which moment and shock are worked out, only of the finest. To get that of a coarser mesh, end the sequence there, for example with `JOB_LEVELS=4,2` and the two values of `LUDWIG_KINETIC_SHEAR_FLOOR_LEVELS` named in the file.
