# ONERA OAT15A at 2.5 and 3.0 degrees: wall pressure below the onset of the swinging shock

**In one sentence:** the solver gives the measured wall pressure of this modern wing section within 0.03 on the mean at both angles, the lower side almost exactly, but puts the shock 4 % of the chord too far back, where 3 % is allowed.

## What is tested
The wall pressure of a supercritical section with a blunt trailing edge, close below the angle at which its shock begins to swing (3.1 degrees in the tunnel). Shock position and the pressure behind it are what a turbulence model finds hardest here.

## The reference
Mean wall pressures measured by ONERA in the S3Ch tunnel, Mach 0.73, Re 3 million, grit at 7 % of the chord. No forces were measured. See [the sources](reference/SOURCES.md), which also state ONERA's conditions for passing the data on.

## Our calculation
| | |
|---|---|
| Solver | transonic solver, implicit method as Airfoil Lab runs it, SST |
| Flow | Mach 0.73, 2.5 and 3.0 degrees, Re 3 million, transition fixed at 7 % of the chord, 271 K, free air |
| Mesh | 104,960 cells, the app's standard mesh; the blunt trailing edge is meshed as it is |
| Runs | both settled: 481 steps in 649 s on 3 processor threads, 403 steps in 523 s on 8 |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| 2.5 degrees: pressure coefficient, all taps | see figure | see figure | 0.0308 (mean of 66 of 67 points) | 0.0500 | agrees |
| 2.5 degrees: shock position, upper side | 0.567 chord | 0.611 chord | +0.0438 chord | 0.0300 chord | **does not agree** |
| 2.5 degrees: pressure coefficient, taps of the lower side | see figure | see figure | 0.00570 (mean of 25 of 26 points) | for information |  |
| 3.0 degrees: pressure coefficient, all taps | see figure | see figure | 0.0326 (mean of 66 of 67 points) | 0.0500 | agrees |
| 3.0 degrees: shock position, upper side | 0.578 chord | 0.614 chord | +0.0360 chord | 0.0300 chord | **does not agree** |
| 3.0 degrees: pressure coefficient, taps of the lower side | see figure | see figure | 0.00966 (mean of 25 of 26 points) | for information |  |
<!-- end of results -->

Limits: the common ones ([list](../../README.md)); for 3.0 degrees written down before the run.

![Wall pressure](results/pressures.png)

## What to keep in mind
- **The shock is too far back at both angles,** and the pressure between 0.5 and 0.65 of the chord is wrong with it. Ahead of the shock and on the whole lower side the curves lie on the taps. The shock moves forward with the angle in our flow as in the tunnel.
- At 3.0 degrees the measured pressure behind 0.7 of the chord no longer recovers as far as ours: the separation in the tunnel is stronger.
- The mesh is probably not the reason. The [explicit method](../oat15a_2p5deg_time_marching/README.md) on meshes of up to 1.3 million cells puts the shock even further back. But no finer mesh was run with this method.
- "Shock position" is where the upper pressure rises through the sonic value. This lies in the slow rise behind the steep one, so it is uncertain by about 0.01 of the chord, and it does not show the forward move of the steep part.
- The tunnel's angle was deduced from its adapted walls. An error of the angle would move the shock; we did not correct anything.
- The steady method says nothing about the swinging shock above 3.1 degrees.
- No lift or drag was measured, so those of the runs are only listed in `results/loads.csv`.
- The run at 2.5 degrees is from 23 December 2026 and was solved ten times more tightly.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables, compared a sample of the reference values with their source and worked out derived figures again.

## Repeat it
In Airfoil Lab: load `setup/onera_oat15a.dat`; Compressible CFD, steady, "Implicit Newton (CPU)", standard mesh, Mach 0.73, 2.5 or 3.0 degrees, Re 3 million, 271 K, transition at 0.07 on both sides. Or without the browser, from the repository's folder (about ten minutes an angle; the last number is the angle):

```
LUDWIG_NEWTON_THREADS=8 OPENBLAS_NUM_THREADS=1 julia --startup-file=no -t1 --project=third_party/JXfoil Validation/transonic/oat15a_mean_pressures/setup/run.jl my_results 3.0
```
