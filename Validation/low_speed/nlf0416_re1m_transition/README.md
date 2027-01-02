# NLF(1)-0416: place of transition at Re 1 million

**In one sentence:** at a quarter of the Reynolds number of the [main case](../nlf0416_re4m/README.md) of this section the solver again finds the place where the boundary layer turns turbulent within 0.035 of the chord on both sides, always a little too far forward.

## What is tested
At this low Reynolds number the laminar layer does not become turbulent by growing waves alone: it leaves the surface first and turns turbulent above a short bubble. The solver has a separate rule for that, and this case tests it.

## The reference
Wind-tunnel tests by Somers, NASA TP-1861 (1981), in Langley's low-turbulence pressure tunnel: transition heard with microphones. See [the sources](reference/SOURCES.md).

## Our calculation
| | |
|---|---|
| Solver | low-speed solver, steady march, SST turbulence model, transition predicted from growing waves and laminar separation |
| Stream | Re 1.0 million; disturbance level Ncrit 5 |
| Mesh | Airfoil Lab's Standard mesh, 73,728 cells, sharp trailing edge, far boundary open |
| Runs | three angles, 26 December 2026, each from a fresh start; all settled, 117 to 131 steps, about 50 seconds each on one RTX 3080 |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Transition, upper side, at the same lift, largest distance (Ncrit was fitted to this side) | see figure | see figure | -0.0325 chord (largest of 3 points) | for information |  |
| Transition, upper side, at the same lift, mean distance | see figure | see figure | 0.0223 chord (mean of 3 points) | for information |  |
| Transition, lower side, at the same lift, largest distance | see figure | see figure | -0.0233 chord (largest of 3 points) | 0.0500 chord | agrees |
| Transition, lower side, at the same lift, mean distance | see figure | see figure | 0.0209 chord (mean of 3 points) | for information |  |
<!-- end of results -->

Limits: none was written for this comparison before the runs, so the common limits of this folder apply ([list](../../README.md)). A rule written before the runs only asked which of two versions of the separation rule lies nearer to the tunnel; the one shown was chosen and is the program's.

![Place of transition against lift](results/transition.png)

## What to keep in mind
- **What was fitted.** Ncrit 5 was chosen from this tunnel's transition on the upper side at Re 1 to 4 million, with the panel method. In all six places compared here, however, the laminar layer separates before the waves are large enough, so the separation rule decides.
- The measured values at this Reynolds number were not looked at while that rule was made, but they helped to choose between two versions of it (mean distances 0.022 and 0.051).
- All six places are ahead of the measured ones, by 0.012 to 0.032. The readings come from a chart (0.02), and the microphones stood 0.05 of the chord apart.
- Three angles only; above a lift of 0.8, where transition on the upper side moves quickly to the nose, nothing is compared. More angles on two meshes are queued. No mesh check until then.
- Lift and drag of this test have not been read from the report at this Reynolds number and are not compared.
- The separation rule itself was reviewed separately.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables, compared a sample of the reference values with their source.

## Repeat it
From the repository's folder, with an NVIDIA card (about one minute an angle):

```
julia --project=third_party/JXfoil Validation/tools/run_low_speed.jl low_speed/nlf0416_re1m_transition my_results
```

 In Airfoil Lab: load [`setup/nlf0416.dat`](setup/nlf0416.dat), choose the low-speed solver and the same settings.
