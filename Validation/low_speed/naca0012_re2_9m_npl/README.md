# NACA 0012 with natural transition in the NPL tunnel, Re 2.9 million

**In one sentence:** in this second tunnel the lift is 4 % too low on average up to 12 degrees and 1 % too high at the tunnel's highest point, and the computed drag is 11 to 20 % below the measured one.

## What is tested
The same section as in the Langley cases, in another tunnel with other errors. Two tunnels show how far a measurement itself can be trusted.

## The reference
Tests by Gregory and O'Reilly in the 13 by 9 foot tunnel of the National Physical Laboratory, ARC R&M 3726 (1970), smooth surface: lift from wall pressures, drag from the wake, transition made visible with china clay. See [the sources](reference/SOURCES.md).

## Our calculation
| | |
|---|---|
| Solver | low-speed solver, steady march, SST turbulence model, transition predicted from growing waves and laminar separation |
| Stream | Re 2.88 million; disturbance level Ncrit 6 |
| Mesh | Airfoil Lab's Standard mesh, 73,728 cells, sharp trailing edge, far boundary open |
| Runs | ten angles, 26 December 2026, each from a fresh start; all settled, 98 to 170 steps, 30 to 53 seconds each on one RTX 3080 |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Lift at the same angle, 2 to 12 degrees | see figure | see figure | 4.20 % (mean of 6 points) | 5.00 % | agrees |
| Lift at 16.1 degrees, the tunnel's highest point | 1.56 | 1.58 | +1.14 % | for information |  |
| Drag at the same lift, up to 12 degrees | see figure | see figure | 14.2 % (mean of 7 points) | 10.0 % | **does not agree** |
| Drag at the same lift, worst point | see figure | see figure | -19.9 % (largest of 7 points) | for information |  |
| Transition, upper side, at the same angle, 0 to 8 degrees (Ncrit was fitted to it) | see figure | see figure | -0.0225 chord (largest of 7 points) | for information |  |
| Transition, lower side, at the same angle, 3 to 7 degrees | see figure | see figure | +0.110 chord (largest of 3 points) | 0.0500 chord | **does not agree** |
<!-- end of results -->

Limits: none was written for this comparison before the runs, so the common limits of this folder apply ([list](../../README.md)).

![Lift, drag and transition](results/polar.png)

## What to keep in mind
- **The disturbance level was fitted to this tunnel's transition on the upper side** (Ncrit 6, with the panel method). Agreement there is no proof. Lift, drag and the lower side were not used.
- **The tunnels disagree about the drag.** At 0 degrees this one measured 0.0067 at Re 2.88 million; Langley's gives 0.0062 at Re 2.00 and 0.0066 at 3.94 million ([that case](../naca0012_free_transition_ladson/README.md)). Near a lift of 1.05 it measured about 0.0133, Langley's 0.0135 at Re 2.00 and 0.0093 at 3.94 million. So a part of the 14 % may belong to the tunnel, but not all: our drag is also below most of Langley's points.
- Our lift is 0.02 to 0.03 lower from 2 to 12 degrees. Outside that range the gap is smaller (0.016 at 0.1 and 13.1 degrees, 0.001 at 15.1), and at 16.1 degrees ours is 0.015 higher. A part of it is an offset of the tunnel's angle: at 0.09 degrees it measured 0.026, where a symmetric section gives 0.010.
- On the lower side the distance of 0.11 of the chord comes from one reading, 0.72 at 5 degrees. The report's own curve passes above that reading, nearer to ours. China clay shows the place to about 10 % of its value.
- The transition readings come from the first session of the tests, in which, the report says, the angle could be wrong by up to half a degree.
- Our method never lets a side stay laminar beyond 90 % of the chord. The tunnel found transition at 96 % on the lower side at 7 degrees, so 0.06 of the chord is missing there.
- **The stall is not shown.** Our last angle is 16.1 degrees and the lift still rises there; the tunnel's falls after 16.1. The report calls the flow near the largest lift three-dimensional and not exactly repeatable. In another test of this section our default stalls too late ([that case](../naca0012_re6m_tripped/README.md)).
- No mesh check yet. Ours is incompressible, the tunnel ran at Mach 0.16.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables, compared a sample of the reference values with their source and worked out derived figures again. The corrections asked for were made the same day and have not been reviewed again.

## Repeat it
From the repository's folder, with an NVIDIA card (about one minute an angle):

```
julia --project=third_party/JXfoil Validation/tools/run_low_speed.jl low_speed/naca0012_re2_9m_npl my_results
```

 In Airfoil Lab: load [`setup/naca0012.dat`](setup/naca0012.dat), choose the low-speed solver and the same settings.
