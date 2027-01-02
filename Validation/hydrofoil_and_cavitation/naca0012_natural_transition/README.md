# NACA 0012 in water: where the flow turns turbulent

**In one sentence:** transition comes out within 0.02 chord of our panel program and the drag within 2 %, but the lift is 6 to 7 % higher than the panel program's.

## What is tested
The flow near the nose is smooth and turns turbulent further back. The drag depends on where. The hydrofoil solver finds the place itself: it takes its own wall pressure, applies the e^N rule, moves transition there and repeats until nothing moves. We test this loop.

## The reference
JXfoil, the panel program of this project, which has the same kind of rule built in. So this compares two programs; it is no evidence about nature. See [the sources](reference/SOURCES.md).

## Our calculation
| | |
|---|---|
| Solver | hydrofoil solver without vapour, Spalart-Allmaras turbulence model |
| Stream | Re 3 million, open water, 0, 2 and 4 degrees, N = 9 |
| Mesh | 448 x 128 cells, outer edge 30 chords away |
| Run | the loop closed to 0.001 chord in 4 to 9 passes; every flow settled below 2e-9 of the starting imbalance |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Transition position, both sides, three angles | see figure | see figure | -0.0166 chord (largest of 6 points) | 0.0200 chord | agrees |
| Drag, 0, 2 and 4 degrees | see figure | see figure | -1.93 % (largest of 3 points) | 2.00 % | agrees |
| Lift, 2 degrees | 0.205 | 0.217 | +5.93 % | 1.00 % | **does not agree** |
| Lift, 4 degrees | 0.404 | 0.432 | +7.18 % | 1.00 % | **does not agree** |
| Drag, 0 degrees, transition fixed at 0.51 chord in both | 0.00503 | 0.00508 | +0.974 % | for information |  |
<!-- end of results -->

Limits: the common ones for verification ([list](../../README.md)). Before the runs 0.04 chord had been written for transition and 3 % for the drag with fixed transition.

![Transition, drag, lift](results/transition.png)

## What to keep in mind
- **The lift gap is not explained.** About 1.6 % of it comes from the stand-in water, which can be compressed a little; JXfoil's cannot. In fully turbulent flow at 10 degrees our lift agrees with [NASA's programs](../naca0012_nasa_codes/README.md) within 0.2 %. That speaks for our side, but at another Reynolds number and angle.
- Transition lies ahead of JXfoil's in all six places, by 0.006 to 0.017 chord.
- With transition fixed at the same place our transonic solver gives 4 % less drag (0.00488). A limit of 3 % between the two had been written before and was missed.
- Without any laminar flow the drag would be 0.00914 at 0 degrees, 85 % more.
- No mesh check.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables and traced all five of our flows to the raw files. No correction was asked for.

## Repeat it
[`setup/run.sh`](setup/run.sh) holds the commands for the public solver. Run as written on 2 January 2027, from nothing, they repeat the table but for the row with transition fixed at 0.51 chord, which is not in the file: lift within 0.00003, drag within 0.000001 at 2 and 4 degrees and 0.26 % higher at 0 degrees, in 5 hours with 4 threads on a busy machine. Our own runs were made before the solver was published and started from other stored flows.
