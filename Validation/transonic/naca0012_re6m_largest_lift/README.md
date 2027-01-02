# NACA 0012 up to the largest lift, Mach 0.15, Re 6 million

**In one sentence:** with the angle raised slowly from attached flow, and the boundary layer turbulent from the nose, the transonic solver gives the tunnel's largest lift within 1 % and its angle within 0.7 degrees, but part of that agreement comes from the turbulent nose, which the tunnel model did not have, and the stall itself comes too gently.

## What is tested
The best documented section there is, at low speed, up to and past the largest lift. The transonic solver is not made for low speed; this case asks whether it can be trusted there as well.

## The reference
Ladson, NASA TM 4074 (1988), Langley low-turbulence pressure tunnel: lift from wall pressures, drag from the wake, transition fixed by grit of three sizes at 5 % of the chord. See [the sources](reference/SOURCES.md).

## Our calculation
| | |
|---|---|
| Solver | transonic solver, steady march, SST turbulence model, Airfoil Lab's face flux |
| Flow | Mach 0.15, Re 6 million, turbulent from the nose |
| Section | NACA 0012 in the form of NASA's turbulence site: closed trailing edge |
| Mesh | 196,608 cells, far boundary at 30 chords, first cell height a quarter of a wall unit |
| Runs | one settled run at 10 degrees (4,598 s with 4 threads); one run in which the angle rises from 10 to 14.5 degrees by 0.1 and then to 19.5 by 0.03 degrees every ten steps. Both repeated with the stall correction, an option that is off. One more run at 18 degrees from a fresh start, settled |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Largest lift | 1.62 | 1.62 | -0.160 % | 5.00 % | agrees |
| Angle of the largest lift | 17.2 degrees | 17.9 degrees | +0.690 degrees | 1.50 degrees | agrees |
| Lift at the same angle, 10 to 17.3 degrees, all three grits | see figure | see figure | 0.812 % (mean of 24 points) | 5.00 % | agrees |
| The same, worst point | see figure | see figure | +2.07 % (largest of 24 points) | for information |  |
| Drag at 10 degrees, settled flow | 0.0117 | 0.0128 | +9.46 % | 10.0 % | agrees |
| Pitching moment at 10 degrees, settled flow | 0.00503 | 0.00912 | +0.00409 | 0.0100 | agrees |
| Option, with the stall correction: largest lift | 1.62 | 1.58 | -2.43 % | for information |  |
| Option, with the stall correction: angle of the largest lift | 17.2 degrees | 17.1 degrees | -0.0300 degrees | for information |  |
| Fresh start at 18 degrees, settled: lift against the tunnel's largest | 1.62 | 1.54 | -5.16 % | for information |  |
| Mesh check at 10 degrees: drag on 196,608 cells against 49,152 | 0.0134 | 0.0128 | -4.21 % | for information |  |
<!-- end of results -->

Limits: none was written for this comparison before the runs, so the common limits of this folder apply ([list](../../README.md)).

![Lift against the angle](results/lift.png)

## What to keep in mind
- **Right partly for a wrong reason.** In the tunnel the layer was laminar up to the grit at 5 % of the chord; ours is turbulent from the nose. Our low-speed solver, which agrees with this one when both are turbulent from the nose ([that comparison](../naca0012_re6m_two_solvers/README.md)), gives a largest lift 11 % too high as soon as it is laminar over the first per cent of the chord. So this result must only be quoted with the words "turbulent from the nose".
- **After the largest lift the two part.** The tunnel's lift falls by a third within one degree, and there the flow is no longer two-dimensional. Ours falls by 5 % in 1.6 degrees.
- A moving angle reads the largest lift 0.4 to 0.7 % too high. The drag of a moving angle is no steady drag; it is not compared.
- **The result hangs on the slowly rising angle.** The one settled run from a fresh start, at 18 degrees, gives a lift of 1.539, 5 % below the tunnel's largest; the rising angle gives 1.618 there. We trust the second, because in the fresh start the coarse meshes stall far too early and hand a wrong flow to the fine one.
- **No finer mesh has been tried near the largest lift.** At 10 degrees the drag still falls by 4 % from 49,152 to 196,608 cells.
- The drag at 10 degrees is 9 % above the mean of the three grits, close to the limit. A layer turbulent from the nose must have more friction than the tunnel's.
- One constant of the face flux was chosen on this very section, with the help of other programs' results at 0, 10 and 15 degrees (not with these measurements).
- The stall correction lowers the largest lift by 2.3 %. This case is no test of it: that option exists for sections whose lift comes out too high, and here it does not.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables, compared a sample of the reference values with their source and traced a sample of our numbers to the raw files. The corrections asked for were made the same day and have not been reviewed again.

## Repeat it
From the repository's folder, on the processor (about 1.3 hours and 3 hours with 4 threads):

```
bash Validation/transonic/naca0012_re6m_largest_lift/setup/run.sh my_results 8 settled
bash Validation/transonic/naca0012_re6m_largest_lift/setup/run.sh my_results 8 ramp
```
The lift against the angle is in the lines "angle ramp" that the second run prints.
