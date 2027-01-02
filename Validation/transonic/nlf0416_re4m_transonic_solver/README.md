# NLF(1)-0416 with natural transition in the transonic solver

**In one sentence:** on a laminar-flow section at Mach 0.1 the flow of the transonic solver never comes to rest, so its drag is only known to within 10 %; with the wave amplification fitted to this tunnel's upper side, transition on the lower side lies within 0.03 of the chord of the measured one. Such sections belong in the [low-speed solver](../../low_speed/nlf0416_re4m/README.md), which settles.

## What is tested
Whether the transonic solver can treat long laminar flow at low speed. It reads its own wall pressure, computes from it where the boundary layer becomes turbulent, moves the transition point there and goes on.

## The reference
D. M. Somers, NASA TP-1861 (1981): smooth model, natural transition, Re 4 million, Mach 0.10. See [the sources](reference/SOURCES.md).

## Our calculation
| | |
|---|---|
| Solver | transonic solver, steady march on the processor, Spalart-Allmaras, Airfoil Lab's face flux |
| Transition | computed from the wall pressure by the growth of small waves, critical amplification 5, a value fitted to this tunnel (see below) |
| Mesh | 49,152 cells, far boundary at 30 chords |
| Runs | 1,500 steps on this mesh at each of two angles, about 90 minutes each with 4 threads |

## Result
The mean over the last 500 steps.

<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Lift at the same angle, mean over 500 steps | see figure | see figure | +7.78 % (largest of 2 points) | 5.00 % | **does not agree** |
| Drag at the same lift, mean over 500 steps | see figure | see figure | -4.48 % (largest of 2 points) | 8.00 % | agrees |
| Transition, upper side, 0 degrees (the amplification was fitted to it) | 0.387 chord | 0.389 chord | +0.00175 chord | for information |  |
| Transition, lower side, 0 degrees | 0.542 chord | 0.517 chord | -0.0255 chord | 0.0300 chord | agrees |
| Transition, lower side, 4 degrees | 0.627 chord | 0.628 chord | +0.000765 chord | 0.0300 chord | agrees |
<!-- end of results -->

Limits: 8 % for the drag and 0.03 of the chord for transition were written before the runs. So was the demand that the flow settles, which was missed. For the lift the common limit applies ([list](../../README.md)).

![Drag and transition](results/polar.png)

## What to keep in mind
- **Not settled.** The transition points stood still to 0.001 of the chord over 800 steps, yet the imbalance of the flow equations jumped up and down by a factor of several thousand. In the last 500 steps the drag at 0 degrees wandered between 0.0051 and 0.0061 (blue lines in the picture). A mean over such a march is not a steady value.
- The lift at 0 degrees is 8 % above the measured one.
- **The amplification was fitted to this tunnel.** The value 5 comes from the low-speed case, where it was chosen so that the panel method's transition on the upper side fits the measured one. Agreement on the upper side is therefore no proof; the lower side was not used. With 9, the usual value for a quiet stream, transition lies 0.04 to 0.06 of the chord too far back in [that case](../../low_speed/nlf0416_re4m/README.md).
- On the upper side at 4 degrees the report's curve does not reach our lift. On the lower side it begins at a lift of 0.45 and is steep there: we read 0.54 at our lift of 0.485, with an error of 0.02, so the agreement at 0 degrees is a weak one.
- One mesh only, and a coarse one.
- The numbers are those printed in the public study `studies/cross_20261230/R3.md`.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables, compared a sample of the reference values with their source and traced a sample of our numbers to the raw files. The corrections asked for were made the same day and have not been reviewed again.

## Repeat it
From the repository's folder, on the processor, about 90 minutes an angle with 4 threads:

```
bash Validation/transonic/nlf0416_re4m_transonic_solver/setup/run.sh my_results 4 0
```
The last number is the angle. The script writes `history_L2.csv` with lift and drag against the step.
