# NACA 0012 at 6 degrees with computed transition: two programs

**In one sentence:** on the upper side the transonic solver puts transition within 0.3 % of the chord of where the panel method does; on the lower side, where the laminar layer separates near the tail, it is 2.5 % of the chord earlier, and lift and drag differ by 3 and 5 %.

## What is tested
The transonic solver computes transition from its own wall pressure, by the growth of small waves, as the panel method does inside its boundary-layer calculation. With the same critical amplification both should find the same place.

## The reference
This repository's panel method JXfoil, which has its own cases against XFOIL and against measured transition ([one of them](../../panel_method/transition_position_panel/README.md)). It is another kind of program: flow without friction outside, integral equations for the boundary layer. See [the sources](reference/SOURCES.md).

## Our calculation
| | |
|---|---|
| Solver | transonic solver, steady march on the processor, Spalart-Allmaras, Airfoil Lab's face flux |
| Flow | Mach 0.15, 6 degrees, Re 3 million, critical amplification 9 in both programs |
| Mesh | 49,152 cells, far boundary at 30 chords |
| Run | 61 minutes with 4 threads; settled, imbalance of the flow equations about 1e-7 of its starting value, transition points equal to what the last reading asks for |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Transition, upper side | 0.0575 chord | 0.0545 chord | -0.00300 chord | 0.0200 chord | agrees |
| Transition, lower side | 0.968 chord | 0.943 chord | -0.0254 chord | 0.0200 chord | **does not agree** |
| Lift | 0.628 | 0.649 | +3.35 % | 1.00 % | **does not agree** |
| Drag | 0.00800 | 0.00762 | -4.64 % | 2.00 % | **does not agree** |
| XFOIL's equations: transition, lower side | 0.970 chord | 0.943 chord | -0.0265 chord | for information |  |
| XFOIL's equations: lift | 0.628 | 0.649 | +3.38 % | for information |  |
| XFOIL's equations: drag | 0.00739 | 0.00762 | +3.21 % | for information |  |
<!-- end of results -->

Limits: the common ones for a comparison with another program ([list](../../README.md)), set after the run.

![Transition and drag](results/transition.png)

## What to keep in mind
- One angle and one coarse mesh. Four angles on a finer mesh would make a real test of it.
- The two programs do not solve the same equations. A few percent between them in lift and drag is usual, and the panel method's own two sets of boundary-layer equations differ by 8 % in drag here.
- **The lower side is no independent test.** There the laminar layer separates before it becomes turbulent, and the answer depends on how each program follows the layer beyond the separation. Our rule for that was accepted partly because it comes nearer to the panel method in this very flow than the older one did, 0.943 against 0.931 (`studies/cross_20261230/R3.md`, rule B4).
- Our values are those printed in the public study `studies/cross_20261230/R3.md`.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables and traced a sample of our numbers to the raw files. The corrections asked for were made the same day and have not been reviewed again.

## Repeat it
From the repository's folder, on the processor, about an hour with 4 threads, and a minute for the panel method:

```
bash Validation/transonic/naca0012_6deg_transition_two_codes/setup/run.sh my_results 4
julia --project=third_party/JXfoil Validation/transonic/naca0012_6deg_transition_two_codes/setup/run_polars.jl my_results
```
