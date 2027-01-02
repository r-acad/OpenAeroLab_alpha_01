# Exact derivatives of lift and drag

**In one sentence:** the derivatives of lift and drag that come from one extra solve equal those from repeated flows within 0.01 % on two meshes of the app; one of the five checks written before the work, a stricter one of the matrix, was missed on the larger mesh.

## What is tested
A design tool needs to know how lift and drag answer to a change of the angle, of a transition point or of the shape. The usual way is two more flows for each change. The solver can do it with one reverse solve for each load, whatever the number of changes, because the derivatives of its equations are taken through its own code. The test asks whether that answer is right.

## The reference
The solver itself: the flow is settled again a small step to either side, to the last digits, and the difference is taken. This shows that the derivatives belong to the solver's equations. It does not show that the flow is right; other cases do that. See [the sources](reference/SOURCES.md).

## Our calculation
| | |
|---|---|
| Solver | low-speed solver, SST, its part for exact derivatives; transition points held in place |
| App mesh | NACA 65(2)-415, Re 2.2 million, 8 degrees, 73,728 cells; 349 s in all and 20 GB of memory on the processor |
| Every second grid line | the same section at 0 degrees, turbulent from the nose, 18,432 cells |
| Small meshes | NACA 0012, 4 degrees, 960 cells sharp and 5,312 cells with a blunt edge; with and without fixed transition points and the stall correction |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Lift by the angle, 73,728 cells | 0.0939 per degree | 0.0939 per degree | -0.00142 % | 1.00 % | agrees |
| Drag by the angle, 73,728 cells | 0.00127 per degree | 0.00127 per degree | +0.00315 % | 1.00 % | agrees |
| Lift and drag by the angle, 18,432 cells, the larger difference | see figure | see figure | +0.00570 % (largest of 2 points) | 1.00 % | agrees |
| 17 changes of angle, transition point or shape on small meshes, run again today: largest difference | see figure | see figure | -0.00370 % (largest of 51 points) | 1.00 % | agrees |
| Matrix against differences of the balances, 18,432 cells, the worst kind of balance | 0 | 1.20e-08 | +1.20e-08 | 1.00e-06 | agrees |
| Matrix against differences of the balances, 73,728 cells, the worst kind of balance | 0 | 0.0210 | +0.0210 | 1.00e-06 | **does not agree** |
<!-- end of results -->

Limits: written before the runs, on 30 December 2026. The last two rows compare the matrix itself, entry by entry, with differences of the equations.

![Where a small push on the flow changes the lift and the drag](results/where_the_loads_are_sensitive.png)

## What to keep in mind
- **The missed check.** On the larger mesh 14 of 147,456 equations for the turbulence differ from the two-sided difference. In all 14 the one-sided difference on one side agrees with the matrix. The formulas there have a switch (which side is upwind, a limiter) that flips within the step. The derivative is right on the side where the flow lies. The momentum equations also differ there, by up to 0.000015 of their largest entry; that was not traced cell by cell. The check as it was written is missed, so the table shows it as missed.
- For the same reason a derivative holds only near the flow it belongs to. With fixed transition points, steps of 0.01 degree already gave a drag slope 0.9 % off on the smallest mesh, because a switch lay 0.001 degree away.
- Predicted transition points are held where they are. Their own movement with the angle is not in these numbers.
- The Spalart-Allmaras model is not covered.
- An independent review of the program asked for seven changes; all were made.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables and read the set-up.

## Repeat it
The small meshes, five to fifteen minutes on four threads, from the repository's folder:

```
julia --startup-file=no --threads=4 --project=solvers/pbcav_s1030/src/pbcav Validation/code_verification/exact_sensitivities/setup/run.jl
```
For a flow of your own, see `solvers/pbcav_s1030/src/pbcav/sensitivity.jl`. The app does not offer the derivatives yet.
