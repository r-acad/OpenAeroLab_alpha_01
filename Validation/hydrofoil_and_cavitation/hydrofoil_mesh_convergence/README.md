# Hydrofoil solver on three meshes

**In one sentence:** the mesh we use for hydrofoil designs gives the drag within 0.8 %, the lift within 0.05 % and the lowest pressure within 0.001 of a mesh with four times as many cells; the drag converges with the designed order 2, the lift only with order 0.5.

## What is tested
How much of a result belongs to the mesh. The lowest pressure on the section decides when vapour forms, and designs are made with margins of a few thousandths of it, so its error must be smaller than that.

## The reference
The finest of the three meshes. This is a check of the solver against itself; it says nothing about the turbulence model. See [the sources](reference/SOURCES.md).

## Our calculation
| | |
|---|---|
| Solver | hydrofoil solver, steady, no vapour, SA turbulence model, turbulent from the nose |
| Section | NACA 66 (MOD) form, 10 % thick, drawn as one smooth curve; every mesh lies exactly on it |
| Stream | 2.58 degrees, Re 3.5 million, outer boundary 30 chords away |
| Meshes | 448 x 128 (the design mesh), 672 x 192 and 896 x 256 cells; all spacings, also the growth away from the wall, refined together |
| Runs | settled to 1e-9 of the starting imbalance or better |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Drag, design mesh against the finest | 0.00922 | 0.00929 | +0.750 % | 1.00 % | agrees |
| Lift, design mesh against the finest | 0.505 | 0.505 | +0.0474 % | 0.500 % | agrees |
| Lowest pressure coefficient, design mesh against the finest | -0.828 | -0.827 | +0.000926 | 0.0200 | agrees |
| Order of convergence of the drag (written before: 1 to 3) | 2.00 | 2.10 | +0.100 | 1.00 | agrees |
| Order of convergence of the lift (written before: 1 to 3) | 2.00 | 0.470 | -1.53 | 1.00 | **does not agree** |
| Order of convergence of the lowest pressure | 2.00 | 3.27 | +1.27 | for information |  |
| Pressure drag, design mesh against the finest | 0.00182 | 0.00188 | +3.42 % | for information |  |
| Friction drag, design mesh against the finest | 0.00740 | 0.00740 | +0.0960 % | for information |  |
| Six conditions of a later design, mesh bent with the shape against a new mesh: drag | see figure | see figure | +0.0272 % (largest of 6 points) | for information |  |
| The same: lowest pressure coefficient | see figure | see figure | +0.000750 (largest of 6 points) | for information |  |
<!-- end of results -->

Limits: written before the runs.

![Convergence](results/convergence.png)

![Meshes](results/mesh.png)

## What to keep in mind
- **The lift misses its limit for the order** (0.47 where 1 to 3 was expected). Its changes are tiny, 0.03 % and 0.02 %, but they do not shrink as they should. Carried on to cell size zero with so low an order, the lift would fall by another 0.14 %. That value is not reliable.
- The order 3.3 of the lowest pressure is too good to be true. With differences of 0.0008 and 0.0002 the place of the lowest point plays a part. Read it as: the error is below 0.001.
- Nearly all of the drag's error is pressure drag (3.4 %). The friction is right to 0.1 %.
- The two finer meshes needed more steps than had been written down before, and the finest a restart of the turbulence variable that this model does not use.
- This holds for attached flow without vapour. For vapour sheets the only such check, on [the Clark-Y section](../clarky_cavity_length/README.md), did not settle.
- The last two rows of the table are another check, on a later design: the design run bends its mesh along with the shape, and at the end the section was computed again on new meshes.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables and traced a sample of our numbers to the raw files. There is no measured reference to compare. No correction was asked for.

## Repeat it
[`setup/run.sh`](setup/run.sh) holds commands for the public solver. Our runs laid the mesh on the exact curve, which is not in the public folder; with points instead the last digits may differ. The commands for the first mesh were run on 1 January 2027, from nothing: lift 0.50542 and drag 0.009288, as stored. Those for the two finer meshes were not run in this form.
