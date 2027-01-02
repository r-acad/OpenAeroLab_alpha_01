# Made-up exact flow in a periodic box

**In one sentence:** without any boundary, and on distorted cells, the errors fall with orders 2.02, 2.05, 2.02 for the two velocities and the pressure; 2 is the design.

## What is tested
The same question as in [the closed box](../mms_closed_box/README.md), but what leaves the box on one side enters on the other. So only the scheme inside the flow is tested. If this case is right and the closed box is wrong, the fault sits at the boundaries.

## The reference
The made-up solution itself; its formulas are in [the sources](reference/SOURCES.md).

## Our calculation
| | |
|---|---|
| Equations | steady, laminar, incompressible; viscosity 0.01, density 1 |
| Box | 1 x 1, periodic both ways, cells distorted by a tenth of the box in a smooth wave |
| Scheme | the solver's default: second-order upwind convection, pressure and velocity solved together |
| Runs | 16, 32, 64, 128 cells a side, marched until nothing changes; all settled |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Order of u, 64 to 128 cells a side, mean error | 2.00 | 2.02 | +0.0217 | 0.200 | agrees |
| Order of v, 64 to 128 cells a side, mean error | 2.00 | 2.05 | +0.0487 | 0.200 | agrees |
| Order of p, 64 to 128 cells a side, mean error | 2.00 | 2.02 | +0.0189 | 0.200 | agrees |
| Order of u, 64 to 128 cells a side, worst cell | 2.00 | 2.03 | +0.0300 | 1.10 | agrees |
| Order of v, 64 to 128 cells a side, worst cell | 2.00 | 2.06 | +0.0615 | 1.10 | agrees |
| Order of p, 64 to 128 cells a side, worst cell | 2.00 | 2.02 | +0.0245 | 1.10 | agrees |
| Mean error of u today against October's solver, all meshes | see figure | see figure | -4.79e-08 % (largest of 4 points) | for information |  |
<!-- end of results -->

Limits: written before the runs of October 2026: order at least 1.8 in the mean and 0.9 in the worst cell, from 64 to 128 cells a side.

The same errors today and with the solver of October 2026:

| cells a side | u, today | u, October | v, today | v, October | pressure, today | pressure, October |
|---|---|---|---|---|---|---|
| 16 | 1.4843e-02 | 1.4843e-02 | 1.3875e-02 | 1.3875e-02 | 9.6355e-03 | 9.6355e-03 |
| 32 | 3.5072e-03 | 3.5072e-03 | 3.3740e-03 | 3.3740e-03 | 2.3159e-03 | 2.3159e-03 |
| 64 | 8.4711e-04 | 8.4711e-04 | 7.8981e-04 | 7.8981e-04 | 5.6147e-04 | 5.6147e-04 |
| 128 | 2.0862e-04 | 2.0862e-04 | 1.9089e-04 | 1.9089e-04 | 1.3854e-04 | 1.3854e-04 |

![Error against mesh](results/errors.png)

## What to keep in mind
- Today's solver gives October's errors to six digits and more.
- In October the first run on 128 cells was refused because its goals were set too loosely for the limit on the steady state; it was repeated the same day with the goals used here.
- The flow is smooth and laminar. The case says nothing about turbulence models or stretched cells.
- The plan, the limits and the runs of October were reviewed independently.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables, traced a sample of our numbers to the raw files, worked out derived figures again and read the set-up.

## Repeat it
Five to ten minutes, from the repository's folder:

```
julia --startup-file=no --threads=4 --project=solvers/pbcav_s1030/src/pbcav Validation/code_verification/mms_periodic_box/setup/run.jl my_results
```
