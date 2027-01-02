# Made-up exact flow in a closed box

**In one sentence:** on distorted cells the errors of velocity and pressure fall fourfold when the cells are halved (orders 2.04, 1.94, 2.04 from 64 to 128 cells a side), as the scheme is designed to do.

## What is tested
Whether the solver solves its equations correctly, apart from any model of turbulence. A smooth flow is made up, and the source that it needs is put into the momentum equations. Then the exact answer is known in every cell, and the error must fall at the designed rate on finer meshes. A mistake in a term of the equations, or at a boundary, would spoil the rate.

## The reference
The made-up solution itself; its formulas are in [the sources](reference/SOURCES.md).

## Our calculation
| | |
|---|---|
| Equations | steady, laminar, incompressible; viscosity 0.01, density 1 |
| Box | 1 x 1, cells distorted by a tenth of the box in a smooth wave, velocity given on all four sides |
| Scheme | the solver's default: second-order upwind convection, pressure and velocity solved together |
| Runs | 16, 32, 64, 128, 256 cells a side, marched from the exact solution until nothing changes; all settled |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Order of u, 64 to 128 cells a side, mean error | 2.00 | 2.04 | +0.0372 | 0.200 | agrees |
| Order of v, 64 to 128 cells a side, mean error | 2.00 | 1.94 | -0.0588 | 0.200 | agrees |
| Order of p, 64 to 128 cells a side, mean error | 2.00 | 2.04 | +0.0444 | 0.200 | agrees |
| Order of u, 64 to 128 cells a side, worst cell | 2.00 | 2.17 | +0.166 | 1.10 | agrees |
| Order of v, 64 to 128 cells a side, worst cell | 2.00 | 1.92 | -0.0780 | 1.10 | agrees |
| Order of p, 64 to 128 cells a side, worst cell | 2.00 | 1.98 | -0.0186 | 1.10 | agrees |
| Mean error of u today against October's solver, all meshes | see figure | see figure | +2.81e-06 % (largest of 5 points) | for information |  |
<!-- end of results -->

Limits: written before the runs of October 2026: order at least 1.8 in the mean and 0.9 in the worst cell, from 64 to 128 cells a side.

From 128 to 256 cells a side the orders are 1.99, 1.92, 2.00 in the mean and 1.91, 1.96, 1.44 in the worst cell.

The same errors today and with the solver of October 2026:

| cells a side | u, today | u, October | v, today | v, October | pressure, today | pressure, October |
|---|---|---|---|---|---|---|
| 16 | 1.1076e-02 | 1.1076e-02 | 8.1191e-03 | 8.1191e-03 | 7.9153e-03 | 7.9153e-03 |
| 32 | 2.8950e-03 | 2.8950e-03 | 2.0842e-03 | 2.0842e-03 | 2.0691e-03 | 2.0691e-03 |
| 64 | 6.8627e-04 | 6.8627e-04 | 5.2455e-04 | 5.2455e-04 | 5.0213e-04 | 5.0213e-04 |
| 128 | 1.6720e-04 | 1.6720e-04 | 1.3659e-04 | 1.3659e-04 | 1.2173e-04 | 1.2173e-04 |
| 256 | 4.1955e-05 | 4.1955e-05 | 3.6026e-05 | 3.6026e-05 | 3.0332e-05 | 3.0332e-05 |

![Error against mesh](results/errors.png)

![The flow and its error](results/flow.png)

## What to keep in mind
- Today's solver gives October's errors to six digits and more. The changes of the last ten weeks did not touch this part.
- The flow is smooth and laminar. The case says nothing about turbulence models, thin layers or stretched cells; [the flat plate](../flat_plate_nasa/README.md) is a first step there.
- A separate reading of this flow, for cell-to-cell zigzag in the pressure, is in [its own case](../odd_even_pressure/README.md).
- The plan, the limits and the runs of October were reviewed independently.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables, traced a sample of our numbers to the raw files, worked out derived figures again and read the set-up.

## Repeat it
Five to ten minutes for 16 to 128 cells a side, from the repository's folder:

```
julia --startup-file=no --threads=4 --project=solvers/pbcav_s1030/src/pbcav Validation/code_verification/mms_closed_box/setup/run.jl my_results
```
