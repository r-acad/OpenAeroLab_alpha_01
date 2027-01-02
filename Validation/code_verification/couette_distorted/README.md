# Flow between a resting and a moving wall, on distorted cells

**In one sentence:** the error that distorted cells cause in the simplest wall-bounded flow is small (1.9618e-05 of the wall's speed on 64 cells) and falls with orders 2.00, 2.00, 2.02 for the two velocities and the pressure.

## What is tested
On square cells any reasonable scheme gives this flow exactly, because the speed is a straight line. On skewed cells the gradients and the corrections for skewness have to work. The error that is left shows how well they do, next to walls.

## The reference
The exact solution: speed in proportion to the distance from the resting wall, no flow across, uniform pressure ([sources](reference/SOURCES.md)).

## Our calculation
| | |
|---|---|
| Equations | steady, laminar, incompressible; viscosity 0.01, density 1, speed of the wall 1 |
| Box | 1 x 1, periodic along the walls, cells distorted by a tenth of the box in a smooth wave |
| Scheme | the solver's default: second-order upwind convection, pressure and velocity solved together |
| Runs | 16, 32, 64 cells a side, from rest until nothing changes; all settled |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Order of u, 32 to 64 cells a side, mean error | 2.00 | 2.00 | -0.00478 | 0.200 | agrees |
| Order of v, 32 to 64 cells a side, mean error | 2.00 | 2.00 | +5.78e-05 | 0.200 | agrees |
| Order of p, 32 to 64 cells a side, mean error | 2.00 | 2.02 | +0.0154 | 0.200 | agrees |
| Order of u, 32 to 64 cells a side, worst cell | 2.00 | 1.99 | -0.0134 | 1.10 | agrees |
| Order of v, 32 to 64 cells a side, worst cell | 2.00 | 2.01 | +0.00509 | 1.10 | agrees |
| Order of p, 32 to 64 cells a side, worst cell | 2.00 | 2.02 | +0.0173 | 1.10 | agrees |
| Mean error of u today against October's solver, all meshes | see figure | see figure | 0 % (largest of 3 points) | for information |  |
<!-- end of results -->

Limits: written before the runs of October 2026: order at least 1.8 in the mean and 0.9 in the worst cell, from 32 to 64 cells a side.

The same errors today and with the solver of October 2026:

| cells a side | u, today | u, October | v, today | v, October | pressure, today | pressure, October |
|---|---|---|---|---|---|---|
| 16 | 3.1253e-04 | 3.1253e-04 | 3.1502e-04 | 3.1502e-04 | 1.5846e-04 | 1.5846e-04 |
| 32 | 7.8213e-05 | 7.8213e-05 | 7.8821e-05 | 7.8821e-05 | 3.8583e-05 | 3.8583e-05 |
| 64 | 1.9618e-05 | 1.9618e-05 | 1.9704e-05 | 1.9704e-05 | 9.5432e-06 | 9.5432e-06 |

![Error against mesh](results/errors.png)

## What to keep in mind
- Today's solver gives October's errors to six digits and more.
- The first wording of the rule asked for the exact answer on distorted cells. That cannot be met, and it was replaced by the order before the runs counted here. In the first runs of October the two finer meshes were refused, because the goal for the steady state was tighter than rounding allows there; all three were run again with the goals used here.
- Laminar, two walls, no pressure gradient: a narrow test, for one property of the scheme.
- The plan, the limits and the runs of October were reviewed independently.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables, traced a sample of our numbers to the raw files, worked out derived figures again and read the set-up.

## Repeat it
Five to ten minutes, from the repository's folder:

```
julia --startup-file=no --threads=4 --project=solvers/pbcav_s1030/src/pbcav Validation/code_verification/couette_distorted/setup/run.jl my_results
```
