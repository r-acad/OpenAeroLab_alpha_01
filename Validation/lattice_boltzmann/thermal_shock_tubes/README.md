# Shock tubes of Sod and Lax

**In one sentence:** the thermal finite-volume solver puts shock, contact and expansion of two classic shock tubes where they belong, with mean errors below 1 % at 200 cells, and a change of cell size in the shock's way makes no difference.

## What is tested
Two gases of different pressure are suddenly joined. A shock runs to one side, an expansion to the other, and between them drifts the contact of the two gases. The solution is known exactly. A solver that does not conserve mass, momentum and energy puts the shock in the wrong place.

## The reference
The exact solution. See [the sources](reference/SOURCES.md).

## Our calculation
| | |
|---|---|
| Solver | thermal kinetic finite volumes on the lattice's cells, second order in smooth flow, experimental |
| Flow | no friction, ratio of the specific heats 1.4 |
| Cells | 100, 200 and 400 of one size; 100 and 200 with cells of half the size on a fifth of the tube |
| Runs | ten, less than a minute together on four processor threads |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Sod: mean error of the density, 200 cells, one size and two sizes | see figure | see figure | +0.267 % (largest of 2 points) | 2.00 % | agrees |
| Sod: mean error of the speed, 200 cells, one size and two sizes | see figure | see figure | +0.530 % (largest of 2 points) | 2.00 % | agrees |
| Sod: mean error of the pressure, 200 cells, one size and two sizes | see figure | see figure | +0.178 % (largest of 2 points) | 2.00 % | agrees |
| Sod: place of the shock, 200 cells, share of the tube | see figure | see figure | +0.000510 (largest of 2 points) | 0.0100 | agrees |
| Sod: error after halving the cells over the error before | see figure | see figure | +0.546 (largest of 3 points) | 1.00 | agrees |
| Sod: mean error of the density, 100 cells | see figure | see figure | +0.513 % (largest of 2 points) | for information |  |
| Lax: mean error of the density, 200 cells, one size and two sizes | see figure | see figure | +0.883 % (largest of 2 points) | 2.00 % | agrees |
| Lax: mean error of the speed, 200 cells, one size and two sizes | see figure | see figure | +0.680 % (largest of 2 points) | 2.00 % | agrees |
| Lax: mean error of the pressure, 200 cells, one size and two sizes | see figure | see figure | +0.322 % (largest of 2 points) | 2.00 % | agrees |
| Lax: place of the shock, 200 cells, share of the tube | see figure | see figure | +0.00123 (largest of 2 points) | 0.0100 | agrees |
| Lax: error after halving the cells over the error before | see figure | see figure | +0.608 (largest of 3 points) | 1.00 | agrees |
| Lax: mean error of the density, 100 cells | see figure | see figure | +1.47 % (largest of 2 points) | for information |  |
<!-- end of results -->

Limits: written on 1 January 2027 before the runs. Sod's tube on equal cells was already known from November 2026.

![Density in the two tubes](results/tubes.png)

## What to keep in mind
- **This is not the lattice-Boltzmann method itself** but a finite-volume solver for hot and fast flow that lives on the same cells. Our lattice solvers are for slow flow.
- The error falls by a little less than half when the cells are halved. That is normal: at a jump every method of this kind is of first order. The contact is the most smeared part.
- No friction, no walls, one direction. Drag, heat at a wall and bodies are not tested here.
- The smaller cells do not lower the mean error, since they cover only a fifth of the tube.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables, compared a sample of the reference values with their source, traced a sample of our numbers to the raw files, worked out derived figures again, read the set-up and repeated the calculation with the same result.

## Repeat it
See [how to run](setup/how_to_run.md): one command, a minute on a processor.
