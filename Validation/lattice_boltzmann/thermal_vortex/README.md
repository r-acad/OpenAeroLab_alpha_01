# A vortex carried through a box

**In one sentence:** the thermal finite-volume solver carries a vortex through a box with an error that falls with the square of the cell size (order 2.2), and keeps the mass to the last digit even with two cell sizes; on coarse cells it flattens the vortex badly.

## What is tested
A vortex in a stream without friction should travel for ever without change. What it loses on the way is the solver's own damping. How fast this loss falls with smaller cells gives the order of accuracy.

## The reference
The exact solution. See [the sources](reference/SOURCES.md).

## Our calculation
| | |
|---|---|
| Solver | thermal kinetic finite volumes on the lattice's cells, experimental |
| Flow | no friction, vortex with a density of 0.49 in its middle, carried diagonally at Mach number 1.2 |
| Cells | 32, 64 and 128 a side; the vortex's core is 3, 6 or 13 cells in radius; also with cells of half the size in the middle quarter of the box |
| Runs | five, one passage through the box each, ten minutes together on four processor threads |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Order of accuracy from 64 to 128 cells: shortfall below 2 | 0 | 0 | 0 | 0.200 | agrees |
| Error with smaller cells in the middle over that without, 32 and 64 cells | see figure | see figure | +0.841 (largest of 2 points) | 1.00 | agrees |
| Change of the mass, all runs, share | see figure | see figure | -3.30e-16 (largest of 5 points) | 1.00e-10 | agrees |
| Mean error of the density, 128 cells, share of the stream's | 0 | 0.000354 | +0.000354 | for information |  |
| Density in the vortex's middle, 128 cells, error | 0 | 0.00431 | +0.00431 | for information |  |
| The same, 32 cells, one cell size | 0 | 0.154 | +0.154 | for information |  |
<!-- end of results -->

Limits: written on 1 January 2027 before the runs.

![Vortex and error](results/vortex.png)

## What to keep in mind
- **Coarse cells cost much.** With a core of 3 cells in radius a third of the vortex's depth in density is gone after one passage; with 13 cells 1 %.
- With smaller cells in the middle the vortex leaves and enters them once. The error is a quarter to a sixth smaller, not four times smaller, because half of the way runs over the larger cells.
- This is a finite-volume solver on the lattice's cells, not the lattice-Boltzmann method itself.
- No friction, no walls.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables, compared a sample of the reference values with their source, read the set-up and repeated a part of the calculation with the same result.

## Repeat it
See [how to run](setup/how_to_run.md): one command, ten minutes on a processor.
