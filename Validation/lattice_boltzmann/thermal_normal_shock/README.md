# Shocks that run and shocks that stand

**In one sentence:** with the thermal finite-volume solver a shock of Mach number 1.2, 2 or 3 runs at the right speed (error at most 0.4 %) and a standing one stays where it is put, even exactly on a change of cell size.

## What is tested
A solver that loses a little mass or energy where two cell sizes meet lets a shock drift or changes the gas behind it. Here a shock crosses a part with smaller cells, and another one stands on the change of size for a long time.

## The reference
The exact balances across a shock. See [the sources](reference/SOURCES.md).

## Our calculation
| | |
|---|---|
| Solver | thermal kinetic finite volumes on the lattice's cells, experimental |
| Flow | no friction, ratio of the specific heats 1.4 |
| Cells | running: 32 and 64 a length; standing: 16 a length; cells of half the size in a part of the tube |
| Length of the runs | running: two lengths of travel; standing: 6 units of time, in which the gas in front passes 8 to 21 lengths |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Running shock, error of its speed, one cell size | see figure | see figure | +0.356 % (largest of 3 points) | 1.00 % | agrees |
| The same, through a part with smaller cells | see figure | see figure | +0.360 % (largest of 3 points) | 1.00 % | agrees |
| State behind the running shock, one cell size | see figure | see figure | -0.545 % (largest of 3 points) | 1.00 % | agrees |
| The same, through a part with smaller cells | see figure | see figure | -0.505 % (largest of 3 points) | 1.00 % | agrees |
| Running shock, error of its speed, cells half as large | see figure | see figure | +0.179 % (largest of 3 points) | for information |  |
| Standing shock, movement after 6 units of time, one cell size | see figure | see figure | -0.00761 lengths (largest of 3 points) | 0.0310 lengths | agrees |
| The same, standing on the change of cell size | see figure | see figure | -0.00256 lengths (largest of 3 points) | 0.0310 lengths | agrees |
| State behind the standing shock, one cell size | see figure | see figure | -0.708 % (largest of 6 points) | 1.00 % | agrees |
| The same, standing on the change of cell size | see figure | see figure | -0.143 % (largest of 6 points) | 1.00 % | agrees |
<!-- end of results -->

Limits: written on 1 January 2027 before the runs.

![Shocks on a change of cell size](results/shocks.png)

## What to keep in mind
- This is a finite-volume solver on the lattice's cells, not the lattice-Boltzmann method itself.
- At Mach numbers 2 and 3 the density behind the running shock is 0.3 to 0.5 % too low, on one cell size as well. So it does not come from the change of size; most likely it is left behind by the sharp start of the shock. It halves with the cell size.
- On equal cells the state behind the standing shock still swings by up to 0.7 % at Mach numbers 2 and 3. Standing on the change of cell size it does not.
- The shock is normal to the cells' faces. Slanted and curved shocks are not tested.
- Three Mach numbers, no friction, no walls.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables, compared a sample of the reference values with their source and read the set-up.

## Repeat it
See [how to run](setup/how_to_run.md): one command, three minutes on a processor.
