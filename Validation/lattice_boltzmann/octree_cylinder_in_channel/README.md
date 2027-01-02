# Cylinder in a channel, steady and shedding vortices

**In one sentence:** with 47 cells in the diameter the processor octree solver gives the beat of the vortices within 1.1 %, their largest lift within 0.2 % and the drag of the steady flow within 1.6 %; the mean drag of the flow with vortices is 2.02 % too high and so just misses the 2 % we had allowed.

## What is tested
A cylinder stands a little below the middle of a channel. At Reynolds number 20 the flow is steady. At 100 vortices leave it in turn, above and below, and the lift swings. Drag, pressure, lift and the beat are known to four digits and more. It is a hard test of round walls in a mesh of cubes, of cells of several sizes, and of the time step.

## The reference
The benchmark of Schaefer and Turek with the finest results of the FeatFlow pages, another computer program with very fine meshes. See [the sources](reference/SOURCES.md).

## Our calculation
| | |
|---|---|
| Solver | processor octree solver, 19 directions, default stabiliser (0.98), eddy model off; the walls of the channel are exact, the cylinder cuts the cells |
| Inflow | the solver knows only a uniform one; our program sets the parabola in seven columns of cells ahead of the benchmark's inflow plane after every step |
| Cells | 16, 31 and 47 in the diameter at the cylinder, three sizes; 24,000 to 180,000 in all |
| Speed | mean 0.04 cells a step, so the Mach number is 0.10 in the middle of the channel |
| Read | at 20 the last tenth of 30 to 40 diameters of travel; at 100 ten periods at the end of 80 |
| Time | half a minute to ten minutes a run on four threads of a processor |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Reynolds number 20: drag coefficient, 47 cells a diameter | 5.58 | 5.67 | +1.56 % | 2.00 % | agrees |
| Reynolds number 20: pressure difference front to rear, over density x speed squared | 2.94 | 2.98 | +1.56 % | 2.00 % | agrees |
| Reynolds number 100: shedding frequency (Strouhal number), 47 cells | 0.302 | 0.305 | +1.13 % | 2.00 % | agrees |
| Reynolds number 100: mean drag coefficient, 47 cells | 3.20 | 3.26 | +2.02 % | 2.00 % | **does not agree** |
| Reynolds number 100: largest lift coefficient, 47 cells | 0.987 | 0.988 | +0.119 % | 5.00 % | agrees |
| Reynolds number 100: mean drag of five periods against the five before | 0 % | 0.0270 % | +0.0270 % | 0.500 % | agrees |
| Shedding frequency on 16 cells | 0.302 | 0.304 | +0.845 % | for information |  |
| Shedding frequency on 31 cells | 0.302 | 0.308 | +2.09 % | for information |  |
| Largest downward lift coefficient at Reynolds number 100, 47 cells | -1.02 | -1.01 | +0.704 % | for information |  |
| Lift coefficient at Reynolds number 20, 1/500 of the drag, 47 cells | 0.0106 | 0.0110 | +0.000381 | for information |  |
| Drag at Reynolds number 20 on 16 cells, default | 5.58 | 5.84 | +4.61 % | for information |  |
| The same without the stabiliser | 5.58 | 5.82 | +4.23 % | for information |  |
| The same with the eddy model (WALE) | 5.58 | 5.84 | +4.67 % | for information |  |
| The same at half the speed in cells a step | 5.58 | 5.85 | +4.82 % | for information |  |
<!-- end of results -->

Limits: written before the first run.

![Lift over one period, and drag against the mesh](results/cylinder.png)

![Spin of the flow](results/flow.png)

## What to keep in mind
- **The first run was wrong, by our own fault:** drag a fifth too low. The finer cells reached into the two columns where our program set the inflow, next to the solver's own uniform inflow. Now seven columns are set. Limits, meshes and settings were not changed. An inflow other than the uniform one is not offered by the solver itself.
- **The error of the drag only halves when the cells are halved** (16, 31 and 47 cells: 4.6, 2.4 and 1.6 % too high at Reynolds number 20; 8.7, 3.5 and 2.0 % at 100). A scheme of second order should quarter it. We do not know why. It is not the fluid being slightly compressible: at half the speed in cells a step, with a quarter of that error, the drag on the coarsest mesh is 4.8 % too high instead of 4.6 %.
- The stabiliser and the eddy model (WALE) hardly matter here: switching the first off changes the drag on the coarsest mesh from 4.6 to 4.2 % too high, switching the second on to 4.7 %.
- The lift at Reynolds number 20 is only 1/500 of the drag. On the three meshes it came out as 0.025, 0.002 and 0.011, the published value is 0.0106: the good value on the finest mesh is partly luck.
- The beat does not improve step by step either: 0.8, 2.1 and 1.1 % too fast.
- The body must not touch a wall of the solver's box when cells of several sizes are used; [the cylinder between four walls](../octree_cylinder_in_square_channel/README.md) shows why. Here the box repeats sideways, and the change of cell size stays away from the cylinder and the walls.
- All calculations are two-dimensional: the box is two coarse cells wide and repeats sideways. Four gave the same numbers.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables, compared a sample of the reference values with their source and traced a sample of our numbers to the raw files.

## Repeat it
See [`setup/how_to_run.md`](setup/how_to_run.md).
