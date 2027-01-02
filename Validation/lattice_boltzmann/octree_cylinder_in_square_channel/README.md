# Cylinder from wall to wall in a square channel

**In one sentence:** with one cell size and 12 cells in the diameter the processor octree solver gives the drag 2.8 % and the pressure difference 8 % too high; with three cell sizes the drag is 22 % too high, because the solver keeps the cells at the walls of its own box coarse and the ends of the cylinder stand in them.

## What is tested
The same cylinder as in [the two-dimensional case](../octree_cylinder_in_channel/README.md), now between four walls. The flow is steady but truly three-dimensional: the side walls hold the fluid, and the ends of the cylinder stand in slow flow. This is the only case here in which a body touches a wall of the solver's box.

## The reference
The benchmark of Schaefer and Turek with the finest results of John (2002), a program with very fine meshes. See [the sources](reference/SOURCES.md).

## Our calculation
| | |
|---|---|
| Solver | processor octree solver, 19 directions, default stabiliser (0.98), eddy model off; the walls of the channel are exact, the cylinder cuts the cells |
| Inflow | set by our program in both directions, as in the two-dimensional case |
| Cells | three sizes with 16 in the diameter at the cylinder, 171,000 in all; one size with 8 or 12 in the diameter, 205,000 and 686,000 |
| Speed | mean 0.04 cells a step, so the Mach number is 0.16 in the middle of the channel |
| Run | 30 to 40 diameters of travel, read over the last tenth |
| Time | three to ten minutes a run on four threads of a processor |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| **Three cell sizes**, 16 cells a diameter at the cylinder: drag coefficient | 6.19 | 7.54 | +22.0 % | 2.00 % | **does not agree** |
| The same: pressure difference front to rear, over density x speed squared | 4.27 | 4.68 | +9.59 % | 2.00 % | **does not agree** |
| **One cell size**, 12 cells a diameter: drag coefficient | 6.19 | 6.36 | +2.81 % | 2.00 % | **does not agree** |
| The same: pressure difference | 4.27 | 4.62 | +8.23 % | 2.00 % | **does not agree** |
| One cell size, 8 cells a diameter: drag coefficient | 6.19 | 6.63 | +7.21 % | for information |  |
| The same: pressure difference | 4.27 | 4.58 | +7.29 % | for information |  |
| 8 cells, half the speed in cells a step: drag coefficient | 6.19 | 6.68 | +7.96 % | for information |  |
| The same: pressure difference | 4.27 | 4.88 | +14.3 % | for information |  |
<!-- end of results -->

Limits: written before the first run.

![Drag in time and along the cylinder](results/cylinder.png)

## What to keep in mind
- **Why several cell sizes fail here:** the solver never refines the first row of coarse cells at a wall of its own box. The fine cells around the cylinder therefore stop one coarse cell short of the side walls, and the change of cell size cuts through the cylinder. The right picture shows it: the slice next to that change carries half as much drag again as it should, and the whole cylinder a few percent more. With three sizes this happens twice.
- So: do not let a body touch a wall of the box when several cell sizes are used. Bodies in a free stream, as the [sphere](../octree_sphere_re100/README.md), and boxes that repeat sideways are not touched by this.
- **With one cell size the limits are missed as well.** The error of the drag falls from 7.2 to 2.8 % between 8 and 12 cells, so more cells should bring it home; we did not run them. The error of the pressure difference does not fall (7.3 and 8.2 %), and we do not know why. It is not the fluid being slightly compressible: at half the speed in cells a step it is larger (14 %). Nor is it our way of reading the pressure at the wall, which shifts it by 2 % at most. In two dimensions the same program is within 2 %. The drag on 12 cells was still rising by a few tenths of a percent when the run ended.
- The plan had a finer mesh with three sizes, 31 cells in the diameter. It was replaced by the two meshes with one size when the cause was known, before those ran; the limits stayed the same.
- The participants of the benchmark in 1996 agreed on 6.05 to 6.25 for the drag, which is 2.2 % below to 1.0 % above the reference.
- The inflow program had a fault that was found in two dimensions and cured before these runs.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables and traced a sample of our numbers to the raw files. The corrections asked for were made the same day and have not been reviewed again.

## Repeat it
See [`setup/how_to_run.md`](setup/how_to_run.md).
