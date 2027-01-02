# Laminar flow between tilted plates

**In one sentence:** between two plates turned by 0, 15, 30 or 45 degrees about the flow direction the processor octree solver gives the exact parabola with an error that falls with the square of the cell size (0.2 % with 24 cells across); only the coarsest mesh, 6 cells across, misses one of the limits.

## What is tested
The solver cuts a body's surface, given as triangles, through a grid of cubes. This flow shows whether that wall sits where it should, whatever its place inside a cell and its angle about the flow direction. The stream itself always runs along a line of the grid.

## The reference
The exact solution, a parabola. See [the sources](reference/SOURCES.md).

## Our calculation
| | |
|---|---|
| Solver | processor octree solver, 19 directions, one cell size, second-order wall for triangles, no eddy model, stabiliser off |
| Stream | laminar, driven by a uniform force, from rest to the steady state |
| Cells | 6, 12 and 24 from plate to plate |
| Runs | 12: four angles, three meshes, the plates at random places inside a cell; 7 minutes in all on two processor threads, 64 bits |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Order of accuracy: shortfall below 2, worst angle | see figure | see figure | +0.162 (largest of 4 points) | 0.200 | agrees |
| Place of the wall, 24 cells across | see figure | see figure | +0.00290 cells (largest of 4 points) | 0.0500 cells | agrees |
| Place of the wall, 12 cells across | see figure | see figure | +0.0102 cells (largest of 4 points) | 0.0500 cells | agrees |
| Place of the wall, 6 cells across | see figure | see figure | +0.0594 cells (largest of 4 points) | 0.0500 cells | **does not agree** |
| Friction on the plates, all meshes, share of the driving force | see figure | see figure | +0.000120 (largest of 12 points) | 0.0100 | agrees |
| Largest error of the speed, 24 cells across, share of the speed in the middle | see figure | see figure | +0.00196 (largest of 4 points) | for information |  |
| The same, 6 cells across | see figure | see figure | +0.0500 (largest of 4 points) | for information |  |
<!-- end of results -->

Limits: written on 3 November 2026 before the first run.

![Speed between the plates and error against cells](results/channel.png)

## What to keep in mind
- **One limit is missed, on the coarsest mesh.** The wall should be within 0.05 cells of its true place. At 0 degrees with 6 cells across it is 0.059 off. With 12 and 24 cells it is within 0.010 and 0.003. The automatic test in the repository looks at the finest mesh only.
- **A stream that crosses the grid at an angle is not tested here.** The plates are turned about the flow direction only. On a wing the air climbs and falls along a sloping wall, across the lines of the grid.
- **The row on friction cannot show a wall in the wrong place.** In a steady channel the plates' friction equals the driving force wherever the wall acts: at 0 degrees with 6 cells across, the wall is 0.059 cells off and the speed 5 %, and the friction is still right to 0.000003. The row shows only that the force on the plates is added up correctly.
- One viscosity only, that of a thick fluid (relaxation time 0.8). The place of a wall of this kind can move with the viscosity.
- The order between two neighbouring meshes scatters from 1.6 to 2.5, because the plates lie at random places inside a cell. The table judges the order over both halvings: 1.84 to 2.34.
- The flow is laminar and slow. This says nothing about turbulent walls, for which the octree solver has no usable wall model (see the turbulent channel computed with it).
- With a change of cell size inside the channel the friction is 1 % too high; that is part of the case on changes of cell size.
- **Review:** on 2 January 2027 an independent reviewer traced the numbers of this page to their source. After it the words "at any angle" were narrowed to the angle about the flow direction, and the remarks on friction and viscosity were added. The changes have not been reviewed again.

## Repeat it
See [how to run](setup/how_to_run.md): one command, 7 minutes on a processor.
