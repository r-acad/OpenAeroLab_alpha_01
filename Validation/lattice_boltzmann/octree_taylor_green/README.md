# Decay of the Taylor-Green vortex in two dimensions

**In one sentence:** the processor octree solver gives the decay of four vortices in a box with an error of 0.05 % at 16 cells a side and 0.003 % at 64, falling with the square of the cell size.

## What is tested
A flow in which speed and pressure vary in two directions, so that the pressure and the transport of momentum matter, not only the viscosity. The error must fall with the square of the cell size.

## The reference
An exact solution of the flow equations. See [the sources](reference/SOURCES.md).

## Our calculation
| | |
|---|---|
| Solver | processor octree solver, 19 directions, recursive regularised collision, one cell size, no eddy model, stabiliser off |
| Stream | none; four vortices, highest speed 0.002 cells a step (Mach number 0.003) |
| Cells | 16, 32, 64 a side |
| Runs | three, seconds each on two processor threads, 64-bit numbers |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Order of accuracy from 32 to 64 cells: shortfall below 2 | 0 | 0.0166 | +0.0166 | 0.200 | agrees |
| Order of accuracy from 16 to 32 cells: shortfall below 2 | 0 | 0 | 0 | 0.200 | agrees |
| Kinetic energy left, 64 cells, error over the exact value | 0 | 2.75e-05 | +2.75e-05 | for information |  |
| The same, 16 cells | 0 | 0.000499 | +0.000499 | for information |  |
<!-- end of results -->

Limits: written on 3 November 2026 before the first run (order at least 1.8).

![Kinetic energy and error](results/taylor_green.png)

## What to keep in mind
- The speed is very low, so that errors from the method's slight compressibility do not show. At the speeds used for aeroplanes (0.05 to 0.1 cells a step) they come on top. How large they are is not shown here.
- The order from 16 to 32 cells depends on how the run is started: an earlier version gave 4.25, this one 2.19. Only the step from 32 to 64 cells (1.98) means much.
- Meshes of 32, 64 and 128 cells had been planned; 16, 32 and 64 were run.
- The stabiliser is off, unlike in the solver's default; see [the cost of the stabiliser](../octree_stabiliser_damping/README.md).
- This is the two-dimensional, laminar flow. The well-known three-dimensional case at Reynolds number 1600, which becomes turbulent, has not been run.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables and worked out derived figures again. The corrections asked for were made the same day and have not been reviewed again.

## Repeat it
See [how to run](setup/how_to_run.md): one command, 3 minutes on a processor.
