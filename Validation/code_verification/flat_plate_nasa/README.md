# Turbulent flat plate against NASA's programs

**In one sentence:** on 13056 cells the wall friction at the usual station lies 1.6 % below the mean of three other programs on a grid sixteen times larger, and it comes closer with every finer grid.

## What is tested
The simplest turbulent flow along a wall. With a turbulence model there is no exact solution, but several programs with nearly the same model agree on fine grids. So this tests the SST model and the treatment of the wall as they are programmed, not whether the model is true.

## The reference
NASA's collection for this purpose: three incompressible programs on 208,896 cells for the friction at one station, and CFL3D for the friction along the plate ([sources](reference/SOURCES.md)). The mean of the three is 0.002716; they lie within 0.38 % of each other.

## Our calculation
| | |
|---|---|
| Flow | incompressible, Re 5 million per unit length, plate from 0 to 2, NASA's values for the turbulence of the stream |
| Grids | NASA's own: 816, 3264, 13056 cells; the first cell lies at y+ of 0.4 at most on the finest |
| Scheme | the solver's default, marched in time until nothing changes |
| Runs | 140, 240, 439 steps, all settled |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Wall friction at x = 0.97, 13056 cells | 0.00272 | 0.00267 | -1.58 % | 2.00 % | agrees |
| Its distance on 13056 cells over that on the grid before (must be below 1) | 0 | 0.510 | +0.510 | 0.999 | agrees |
| Friction along the plate from 0.1 to 1.9, worst point, against CFL3D | see figure | see figure | -1.04 % (largest of 88 points) | 3.00 % | agrees |
| Drag of the plate, 13056 cells, against CFL3D on the same grid | 0.00283 | 0.00283 | +0.249 % | for information |  |
| Wall friction at x = 0.97 today against October's solver, 13056 cells | 0.00267 | 0.00267 | -3.74e-08 % | for information |  |
<!-- end of results -->

Limits: written before the runs of October 2026: 2 % at x = 0.97 on the finest settled grid, a distance that shrinks, and 3 % along the plate. A goal of 1 % was written down beside the limit; it is missed.

| cells | friction at 0.97, today | October | distance from 0.002716 | the three programs on the same grid |
|---|---|---|---|---|
| 816 | 2.546474e-03 | 2.546474e-03 | -6.26 % | 0.002504 to 0.002647 |
| 3264 | 2.632393e-03 | 2.632393e-03 | -3.10 % | 0.002619 to 0.002677 |
| 13056 | 2.673621e-03 | 2.673621e-03 | -1.58 % | 0.002676 to 0.002701 |

![Friction along the plate and against the cell size](results/friction.png)

## What to keep in mind
- **The grid is still coarse.** On it the three other programs are 0.7 to 1.3 % below their own values on the largest grid as well. Carried on to cells of no size, our three values give 0.002712 (-0.2 %), but they fall with order 1.1 only, so this is a rough figure.
- The next grid, 52,224 cells, has not settled on the processor: in October it was stopped after an hour. It should be run on a graphics card.
- The models are not quite the same: NASA's results use the vorticity in the production of turbulence, ours the strain. On a flat plate the two are nearly equal.
- CFL3D computed at Mach 0.2; ours is incompressible. At the station the incompressible mean lies +1.0 % from CFL3D's value.
- The Spalart-Allmaras model was not run on this plate.
- October's runs were reviewed independently ("stands with corrections"; two repairs followed and left these numbers alone).
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables, compared a sample of the reference values with their source, traced a sample of our numbers to the raw files, worked out derived figures again and read the set-up.

## Repeat it
About a quarter of an hour on four threads, from the repository's folder (add `0,1,2,3` for the fourth grid: hours):

```
julia --startup-file=no --threads=4 --project=solvers/pbcav_s1030/src/pbcav Validation/code_verification/flat_plate_nasa/setup/run.jl my_results
```
