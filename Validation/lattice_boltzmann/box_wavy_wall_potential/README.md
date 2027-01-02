# Flow without friction over a wavy wall

**In one sentence:** the pressure on a curved wall comes out within 2 % of its swing with 40 cells a wave length and improves by a factor of three when the cells are halved, but with the default setting the finest run blew up; a little extra viscosity in the thinnest cut cells cures that.

## What is tested
On a curved wall the pressure is carried by cells cut to odd shapes and sizes. Without friction and turbulence the exact pressure is known, so every error seen here is an error of the wall.

## The reference
The exact flow without friction over this wave. See [the sources](reference/SOURCES.md).

## Our calculation
| | |
|---|---|
| Solver | turbulence box, cut wall, no friction, no eddy model |
| Stream | 0.04 cells a step; viscosity so small that the Reynolds number on the wave length is 16,000 |
| Cells | 40, 80 and 160 a wave length; smallest cut cell 0.002 to 0.02 of a cell |
| Runs | ten: five waves, each with the default and with extra viscosity in thin cells; read after four wave lengths of travel, mean over the fifth; 13 minutes on four processor threads, double precision |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| **Default.** Pressure on the wall, height 2, length 40 cells: root mean square error, percent of the swing | 0 % | 1.72 % | +1.72 % | 3.00 % | agrees |
| The same wave, cells half as large (4, 80) | 0 % | 0.479 % | +0.479 % | 1.70 % | agrees |
| Runs of five that blew up | 0 | 1.00 | +1.00 | 0 | **does not agree** |
| A wave twice as steep (4, 40) | 0 % | 2.77 % | +2.77 % | for information |  |
| Largest error at one cell, all waves (the fifth blew up) | see figure | see figure | +13.1 % (largest of 4 of 5 points) | for information |  |
| **With extra viscosity 0.02 in thin cells** (used over the hump): height 2, length 40 | 0 % | 2.22 % | +2.22 % | 3.00 % | agrees |
| The same, cells half as large (4, 80) | 0 % | 0.711 % | +0.711 % | 2.20 % | agrees |
| The same, cells a quarter as large (8, 160) | 0 % | 0.278 % | +0.278 % | 0.700 % | agrees |
| Runs of five that blew up, with 0.02 | 0 | 0 | 0 | 0 | agrees |
<!-- end of results -->

Limits: 3 % for the wave of height 2 and length 40, and a smaller error with smaller cells, both written on 29 December 2026 before the first run. The limits of the finer runs are the errors found on the next coarser cells.

![Pressure on the wall and error against cell size](results/wavy_wall.png)

## What to keep in mind
- **The blow-up is new.** It came on the finest cells (160 a wave length), which had not been tried before this repeat. These runs have no eddy model. In a turbulent flow the eddy model adds viscosity everywhere, and none of the turbulent cases shown in this folder blew up. Still, for a curved wall the setting `slim=0.02` is the safer one; the run over NASA's hump used it.
- The extra viscosity costs accuracy on coarse cells: 2.2 instead of 1.7 %.
- Single cells can be off by much more than the mean: 2 to 13 % of the swing.
- The flow has a little viscosity; the exact one has none. What that adds has not been separated.
- The public version gave the same numbers as the runs of 29 December 2026, to all digits kept.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables and compared a sample of the reference values with their source.

## Repeat it
From the repository's folder (13 minutes):

```
julia --project=solvers/pbcav_s1030/src/pbcav --threads=4 Validation/lattice_boltzmann/box_wavy_wall_potential/setup/wavy_wall.jl my_results
```
