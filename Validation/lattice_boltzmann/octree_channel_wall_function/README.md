# Turbulent channel on coarse cells, with and without the wall function

**In one sentence:** on coarse cells the processor octree solver gives a turbulent channel that is 12 % too slow, and its experimental wall function, which should cure this, makes it 24 % too slow.

## What is tested
At high Reynolds number nobody can afford cells small enough for the thin layer at a wall. A wall function replaces that layer by a known law. This case asks whether the octree solver can use such coarse cells, with its wall function and without it.

## The reference
A direct simulation in which every eddy is resolved. See [the sources](reference/SOURCES.md).

## Our calculation
| | |
|---|---|
| Solver | processor octree solver, 19 directions, WALE eddy model, stabiliser 0.98 |
| Stream | friction Reynolds number 2000, driven by a uniform force |
| Cells | one size, 20 in half the channel's width; the first lies 50 wall units from the wall |
| Wall | speed zero at the wall (default), or the wall function |
| Runs | 120,000 steps each, 15 minutes on twelve processor threads |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| **Mean speed, wall function off (default)** | 21.8 friction speeds | 19.1 friction speeds | -12.5 % | 5.00 % | **does not agree** |
| Mean speed, wall function on | 21.8 friction speeds | 16.7 friction speeds | -23.5 % | 5.00 % | **does not agree** |
| Friction speed given by the wall function over the true one | 1.00 | 0.552 | -44.8 % | 5.00 % | **does not agree** |
| Friction of the walls over the driving force, off | 1.00 | 1.04 | +3.60 % | for information |  |
| Friction of the walls over the driving force, on | 1.00 | 1.02 | +2.00 % | for information |  |
| Second cell from the wall, off | 17.4 friction speeds | 8.72 friction speeds | -49.9 % | for information |  |
| Second cell from the wall, on | 17.4 friction speeds | 8.89 friction speeds | -48.9 % | for information |  |
<!-- end of results -->

Limits: 5 % of the mean speed, the limit that our other solver for turbulent channels had to meet. This run was made without a written limit.

![Profiles and history](results/wall_function.png)

## What to keep in mind
- **The wall function of this solver is not fit for use.** It is public, marked experimental and off by default. The wall takes about three times the stress that the law asks for, because the exchange between a coarse cell and the wall is not the simple viscous one that it assumes.
- Without it the channel is also wrong, by 12 %: at this cell size the solver cannot give turbulent wall friction. Since the friction is fixed here, a mean speed 12 % too low means a friction coefficient about 30 % too high.
- Two repairs were tried and dropped. One let the speed run away. The other took the right stress from the wall, but the mean speed ended above 25 friction speeds and was still rising, and on tilted walls it was unstable.
- The [turbulence box](../box_channel_retau2000/README.md) does this same channel within 2 % with another wall treatment. Use it for turbulent walls.
- Both runs still slow down by 0.7 % in the last 20,000 steps, so the final values would be slightly lower.
- One mesh, one Reynolds number, walls along the grid only.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables, compared a sample of the reference values with their source and worked out derived figures again.

## Repeat it
See [how to run](setup/how_to_run.md): two commands, 15 minutes each on twelve threads.
