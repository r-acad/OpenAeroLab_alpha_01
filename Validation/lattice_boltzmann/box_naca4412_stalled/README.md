# Stalled wing section NACA 4412, turbulence box over its rear

**In one sentence:** this is a failure: in the tunnel the flow leaves the surface over the rear of the section, in the turbulence box it stays attached to the tail, and the box is further from the measurements than the steady method around it.

## What is tested
Steady methods predict stall badly because they mix the separated flow wrongly. The hope was that a box of resolved eddies over the rear of the section, fed by the steady method, would do better.

## The reference
Wind tunnel, flying hot wire, by Coles and Wadcock (1979), as given by NASA. NASA warns that the comparison is only qualitative, because the speeds are referred to a place behind the section. See [the sources](reference/SOURCES.md).

## Our calculation
| | |
|---|---|
| Solver | turbulence box: large eddies resolved, WALE model for the small ones, friction from a wall law |
| Stream | angle 13.87 degrees, Reynolds number 1.52 million, turbulent from the nose |
| Box | over the upper side from 0.45 to 1.63 chord, 0.2 wide; inflow, outflow and upper edge from our steady calculation (SST), made-up eddies at the inflow |
| Cells | 250 a chord, 500 and 1000 in the layer; 19 million in all |
| Time | 20 chords of travel, the last 14 read; 28 minutes on one RTX 3080 |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Momentum thickness where the layer comes in, 0.675 chord | 4.72 | 4.32 | -8.39 % | 7.00 % | **does not agree** |
| Momentum thickness at 0.84, 0.90 and 0.95 chord | see figure | see figure | 35.6 % (mean of 3 points) | 9.00 % | **does not agree** |
| Displacement thickness at the same places | see figure | see figure | 33.6 % (mean of 3 points) | 10.0 % | **does not agree** |
| Wall pressure from 0.5 chord to the tail, distance from the tunnel (root of the mean square) | 0 | 0.322 | +0.322 | 0.236 | **does not agree** |
| Two halves of the time, points apart (limit 5, met) | 0 | 2.00 | +2.00 | for information |  |
| For comparison, our steady method alone: momentum thickness at 0.84, 0.90 and 0.95 | see figure | see figure | 13.0 % (mean of 3 points) | for information |  |
| The same, displacement thickness | see figure | see figure | 9.37 % (mean of 3 points) | for information |  |
| Greatest shear stress at 0.675 chord, times 1000 | 6.05 | 9.50 | +57.0 % | for information |  |
<!-- end of results -->

Limits: written on 31 December 2026 before any run. The only one met says that the reading time was long enough. The trial was ended.

![Wall pressure and speed near the tail](results/wall_and_profile.png)

![The box in the flow around the section](results/flow.png)

## What to keep in mind
- **Do not use the box to predict stall on a smooth wing section.** It works where the shape fixes the place where the flow leaves the wall, as on [NASA's hump](../box_nasa_hump/README.md).
- The layer comes in with the momentum thickness 8 % too small, and its eddies are soon half as strong again as in the tunnel (9.5 against 6.1 at 0.675 chord). They carry fast air to the surface, and the flow does not leave it.
- The box cannot act back on the steady flow around it, so the case says nothing about lift.
- How soon the flow leaves the surface depends on the strength of the made-up eddies at the inflow. One could fit it to the measurement. That would no longer be a prediction, and was not done.
- Finer cells may help; published work asks for cells several times finer on smooth walls. Not tried: it needs a larger card.
- Earlier short runs on coarser cells met some of the limits. They had faults at the inflow, and they do not count.
- The tunnel's speeds are divided by the largest value at each place, and its shear is multiplied by 0.93 squared, as NASA advises.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables and compared a sample of the reference values with their source.

## Repeat it
See [how to run](setup/how_to_run.md).
