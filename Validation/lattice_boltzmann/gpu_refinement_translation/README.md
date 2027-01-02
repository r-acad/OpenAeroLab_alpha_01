# A refined mesh moved across the edge of a repeating box (3D card solver)

**In one sentence:** a sphere with three cell sizes around it gives the same flow in every cell whether it stands in the middle of a box that repeats sideways or right on its edge, but with the 39-direction lattice even a uniform stream does not survive two cell sizes.

## What is tested
In a box that repeats sideways no place is special. If a body and the finer cells around it are moved sideways, with parts coming back in on the other side, nothing may change. This finds faults in the bookkeeping of refined meshes, which a plausible flow hides well.

## The reference
The same flow at another place, or a uniform stream that must stay uniform. Nothing is compared with a measurement here. See [the sources](reference/SOURCES.md).

## Our calculation
| | |
|---|---|
| Solver | three-dimensional card solver, 27 directions, cumulant collision, periodic sides with refinement (`periodic_y_amr`) |
| Sphere | three cell sizes, 200 steps, once in the middle and once cut in two by the edge |
| Other runs | uniform stream; cylinder at Reynolds number 40 with three sizes (8 to 32 cells a diameter) and with 32 everywhere; the 39-direction lattice with two sizes |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Moved sphere: density, largest difference of all cells | 0 | 0 | 0 | 1.00e-06 | agrees |
| Moved sphere: speed, cells a step, the stream being 0.08 | 0 | 0 | 0 | 1.00e-06 | agrees |
| Moved sphere: drag, share | 0 | 0 | 0 | 0.000100 | agrees |
| Uniform stream through three cell sizes cut by the edge, share of the speed | 0 | 1.50e-05 | +1.50e-05 | 0.000100 | agrees |
| The same run on the processor and on the card, density | 0 | 7.70e-07 | +7.70e-07 | 1.00e-05 | agrees |
| Density along a cylinder that spans the box, largest change | 0 | 3.10e-07 | +3.10e-07 | 1.00e-05 | agrees |
| Drag of a cylinder, Reynolds number 40, three cell sizes against the finest everywhere, at the same time | 0 % | -0.780 % | -0.780 % | 3.00 % | agrees |
| **39-direction lattice**: uniform stream through two cell sizes at Reynolds number 10, share of the speed | 0 | 0.0120 | +0.0120 | 0.000100 | **does not agree** |
| **39-direction lattice**: the same at the default viscosity | 0 | 1.00 | +1.00 | 0.000100 | **does not agree** |
<!-- end of results -->

Limits: written in October 2026 before the runs; for the moved sphere the stricter of the two limits of that plan is used.

![Speed on a line](results/line.png)

![The two flows](results/sphere.png)

## What to keep in mind
- **This shows that the program is consistent, not that the flow is right.** The sphere's run is a start-up of 200 steps with coarse cells. Its drag is no result.
- **The test failed at first,** by 5 % of the density. Near the inflow and the floor the transfer between cell sizes read numbers from outside its table. That was cured on 27 October 2026, and the cure is in the public version. Earlier runs with finer cells within three coarse cells of those faces may be wrong.
- **The 39-direction lattice fails:** a uniform stream through two cell sizes is off by 1 % of its speed in a thick fluid and by all of it at the default viscosity. It fails as badly in a box that does not repeat, so the fault is in its transfer between cell sizes. Use that lattice with one cell size only.
- The cylinder's run with three sizes was to go on for 40 diameters of travel and went on for 10, by an error in its settings. Its drag had settled; against the settled drag of the other run it is 0.2 % off.
- All runs used the solver's default viscosity rule, which gives coarse cells [too much viscosity](../gpu_refined_viscosity/README.md). Equal flows do not show that.
- Only the sphere was repeated with the public version. The other rows are read from our record of 27 October 2026; the fields are no longer stored.
- The program changes had three independent reviews in October.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables but checked no number at its source.

## Repeat it
See [`setup/how_to_run.md`](setup/how_to_run.md).
