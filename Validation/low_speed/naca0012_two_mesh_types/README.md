# One section on two kinds of mesh: curved rows, and triangles outside the wall rows

**In one sentence:** with the mesh maker of 29 December 2026 the mesh made for slats and flaps gave NACA 0012 the lift and drag of the normal mesh within 0.04 % and 0.5 % on the finest level; the mesh maker that the repository has today, which needs a trailing edge 0.25 % thick, gives 1.70 % more lift and 1.09 % less drag, both past our limits, and whether the edge or the mesh does this is open.

## What is tested
Sections with slats or slotted flaps need another mesh than a plain section: rows of cells along each wall, a short strip behind each trailing edge, and triangles in all the rest, each cut into three four-sided cells. Here one plain section is computed on both meshes, with the same solver and the same settings. In the runs of 29 December any difference comes from the mesh; with today's mesh maker the trailing edge differs too.

## The reference
The same solver on its normal mesh: curved rows all the way from the wall to the far boundary. It is the mesh of most pages in this folder; its comparison with NASA's programs is [a case of its own](../naca0012_nasa_codes_sst/README.md). See [the sources](reference/SOURCES.md).

## Our calculation
| | |
|---|---|
| Solver | low-speed solver, steady march, SST turbulence model |
| Stream | Re 3 million, 4 degrees, incompressible, turbulent from the nose |
| Meshes | normal: 54,784, 81,920 and 122,880 cells; with triangles: 33,352, 60,100 and 115,426 (29 December), 55,404 (today's mesh maker) |
| First row | 7 millionths of the chord on all of them; the 64 rows next to the wall are the same (standard level) |
| Runs | night of 29 December 2026, on the processor, all settled; the standard pair also on an RTX 3080, with the same loads to every digit printed: 57 s on the normal mesh, 42 s on the other. Today's mesh maker: 1 January 2027, on the processor, settled |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Today's mesh maker, 55,404 cells, edge 0.25 % thick: pressure coefficient, upper side, mean distance | see figure | see figure | 0.00601 (mean of 103 points) | 0.0200 | agrees |
| Today's mesh maker, 55,404 cells, edge 0.25 % thick: pressure coefficient, lower side, mean distance | see figure | see figure | 0.00375 (mean of 103 points) | 0.0200 | agrees |
| Today's mesh maker, 55,404 cells, edge 0.25 % thick: wall friction, upper side, mean distance | see figure | see figure | 2.08 % (mean of 103 points) | 3.00 % | agrees |
| Today's mesh maker, 55,404 cells, edge 0.25 % thick: lift | 0.435 | 0.442 | +1.70 % | 0.500 % | **does not agree** |
| Today's mesh maker, 55,404 cells, edge 0.25 % thick: drag | 0.00950 | 0.00940 | -1.09 % | 1.00 % | **does not agree** |
| 29 December, standard level, 60,100 cells against 81,920: lift | 0.435 | 0.436 | +0.127 % | for information |  |
| 29 December, standard level, 60,100 cells against 81,920: drag | 0.00950 | 0.00938 | -1.24 % | for information |  |
| 29 December, standard level: pressure coefficient, upper side, mean distance | see figure | see figure | 0.000648 (mean of 103 points) | for information |  |
| 29 December, standard level: pressure coefficient, lower side, mean distance | see figure | see figure | 4.19e-05 (mean of 103 points) | for information |  |
| 29 December, standard level: wall friction, upper side, mean distance | see figure | see figure | 0.0842 % (mean of 103 points) | for information |  |
| 29 December, fine level, 115,426 against 122,880: lift | 0.434 | 0.435 | +0.0419 % | for information |  |
| 29 December, fine level, 115,426 against 122,880: drag | 0.00953 | 0.00948 | -0.472 % | for information |  |
| 29 December, fine level: pressure coefficient, upper side, mean distance | see figure | see figure | 0.000192 (mean of 103 points) | for information |  |
| 29 December, fine level: pressure coefficient, lower side, mean distance | see figure | see figure | 6.43e-05 (mean of 103 points) | for information |  |
| 29 December, fine level: wall friction, upper side, mean distance | see figure | see figure | 0.0858 % (mean of 103 points) | for information |  |
| 29 December, coarse level, 33,352 cells against 54,784: lift | 0.436 | 0.427 | -2.10 % | for information |  |
| 29 December, coarse level: drag | 0.00944 | 0.00942 | -0.191 % | for information |  |
| 29 December, standard level, far boundary at 80 chords in place of 40: drag | 0.00950 | 0.00938 | -1.25 % | for information |  |
| The same, triangles growing half as fast, 97,264 cells: drag | 0.00950 | 0.00936 | -1.46 % | for information |  |
| Normal mesh, standard against fine level: drag | 0.00953 | 0.00950 | -0.273 % | for information |  |
<!-- end of results -->

Limits, written before the runs of 29 December: lift within 0.5 %, drag within 1 %, and no more than three times the time. For pressure and friction the common limits apply ([list](../../README.md)). They judge what a reader can repeat, the run with today's mesh maker; the runs of 29 December are for information.

![The two meshes, cells coloured by the speed of the flow](results/mesh.png)

![Lift and drag on three levels, runs of 29 December](results/loads.png)

![Pressure and friction on the upper side, runs of 29 December](results/pressure.png)

## What to keep in mind
- **Two limits are missed with today's mesh maker,** the lift by 1.70 % where 0.5 % was allowed and the drag by 1.09 % where 1 % was. Pressure and friction stay within theirs.
- **The cause is open.** The two sections are not the same: the mesh maker needs a thick trailing edge, the normal mesh ends in a point. Our panel method, asked with both shapes, finds 5.8 % more lift and 0.75 % more drag with the thick edge (XFOIL's equations: 5.4 % more lift). So it agrees about the direction of the lift, but its step is three times as large, and its drag goes the other way. The thick section on the normal mesh for blunt edges would tell; it has not been computed yet.
- **The runs of 29 December** met every limit but one: the drag on the standard level was 1.24 % low. The friction was the same (0.00722), the pressure drag lower by 0.00011. The mesh was adopted all the same, because on the finest level both limits were met and the gap halved.
- **The coarse mesh with triangles is too coarse:** its lift is 2.1 % low. It is not offered in the program.
- Two variants show where the gap does not come from: a far boundary at 80 chords in place of 40 changes nothing, and triangles that grow half as fast change the drag by 0.2 %, in the wrong direction.
- One section, one angle, one Reynolds number, attached flow. Nothing here tests a slot; the pages on [slats and flaps](../../README.md) do.
- The reference is our own solver. Its drag still moves by 0.3 % from the standard to the finest level.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables, worked out derived figures again. The corrections asked for were made the same day and have not been reviewed again.

## Repeat it
From the repository's folder. The normal mesh, on an NVIDIA card (a minute):

```
julia --project=third_party/JXfoil Validation/tools/run_low_speed.jl low_speed/naca0012_two_mesh_types my_results
```

The mesh with triangles, as the mesh maker builds it today; with `cuda` in place of `cpu` on a card:

```
julia --startup-file=no --threads=4 --project=solvers/pbcav_s1030/src/pbcav Validation/controls_and_flaps/30p30n_lift/setup/run_elements.jl low_speed/naca0012_two_mesh_types my_results cpu
```

The runs of 29 December used an earlier mesh maker that took sharp trailing edges; they cannot be repeated with the repository as it is.
