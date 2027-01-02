# Sections with a blunt trailing edge: the app's mesh against a mesh made in one piece

**In one sentence:** on its finer level the app's mesh for blunt trailing edges gives the same drag within 0.1 % and the same lowest pressure within 0.001 as a mesh made without its short cuts; on the normal level the drag is 2 % low, which comes from the size of the cells.

## What is tested
Airfoil Lab does not build the mesh of a section with a blunt trailing edge directly. It builds a coarse one and halves its cells once or twice, and puts every new wall point back on the curve of the section. This case asks whether that changes the result.

## The reference
The same solver on a mesh that the generator makes in one piece, with as many cells as the Fine mesh, every wall point on the curve and nothing halved. So only the mesh is under test, not the equations. See [the sources](reference/SOURCES.md).

## Our calculation
| | |
|---|---|
| Solver | low-speed solver, steady march, SST turbulence model |
| Stream | Re 3 million, incompressible, 2 and 8 degrees |
| Transition | at 1 % of the chord on both sides |
| Meshes | app: 175,104 cells (Standard) and 700,416 (Fine); one piece: the same two numbers |
| Runs | 25 and 26 December 2026, all settled; 2 minutes on Standard, 15 to 25 on Fine, on one RTX 3080 |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| 2 degrees, Fine mesh, 700,416 cells: drag | 0.00931 | 0.00932 | +0.0859 % | 0.500 % | agrees |
| 2 degrees, Fine mesh, 700,416 cells: lift | 0.443 | 0.443 | -0.0113 % | 1.00 % | agrees |
| 2 degrees, Fine mesh, 700,416 cells: lowest pressure coefficient | -0.779 | -0.779 | +1.00e-04 | 0.0200 | agrees |
| 2 degrees, Fine mesh, 700,416 cells: pressure coefficient, upper side, mean distance | see figure | see figure | 3.26e-05 (mean of 103 points) | 0.0200 | agrees |
| 8 degrees, Fine mesh, 700,416 cells: drag | 0.0123 | 0.0123 | +0.0893 % | 0.500 % | agrees |
| 8 degrees, Fine mesh, 700,416 cells: lift | 1.07 | 1.07 | -0.0127 % | 1.00 % | agrees |
| 8 degrees, Fine mesh, 700,416 cells: lowest pressure coefficient | -3.40 | -3.40 | +0.000500 | 0.0200 | agrees |
| 8 degrees, Fine mesh, 700,416 cells: pressure coefficient, upper side, mean distance | see figure | see figure | 0.000107 (mean of 103 points) | 0.0200 | agrees |
| 2 degrees, Standard mesh, 175,104 cells: drag | 0.00931 | 0.00914 | -1.90 % | 2.50 % | agrees |
| 2 degrees, Standard mesh, 175,104 cells: lift | 0.443 | 0.444 | +0.229 % | 1.00 % | agrees |
| 2 degrees, Standard mesh, 175,104 cells: lowest pressure coefficient | -0.779 | -0.780 | -0.00100 | 0.000830 | **does not agree** |
| 2 degrees, Standard mesh, 175,104 cells: pressure coefficient, upper side, mean distance | see figure | see figure | 0.000586 (mean of 103 points) | 0.0200 | agrees |
| 8 degrees, Standard mesh, 175,104 cells: drag | 0.0123 | 0.0120 | -2.33 % | for information |  |
| 8 degrees, Standard mesh, 175,104 cells: lift | 1.07 | 1.08 | +0.270 % | 1.00 % | agrees |
| 8 degrees, Standard mesh, 175,104 cells: lowest pressure coefficient | -3.40 | -3.41 | -0.0149 | 0.0200 | agrees |
| 8 degrees, Standard mesh, 175,104 cells: pressure coefficient, upper side, mean distance | see figure | see figure | 0.00236 (mean of 103 points) | 0.0200 | agrees |
| 2 degrees, Standard mesh against one piece with the same 175,104 cells: drag | 0.00913 | 0.00914 | +0.0438 % | for information |  |
| 2 degrees, Standard, mesh used until 26 December 2026: drag | 0.00931 | 0.00922 | -1.04 % | for information |  |
| 2 degrees, Standard, mesh used until 26 December 2026: lowest pressure coefficient | -0.779 | -0.780 | -0.000800 | for information |  |
| 8 degrees, Standard, mesh used until 26 December 2026: drag | 0.0123 | 0.0124 | +1.06 % | for information |  |
| 2 degrees, Fine, mesh used until 26 December 2026: drag | 0.00931 | 0.00937 | +0.569 % | for information |  |
| 2 degrees, Fine, mesh used until 26 December 2026: lowest pressure coefficient | -0.779 | -0.793 | -0.0133 | for information |  |
| 8 degrees, Fine, mesh used until 26 December 2026: drag | 0.0123 | 0.0127 | +3.04 % | for information |  |
| 8 degrees, Fine, mesh used until 26 December 2026: lowest pressure coefficient | -3.40 | -3.59 | -0.195 | for information |  |
<!-- end of results -->

Limits: for the drag they were written before the runs on the one-piece mesh: 0.5 % on Fine, 2.5 % on Standard at 2 degrees. For the other rows the common limits apply ([list](../../README.md)). The lowest pressure on Standard at 2 degrees had a rule of its own, written before the runs: no further off than on the old mesh (0.00083). It misses that by a little, and so the verdict is "partly"; the common limit is 0.02. See the first remark.

![The nose: the mesh until 26 December 2026 and now (the dark lines are lines of equal pressure)](results/nose.png)

![Pressure on the front of the upper side](results/pressure.png)

## What to keep in mind
- **Three written rules failed, and the mesh was adopted all the same.** Two were written at the start. They measured the new mesh against the old one, as if that were right. The one-piece mesh showed that it was not: refining the old mesh made it worse (drag +1.1 % on Standard, +3.0 % on Fine at 8 degrees), because halving straight pieces kept the corners of the coarse nose. The rules of this page were then written, before the runs they judge. One of these failed as well, and is the third: on Standard at 2 degrees the lowest pressure was to be no further off than on the old mesh. It is 0.00097 off, the old mesh 0.00083 (before rounding). The miss is small, but the rule allowed none.
- **On Standard the old mesh has the smaller error in drag:** -1.04 % against -1.90 % at 2 degrees, +1.06 % against -2.33 % at 8. There two errors cancel: at 8 degrees its pressure drag is 11.5 % too high and its friction 6.6 % too low.
- The common limits are wide for this case. The old mesh on Fine would pass those for the lift (-0.08 and -0.47 %), for the mean pressure (0.0035 and 0.0062) and, at 2 degrees, for the lowest pressure. What tells the two meshes apart is the drag, and the lowest pressure at 8 degrees.
- **Results for blunt sections from before 26 December 2026 are on the old mesh** and are not used in this folder.
- The reference is no exact solution. With a quarter of its cells its own drag at 2 degrees is 1.9 % lower, as much as the app's on Standard: the two agree there within 0.05 %.
- **Use the Fine mesh where 2 % of the drag matters.** The error of the normal one comes from its smaller number of cells, not from the way the app builds the mesh. Which of the cells matter was not tested. Fine has an error of its own: if the error falls to a quarter when the cells are halved, about 0.6 % of the drag is still missing there (our estimate).
- One section, two angles, one Reynolds number. The mesh of 39 four-digit sections from 6 to 30 % thickness passes the program's own quality checks; the old one failed them or could not be built for 18.
- Sections with a sharp trailing edge get their mesh in one piece and were never affected.
- The mesh generator was reviewed twice by others than its author, on 162 files of sections; this comparison of flows was not reviewed at that time.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables and read the set-up. On 2 January 2027 a second one worked out the table again from the raw flows and read the rules in our notes. The corrections asked for were made the same day and have not been reviewed again.

## Repeat it
From the repository's folder, with an NVIDIA card (two minutes an angle; with `lowspeed_resolution = "fine"` in [`setup/run.toml`](setup/run.toml) 15 to 30):

```
julia --project=third_party/JXfoil Validation/tools/run_low_speed.jl code_verification/blunt_edge_mesh_check my_results
```

This gives the app's two meshes, but turbulent from the nose: the app's settings cannot give a place of transition, so the loads will differ a little from the ones here. The one-piece mesh was made with an internal tool.
