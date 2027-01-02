# Sphere at Reynolds number 100

**In one sentence:** with 32 cells in the sphere's diameter and a box 20 diameters wide the processor octree solver gives a drag 1.6 % above the published value, inside the 2 % we had allowed; in a narrow box, or with 16 cells, it misses.

## What is tested
At Reynolds number 100 the flow around a sphere is steady and has a closed ring of turning fluid behind it. Friction and pressure both count in the drag, and both must come out of cells cut by a round surface. Cells of up to five sizes surround the sphere, so the changes of cell size are tested as well.

## The reference
Drag coefficients from other calculations, collected in a table by Liska and Colonius (2016). We use 1.087 (Kim, Kim and Choi 2001). The others, one left aside, lie between 1.084 and 1.10. See [the sources](reference/SOURCES.md).

## Our calculation
| | |
|---|---|
| Solver | processor octree solver, 19 directions, default stabiliser (0.98), no eddy model |
| Wall | the sphere cuts the cells; the cut is taken into account (interpolated bounce-back) |
| Cells | 16 or 32 in the diameter at the sphere, three to five sizes; 100,000 to 200,000 in all |
| Box | narrow: 9 diameters wide, 12 long; wide: 20 wide, 26 long. Uniform stream on the sides |
| Speed | 0.05 cells a step (Mach number 0.09) |
| Run | 40 diameters of travel, read over the last ten |
| Time | 3 to 8 minutes a run on four threads of a processor |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Drag coefficient, 32 cells a diameter, box 20 diameters wide | 1.09 | 1.10 | +1.56 % | 2.00 % | agrees |
| The same, movement over the last quarter of the run | 0 % | 0.00630 % | +0.00630 % | 0.100 % | agrees |
| Drag coefficient, 32 cells, box 9 diameters wide | 1.09 | 1.12 | +2.69 % | for information |  |
| Drag coefficient, 16 cells, box 9 diameters wide | 1.09 | 1.15 | +5.65 % | for information |  |
| The same, one cell size everywhere (November 2026) | 1.09 | 1.13 | +4.41 % | for information |  |
<!-- end of results -->

Limits: written before the runs.

![Drag in time](results/drag.png)

![Speed in the middle plane](results/flow.png)

## What to keep in mind
- **The box matters as much as the cells.** With 32 cells the drag is 2.7 % too high in the narrow box and 1.6 % in the wide one. With 16 cells it is 5.7 % too high in the narrow box.
- **The error about halves when the cells are halved,** as with the [cylinder](../octree_cylinder_in_channel/README.md); it should fall to a quarter. The narrow box hides a part of the gain: it adds about 1.1 % with any cells. Without that the error falls to about a third. We do not know what the rest is. No run with 64 cells was made.
- The limit was 2 %; the published values themselves are 1.5 % apart. A stricter judgement is not possible with this reference.
- The same settings gave slightly less drag in November 2026: 1.139 instead of 1.148 with 16 cells, 1.113 instead of 1.116 with 32. We have not traced the difference (the solver and the triangles of the sphere are both newer). With one cell size everywhere the drag was 1.135, so the changes of cell size cost only 0.3 %.
- Only the drag is compared. The length of the ring behind the sphere was not read.
- The reference is a calculation, not a measurement, and was read from a table in a later paper.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables, compared a sample of the reference values with their source, traced a sample of our numbers to the raw files and worked out derived figures again. The corrections asked for were made the same day and have not been reviewed again.

## Repeat it
See [`setup/how_to_run.md`](setup/how_to_run.md).
