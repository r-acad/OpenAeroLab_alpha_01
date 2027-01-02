# Where a wall given as a body acts (3D card solver)

**In one sentence:** whatever the wall form and wherever the surface cuts its cells, a wall given as a body in the three-dimensional card solver acts about 0.6 to 1.3 cells inside the fluid, and the friction it reports by default is 0.19 to 0.71 of the true one. Added up from the stress tensor, an option, it is much nearer, 15 % too low to 15 % too high; this box is too small to judge it more closely.

## What is tested
In the three-dimensional card solver a body is given as a surface of triangles that cuts through the cells. The solver has wall forms (`bouzidi_linear`, its default, and `grad`, the default of the web app) that are meant to put the wall where the surface is, wherever it cuts the cells. Here a flat plate begins to hold a uniform stream. The slowed layer shows at once where the wall really acts, and the friction can be compared too. The plate is moved within its cells: the middle of the first cell outside the surface is 1/4, 3/4 or 7/8 of a cell away.

## The reference
The exact solution of a stream held by a wall (an error function), and the friction that belongs to it, both for the speed that the stream has beside the plate: 1.07 to 1.12 times the speed given at the inflow, because plate and slowed layers narrow the box. See [the sources](reference/SOURCES.md).

## Our calculation
| | |
|---|---|
| Solver | three-dimensional card solver, 27 directions, cumulant collision, one cell size; the copy that the web app runs for one case |
| Plate | 768 cells long, 8.5, 9.5 or 9.25 cells thick, in the middle of a box of 1024 x 8 x 240 cells |
| Stream | 0.08 cells a step, viscosity 0.005 cells squared a step |
| Read | after 1200 and 2400 steps (layer 5 and 7 cells), at four places along the plate, both sides |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| First cell 1/4 of a cell from the surface: cells the wall acts inside the fluid | see figure | see figure | +0.697 (largest of 2 points) | 0.250 | **does not agree** |
| First cell 3/4 of a cell from the surface: cells the wall acts inside the fluid | see figure | see figure | +1.19 (largest of 2 points) | 0.250 | **does not agree** |
| The same, 7/8, solver's default wall form (bouzidi_linear) | see figure | see figure | +1.24 (largest of 2 points) | 0.250 | **does not agree** |
| The same, 7/8, web app's wall form (grad) | see figure | see figure | +1.29 (largest of 2 points) | 0.250 | **does not agree** |
| The same, 7/8, the web app's copy of the solver | see figure | see figure | +1.29 (largest of 2 points) | 0.250 | **does not agree** |
| Friction reported over the exact one, 1/4 | see figure | see figure | -39.0 % (largest of 2 points) | 10.0 % | **does not agree** |
| Friction, 3/4 | see figure | see figure | -63.5 % (largest of 2 points) | 10.0 % | **does not agree** |
| Friction, 7/8, default wall form | see figure | see figure | -78.5 % (largest of 2 points) | 10.0 % | **does not agree** |
| Friction, 7/8, app's wall form | see figure | see figure | -81.4 % (largest of 2 points) | 10.0 % | **does not agree** |
| Friction, 7/8, app's copy | see figure | see figure | -81.4 % (largest of 2 points) | 10.0 % | **does not agree** |
| Friction added up from the stress tensor, 1/4 | see figure | see figure | +15.0 % (largest of 2 points) | for information |  |
| The same, 3/4 | see figure | see figure | +9.00 % (largest of 2 points) | for information |  |
| The same, 7/8 | see figure | see figure | -14.6 % (largest of 2 points) | for information |  |
<!-- end of results -->

Limits: written before the first run (1/4 of a cell, 10 %). Until 2 January 2027 the exact friction on this page was the one for the speed given at the inflow, 7 to 12 % too low, and one row, the stress tensor at 7/8, "agreed" with it. A reviewer found the fault. The speed beside the plate is not the same everywhere (1.06 to 1.15), and added up from the flow's own profiles the friction is 2 to 10 % below the reference used now. So the friction from the stress tensor, 5 to 15 % off, cannot be judged with a limit of 10 % and is given for information. The runs at 7/8 were added after the log of the first run had shown that no wall form acts at 1/4 and 3/4, before any result; those with the stress tensor at 1/4 and 3/4 after the one at 7/8 was known.

![Speed above the plate](results/profiles.png)

## What to keep in mind
- **Most of the surface never meets its wall form.** The program takes every cell as solid that the surface comes near to (within 0.75 of a cell from its middle). The wall forms are used only if the first fluid cell is less than one cell from the surface, so they act only where that distance lies between 0.75 and 1. Everywhere else the flow is turned back half a cell ahead of the first fluid cell, 0.5 to 1.25 cells inside the fluid. At 1/4 the program's log says "Found 0 boundary cells".
- **Where the wall form does act, the first cell stands still.** At 7/8 it should have a fifth of the stream's speed after 1200 steps; with `grad` it has none, with `bouzidi_linear` a twenty-fifth of that, and the wall acts 1.2 to 1.3 cells inside the fluid with both. So the form is no better where it acts than where it does not.
- **The friction added up in the default way is not to be used.** It is 29 to 81 % too low, and by how much depends on where the surface cuts the cells. With `method: "stress_tensor"` under `forces` it is much better but not good: about 14 % too low at 7/8, 13 to 15 % too high at 1/4 and 5 to 9 % too high at 3/4. Lift and drag from pressure were not tested here.
- A body therefore is about one cell too thick on every side. The program's rule for solid cells counts in cells, so this should hold on every mesh, and the error should halve with the cells and fall no faster; no other mesh was run. With 100 cells a chord that is 2 % of the chord in thickness.
- The web app says so itself: its text for this solver gives 1.1 to 1.3 cells and calls its results development only. The measurements behind that text are lost; this page replaces them with a test of its own.
- The wall at the top and bottom of the box, which needs no triangles, [does act where it should](../gpu_moving_plate/README.md).
- Our first runs lacked the setting `periodic_y_amr: true`, without which so narrow a box does not repeat sideways. They were stopped and are not used.
- Box and plate are one block of eight cells wide. One viscosity and one speed. The exact friction counts the steady layer behind the front edge with a formula good to about 3 %; the speed beside the plate adds the larger doubt named above.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables but checked no number at its source. On 2 January 2027 a second one read the raw flows again, confirmed where the wall acts and found the reference friction too low. The corrections were made the same day and have not been reviewed again.

## Repeat it
See [`setup/how_to_run.md`](setup/how_to_run.md).
