# Waves, a vortex and mass across a change of cell size

**In one sentence:** in the processor octree solver a vortex and a shear wave cross a change of cell size almost untouched (errors below 1 %), but the solver does not keep the mass exactly there: a closed box gains up to 0.04 % of its mass in one passage, hundreds of times more than we allowed.

## What is tested
The solver uses small cells near a body and cells twice as large further out. Where two sizes meet, values must be passed from one to the other. A poor passage reflects sound, damps eddies or leaks mass. Five simple flows show what ours does.

## The reference
Exact solutions, and the same flow with one cell size. See [the sources](reference/SOURCES.md).

## Our calculation
| | |
|---|---|
| Solver | processor octree solver, 19 directions, values passed by cubic interpolation, stabiliser off, no eddy model, 64-bit numbers |
| Flows | uniform stream, shear wave, carried vortex, disturbed flow in a closed box, channel |
| Cells | two or three sizes; the vortex core is 8 fine or 4 coarse cells wide in radius |
| Runs | 3 minutes together on two processor threads; the two mass runs are older, see below |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Uniform stream through three cell sizes, largest error of the speed | 0 cells a step | 5.20e-16 cells a step | +5.20e-16 cells a step | 1.00e-09 cells a step | agrees |
| Shear wave across the change, added viscosity | 0 % | 0.540 % | +0.540 % | 2.00 % | agrees |
| Shear wave along the change, added viscosity | 0 % | 0.150 % | +0.150 % | 2.00 % | agrees |
| Carried vortex, peak speed after one passage | 0 % | -0.203 % | -0.203 % | 1.00 % | agrees |
| Carried vortex, place of the centre | 0 fine cells | 0.0490 fine cells | +0.0490 fine cells | 0.640 fine cells | agrees |
| Carried vortex, pressure noise, share of its depth | 0 % | 0.274 % | +0.274 % | 1.00 % | agrees |
| **Mass gained in one passage**, density waves of 1 % | 0 | 6.51e-05 | +6.51e-05 | 1.00e-06 | **does not agree** |
| **Mass gained in one passage**, Taylor-Green vortices | 0 | 0.000354 | +0.000354 | 1.00e-06 | **does not agree** |
| Channel with the change inside, place of the wall | 0 cells | 0.00300 cells | +0.00300 cells | 0.0500 cells | agrees |
| Channel with the change inside, wall friction | 0 % | 1.03 % | +1.03 % | 1.00 % | **does not agree** |
| Channel with one cell size, wall friction | 0 % | 0.000355 % | +0.000355 % | for information |  |
| Vortex on coarse cells everywhere, peak speed | 0 % | 0.706 % | +0.706 % | for information |  |
| Vortex on coarse cells everywhere, place of the centre | 0 fine cells | 0.203 fine cells | +0.203 fine cells | for information |  |
<!-- end of results -->

Limits: written on 3 November 2026 before the first runs.

![Vortex passing through finer cells](results/vortex.png)

![Cut through the vortex, and added viscosity](results/interface.png)

## What to keep in mind
- **The mass is not kept.** The passage between cell sizes is not conservative. The gain comes mostly in the first two passages and then stops growing. It is the same without the density waves, so they are not its cause. In a flow with an inlet and an outlet this does not pile up, but a closed box should not be run with several cell sizes. The repository's own test runs the first of the two flows and passes, because it ends after 1.2 passages and allows a gain of 0.0001, a hundred times the limit used here.
- **The vortex would meet its three limits without any fine cells.** With coarse cells everywhere its peak is 0.71 % off, its place 0.20 cells and the pressure noise is 0.34 %. What says something is the comparison: with fine cells in the middle the errors of peak and place are 0.29 and 0.24 of those.
- **The friction in the channel misses its limit narrowly:** 1.03 % against 1 %. With one cell size the error is 0.0004 %, so all of it comes from the change of size.
- The cubic passage matters. With linear passage the same wave of 32 fine cells loses energy as if the viscosity were 19 % larger; that form was dropped.
- On fine meshes the added viscosity turns slightly negative (-0.1 to -0.4 %). It is measured against the mean of two runs with one cell size, so values this small mean little.
- The mass numbers come from runs of 3 November 2026 on a small box (32 fine cells). The other rows were run again with the public version on 1 January 2027.
- In this test the solver's stabiliser is off; its default adds viscosity of its own, see [what the stabiliser costs](../octree_stabiliser_damping/README.md).
- **Review:** on 2 January 2027 an independent reviewer traced the numbers of this page to their source. After it the sentence on a smaller gain of mass in a gentle flow was taken out, because it was false, and the remark on the vortex was added. The changes have not been reviewed again.

## Repeat it
See [how to run](setup/how_to_run.md): one command, 3 minutes on a processor.
