# Walls that stop the flow at once (3D card solver)

**In one sentence:** the three-dimensional card solver slows a stream between two walls as the exact solution says, with layers only four to six cells thick, but the layer's thickness varies along the channel by more than we allowed, and where two cell sizes meet a wall the default transfer spoils the cells at the wall.

## What is tested
The top and bottom of this solver's box can be walls that hold the fluid (`z_walls: "no_slip"`). A uniform stream fills the channel, and the walls begin to slow it at the first step. The slowed layer grows with the square root of time. A wrong wall position, a wrong viscosity or a difference between top and bottom would show at once.

## The reference
The exact solution, an error function. See [the sources](reference/SOURCES.md).

## Our calculation
| | |
|---|---|
| Solver | three-dimensional card solver, 27 directions, cumulant collision, one cell size |
| Stream | 0.08 cells a step, viscosity 0.005 cells squared a step |
| Cells | 1024 along the channel, 8 across (repeats sideways, `periodic_y_amr: true`), 240 high |
| Read | after 2400 and 4800 steps, at five and three places far behind the inflow, at both walls |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Thickness of the slowed layer, largest error, 2400 steps | 0 % | -1.88 % | -1.88 % | 5.00 % | agrees |
| The same, 4800 steps | 0 % | -2.23 % | -2.23 % | 5.00 % | agrees |
| Speed in the first cell at the wall, largest error | see figure | see figure | +2.75 % (largest of 2 points) | 7.00 % | agrees |
| Profile, largest distance, stream speeds | see figure | see figure | +0.00642 (largest of 2 points) | 0.0200 | agrees |
| Difference between the two walls | see figure | see figure | +0.00905 % (largest of 2 points) | 0.100 % | agrees |
| Thickness the same all along the channel | see figure | see figure | +1.81 % (largest of 2 points) | 1.00 % | **does not agree** |
| Box eight cells wide **without** `periodic_y_amr`: thickness, largest error | 0 % | 40.7 % | +40.7 % | 5.00 % | **does not agree** |
| Two cell sizes at a frictionless wall, **default transfer**: error in the cells at the wall | 0 % | 5.30 % | +5.30 % | 0.500 % | **does not agree** |
| The same, linear transfer | 0 % | 0.0920 % | +0.0920 % | 0.500 % | agrees |
<!-- end of results -->

Limits: written on 27 October 2026 before the first run of this test.

![Profile and thickness](results/profiles.png)

## What to keep in mind
- **A narrow box needs one more setting.** Our box is one block of eight cells wide. With `periodic_y: true` alone such a box does not repeat sideways: its side faces act as poor mirrors, the slowed layer came out 1.4 times too thick, as if the viscosity were twice as large, and the program gave no warning. With `periodic_y_amr: true` the box repeats. We made this mistake in our first run of this page; its result is in the table. The web app always sets both.
- **The thickness varies along the channel** by 1.8 % after 2400 steps and 1.2 % after 4800 (allowed 1 %). The speed in the middle of the channel itself varies by half a percent along it, which explains part of it: the box starts with a pressure wave.
- **Two cell sizes at a wall:** in a uniform stream along frictionless walls, the cells at the wall should keep the stream's speed. With the default (fifth-order) transfer between the cell sizes they were off by up to 5.3 % after 200 steps; with the linear transfer by 0.09 %. These two rows are read from our record of October 2026; the runs are not repeated here.
- A channel with two cell sizes and walls that hold the fluid also failed in October: against the run with one size its first cell was a third too slow and its layer twice as thick, already ahead of the fine cells. Twice as thick is what four times the viscosity gives, and the default does give the coarse cells [four times the viscosity](../gpu_refined_viscosity/README.md). The test was not repeated with the option that cures it.
- An earlier test of the same walls against the layer on a plate (Blasius) failed because the comparison was wrong: the layer was not yet steady. It does not count.
- The layer has only four to six cells. No run with other cells was made, so no order of accuracy is shown.
- The solver's checks of October 2026 had an independent review.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables and compared a sample of the reference values with their source.

## Repeat it
See [`setup/how_to_run.md`](setup/how_to_run.md).
