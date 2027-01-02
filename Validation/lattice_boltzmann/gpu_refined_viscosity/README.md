# Viscosity of the coarse cells in a refined mesh (3D card solver)

**In one sentence:** in a mesh with two cell sizes the three-dimensional card solver gives the coarse cells, by default, four times the viscosity asked for; the setting `level_viscosity: "physical"` brings it back to within 0.3 %.

## What is tested
Every halving of the cell halves the time step as well. To keep one viscosity in the whole flow, the relaxation time has to change from cell size to cell size in the right way. If it changes in the wrong way, the flow in the coarse cells is thicker than asked for: four times one size up, sixteen times two sizes up.

## The reference
The exact decay of a wave of the speed. See [the sources](reference/SOURCES.md).

## Our calculation
| | |
|---|---|
| Solver | three-dimensional card solver, 27 directions, cumulant collision, eddy model and extra damping off |
| Stream | uniform, with a wave across it, 1 m long |
| Cells | 32 a wave; in the runs with two sizes a block 1 m long with 64 |
| Time | 800 steps of the coarse cells; the decay is read between 400 and 800 |
| Runs | public version, on the processor, 3 to 17 minutes each. The same runs in October 2026, on the processor and on the card, gave the same numbers within 0.2 % |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| One cell size | 0 % | 0.387 % | +0.387 % (largest of 1 points) | 5.00 % | agrees |
| **Default**, two cell sizes, in the coarse cells | 0 % | 300 % | +300 % (largest of 1 points) | 5.00 % | **does not agree** |
| Option "physical", two cell sizes, in the coarse cells | 0 % | 0.264 % | +0.264 % (largest of 1 points) | 5.00 % | agrees |
| Option "physical", in the fine cells | 0 % | 1.81 % | +1.81 % (largest of 1 points) | 10.0 % | agrees |
| Runs of October 2026: one cell size, 32 and 64 cells a wave | see figure | see figure | +0.230 % (largest of 2 points) | for information |  |
| Runs of October 2026: default, in the coarse cells | 0 % | 300 % | +300 % (largest of 1 points) | for information |  |
| Runs of October 2026: option "physical", in the coarse cells | 0 % | 0.140 % | +0.140 % (largest of 1 points) | for information |  |
<!-- end of results -->

Limits: written on 28 October 2026 before the runs, for the option and for one cell size. For the default the test was written to confirm the fault, which had been found in the program text; it is held to the same limit here.

![Height of the wave along the channel](results/wave_along_the_channel.png)

With the default the wave has almost died in the coarse cells (2.5 % of the height it should have). It recovers a little where the fluid has passed through the fine cells, where the viscosity is right. With the option the wave loses 2 % on its way into the fine cells. The drop behind 9 m comes from the outlet of the channel; it is there with one cell size too.

## What to keep in mind
- **The faulty rule is still the default of the public version.** Every run of this solver with more than one cell size and without the setting has too much viscosity in its coarse cells. Runs with one cell size are not touched, nor are the other solvers of this folder.
- **The option does not cure everything.** The relaxation time has a lower bound (0.501). At Reynolds number 20,000 and 128 cells a chord the coarse cells reach it and keep 1.3 and 2.6 times the viscosity (default: 4 and 16 times).
- Only the viscosity of the fluid is corrected. The optional constant background viscosity and the extra damping of short waves still grow with the cell size.
- A longer run of a wing section with the option did not settle within its limits; the same run with the default did not either. So nothing is proved about long runs.
- The reading in the fine cells (1.8 % off) also holds what the wave lost in the coarse cells ahead of them; it checks the passage, not the fine cells alone.
- An independent reviewer read the fields of October 2026 with a program of their own and found 4.004 and 1.003.
- Until the same day the solver also reported the time of refined runs too small, by 2 for two cell sizes and 4 for three. That is corrected.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables but checked no number at its source.

## Repeat it
See [`setup/settings.md`](setup/settings.md).
