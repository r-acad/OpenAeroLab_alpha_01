# A mixing layer alone, between two streams

**In one sentence:** once the layer between two streams has grown to some five times its first thickness, the box mixes it about as strongly as known from direct simulations and measurements if the start was weak, and a fifth too weakly if it was strong; before that it mixes half as strongly again with either start, and the limit written beforehand is therefore missed.

## What is tested
Where a flow leaves a wall, a thin layer forms between the stream and the slow fluid under it. How fast it grows decides how long the separated flow is. Here this layer is calculated by itself: no wall, no body, only the collision step and the eddy model of the turbulence box.

## The reference
Growth rate and shear stress of such layers from three direct simulations and two sets of measurements, which differ among themselves by up to a third. See [the sources](reference/SOURCES.md).

## Our calculation
| | |
|---|---|
| Solver | turbulence box without walls: 19 directions, large eddies resolved, WALE model for the small ones |
| Stream | two streams, 0.093 and -0.012 cells a step, as at a sharp edge; almost no viscosity |
| Cells | first thickness of the layer 8 cells: 448 x 144 x 320; 4 cells: half of that each way |
| Runs | five: disturbance at the start 10 % (strong) or 2 % (weak) of the speed difference, and one with the layer at rest on the grid; a minute each on one RTX 3080 |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Growth rate from 20 cells of thickness on, strong start, 8 cells: distance from the middle of the allowed range | see figure | see figure | +0.00889 (largest of 36 points) | 0.00400 | **does not agree** |
| Greatest shear stress, the same | see figure | see figure | +0.00799 (largest of 36 points) | 0.00275 | **does not agree** |
| Shear stress with the layer moving along the grid and at rest | see figure | see figure | 3.92 % (mean of 37 points) | 10.0 % | agrees |
| Grown layer (5.6 times its first thickness or more), weak start: growth rate | 0.0145 | 0.0146 | +0.690 % | for information |  |
| The same, greatest shear stress | 0.0114 | 0.0113 | -0.441 % | for information |  |
| Grown layer, strong start: growth rate | 0.0145 | 0.0118 | -18.6 % | for information |  |
| The same, greatest shear stress | 0.0114 | 0.00866 | -23.7 % | for information |  |
<!-- end of results -->

Limits: written on 30 December 2026 before these runs: growth 0.012 to 0.020 and stress 0.008 to 0.0135 from 20 cells of thickness on. The grown layer is compared with the middle of the three simulations (0.0145 and 0.01135); for that no limit was written, so it is information.

![Growth and shear stress of the layer](results/growth_and_stress.png)

## What to keep in mind
- **A young layer mixes too hard.** Between two and four times its first thickness the stress is 0.017 to 0.019, known is 0.010 to 0.0135. The same with both cell sizes and both starts. So behind a sharp edge the box needs cells so fine that the young layer is short. Real layers overshoot too when they start without eddies, but how much was not compared.
- With the strong start the layer falls below the known range at the end (growth 0.010, stress 0.008): it still remembers its start.
- With the first thickness of 4 cells the strong mixing lasts longer.
- The stresses of the reference were read off a figure by us.
- Whether the layer moves along the grid or stands still changes the stress by 4 % on average, by 12 % at one single time.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables and compared a sample of the reference values with their source. The corrections asked for were made the same day and have not been reviewed again.

## Repeat it
From the repository's folder, for each line of [`setup/runs.txt`](setup/runs.txt):

```
julia --project=solvers/pbcav_s1030/src/pbcav Validation/lattice_boltzmann/box_free_shear_layer/setup/free_layer.jl f8b d0=8 amp=0.02
```

It prints growth and stresses, and writes the profiles to `f8b.free`.
