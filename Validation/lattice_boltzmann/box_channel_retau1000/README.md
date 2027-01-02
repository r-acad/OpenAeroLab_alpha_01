# Turbulent channel, friction Reynolds number 1000, setting of the wall unchanged

**In one sentence:** with the wall's setting taken over unchanged from Reynolds number 2000, the turbulence box gives the mean speed of a channel at 1000 within 1 %, with flat walls and with walls at 14 degrees to the grid.

## What is tested
The turbulence box takes the friction of a wall from a law and not from resolved flow. Its setting was chosen on the [channel at 2000](../box_channel_retau2000/README.md). Here the same setting meets a Reynolds number half as high. If the speed comes out right again, the setting is more than a fit to one case.

## The reference
Direct simulation by Lee and Moser (2015), in which every eddy is resolved. See [the sources](reference/SOURCES.md).

## Our calculation
| | |
|---|---|
| Solver | turbulence box: large eddies resolved, WALE model for the small ones, friction from a wall law read 3.5 cells above the wall |
| Stream | driven by a constant force; friction Reynolds number 1000 |
| Cells | 20 in half the channel's width, so the first cell's middle stands 25 wall units above the wall |
| Setting | the same as at 2000, to the letter; only the viscosity differs |
| Runs | walls flat and at 14 degrees to the grid; box 6.4 by 3.2 half-widths; 40 units of time (half-width over friction speed), the last 24 read; 4 to 8 minutes each on one RTX 3080 |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Mean speed over the channel, 20 cells, two angles | see figure | see figure | +0.790 % (largest of 2 points) | 5.00 % | agrees |
| Share of the planned time that each run lasted, 20 cells | see figure | see figure | 0 % (largest of 2 points) | 1.00 % | agrees |
| Friction of the walls over the driving force | see figure | see figure | +0.910 % (largest of 2 points) | 2.00 % | agrees |
| Difference between the two walls, in friction speeds | see figure | see figure | +0.603 (largest of 2 points) | 1.00 | agrees |
| Steadiness: last quarter of the reading time over the quarter before | see figure | see figure | +0.0540 % (largest of 2 points) | 1.00 % | agrees |
| Speed profile from 0.1 of the half-width on, flat walls, 20 cells, in friction speeds | see figure | see figure | 0.220 (mean of 18 points) | for information |  |
| The same, largest distance over all runs | see figure | see figure | +0.668 (largest of 36 points) | for information |  |
<!-- end of results -->

Limits: written before the runs, the same as at 2000.

![Mean speed](results/profiles.png)

## What to keep in mind
- The right mean speed hides small errors of opposite sign: the second cell at the wall is about 0.8 friction speeds too slow, the cells from 0.15 to 0.3 of the half-width are up to 0.6 too fast. The same is seen at 2000 and 5200.
- At 14 degrees the two walls differ by 0.6 friction speeds near the lower end of the range (limit 1).
- Angles of 27 and 45 degrees and other cells were not run at this Reynolds number.
- The first cells at the wall are not to be read: the friction is right there because it is imposed, the speed is not.
- The fluctuations were not compared here; see the channel at 2000.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables, compared a sample of the reference values with their source and worked out derived figures again.

## Repeat it
The program `channel.jl` of the public repository starts only when `LM_Channel_2000_mean_prof.dat`, from the address in the sources, lies in `solvers/turbulence_box/data/`. Its own printed comparison is with that file, so at this Reynolds number ignore it and read the mean speed and the profile it stores. Go to `solvers/turbulence_box` and give the program a name and a line of [`setup/runs.txt`](setup/runs.txt), for example on the card:

```
julia --project=../pbcav_s1030/src/pbcav channel.jl flat1000 geo=flat retau=1000.5 sample=3.5 mix=2 lx=6.4 ly=3.2 units=40 skip=16 device=cuda
```
