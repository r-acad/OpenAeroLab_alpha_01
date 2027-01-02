# Turbulent channel, friction Reynolds number 5200, setting of the wall unchanged

**In one sentence:** with the wall's setting taken over unchanged from Reynolds number 2000, the turbulence box gives the mean speed of a channel at 5200 within 1 % with walls flat or at 27 and 45 degrees to the grid (2.6 % with cells half as large), but with walls at 14 degrees the run breaks down after a twentieth of its time.

## What is tested
The turbulence box takes the friction of a wall from a law and not from resolved flow. Its setting was chosen on the [channel at 2000](../box_channel_retau2000/README.md). Here the same setting meets a Reynolds number two and a half times as high. If the speed comes out right again, the setting is more than a fit to one case.

## The reference
Direct simulation by Lee and Moser (2015), in which every eddy is resolved. See [the sources](reference/SOURCES.md).

## Our calculation
| | |
|---|---|
| Solver | turbulence box: large eddies resolved, WALE model for the small ones, friction from a wall law read 3.5 cells above the wall |
| Stream | driven by a constant force; friction Reynolds number 5186 |
| Cells | 20 in half the channel's width, so the first cell's middle stands 130 wall units above the wall; one run with 40 |
| Setting | the same as at 2000, to the letter; only the viscosity differs |
| Runs | walls flat and at 14, 27 and 45 degrees to the grid; box 6.4 by 3.2 half-widths; 40 units of time (half-width over friction speed), the last 24 read; the run with 40 cells: flat walls, box 3.2 by 2, 30 units, the last 16 read; 4 to 9 minutes each on one RTX 3080 |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Mean speed over the channel, 20 cells, four angles | see figure | see figure | +0.606 % (largest of 3 of 4 points) | 5.00 % | agrees |
| Share of the planned time that each run lasted, 20 cells | see figure | see figure | -95.0 % (largest of 4 points) | 1.00 % | **does not agree** |
| Mean speed over the channel, 40 cells, flat walls | 24.1 | 24.7 | +2.58 % | 5.00 % | agrees |
| Friction of the walls over the driving force | see figure | see figure | +1.02 % (largest of 4 of 5 points) | 2.00 % | agrees |
| Difference between the two walls, in friction speeds | see figure | see figure | +0.944 (largest of 4 of 5 points) | 1.00 | agrees |
| Steadiness: last quarter of the reading time over the quarter before | see figure | see figure | +0.173 % (largest of 4 of 5 points) | 1.00 % | agrees |
| Speed profile from 0.1 of the half-width on, flat walls, 20 cells, in friction speeds | see figure | see figure | 0.244 (mean of 18 points) | for information |  |
| The same, largest distance over all runs | see figure | see figure | +1.12 (largest of 90 points) | for information |  |
<!-- end of results -->

Limits: written before the runs, the same as at 2000.

![Mean speed](results/profiles.png)

The run at 14 degrees broke down and has no line.

## What to keep in mind
- **The run with walls at 14 degrees broke down** after 2 of its 40 units of time. At 2000 the same walls gave no trouble. Two trials afterwards, which are not judged: a light damping of the shortest waves (`sigma=0.98`) only moved the breakdown to 4 units, and with the walls half a cell further the run broke down after 2 units again, so it is not the chance place of the wall in the cells. The cause was not found. Use this setting at high Reynolds numbers only with a look at whether the run lives.
- **Finer cells do not come closer:** +0.6 % with 20 cells, +2.6 % with 40, much as at 2000 (+0.3 and +2.1 %). Its speed is 0.3 friction speeds too high at a quarter of the half-width and 1.1 in the middle of the channel. Its box was also shorter and narrower, so the two runs are not quite alike and we cannot say which of the two causes it. Count on 3 %, not on 1 %.
- At 27 degrees the two walls differ by 0.94 friction speeds near the lower end of the range, just inside the limit of 1.
- The right mean speed hides small errors of opposite sign: the second cell at the wall is about 0.7 friction speeds too slow, the cells from 0.15 to 0.3 of the half-width are up to 0.7 too fast (20 cells).
- The first cells at the wall are not to be read: the friction is right there because it is imposed, the speed is not.
- The fluctuations were not compared here; see the channel at 2000.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables, compared a sample of the reference values with their source and worked out derived figures again.

## Repeat it
The program `channel.jl` of the public repository starts only when `LM_Channel_2000_mean_prof.dat`, from the address in the sources, lies in `solvers/turbulence_box/data/`. Its own printed comparison is with that file, so at this Reynolds number ignore it and read the mean speed and the profile it stores. Go to `solvers/turbulence_box` and give the program a name and a line of [`setup/runs.txt`](setup/runs.txt), for example on the card:

```
julia --project=../pbcav_s1030/src/pbcav channel.jl flat5200 geo=flat retau=5185.9 sample=3.5 mix=2 lx=6.4 ly=3.2 units=40 skip=16 device=cuda
```
