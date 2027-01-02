# Turbulent channel, friction Reynolds number 2000, walls at four angles

**In one sentence:** with one and the same setting of its wall, the turbulence box gives the mean speed of this channel within 0.5 % at four angles of the walls to the grid, and 2 % too high on cells of half the size; the setting was chosen on this very case.

## What is tested
A box of equal cubes cuts a wall at any angle. The wall's friction is not resolved but taken from the law of the wall, so the question is whether the speed above the wall comes out right, and whether it stays right when the same channel is turned against the grid.

## The reference
Direct simulation by Lee and Moser (2015), in which every eddy is resolved. See [the sources](reference/SOURCES.md).

## Our calculation
| | |
|---|---|
| Solver | turbulence box: large eddies resolved, WALE model for the small ones, friction from a wall law read 3.5 cells above the wall |
| Stream | driven by a constant force; friction Reynolds number 1991 |
| Cells | 20 in half the channel's width, so the first cell's middle stands 50 wall units above the wall; one run with 40 |
| Runs | eight, 30 to 40 units of time (half-width over friction speed), 0.35 to 0.85 million cells, a few minutes each on one RTX 3080 |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Mean speed over the channel, 20 cells, four angles | see figure | see figure | -0.514 % (largest of 7 points) | 5.00 % | agrees |
| Mean speed over the channel, 40 cells, flat walls | 21.8 | 22.2 | +2.08 % | 5.00 % | agrees |
| Friction of the walls over the driving force | see figure | see figure | +0.910 % (largest of 8 points) | 2.00 % | agrees |
| Difference between the two walls, in friction speeds | see figure | see figure | +0.938 (largest of 8 points) | 1.00 | agrees |
| Steadiness: last quarter of the reading time over the quarter before | see figure | see figure | -0.242 % (largest of 8 points) | 1.00 % | agrees |
| Speed profile from 0.1 of the half-width on, flat walls, 20 cells, in friction speeds | see figure | see figure | 0.179 (mean of 18 points) | for information |  |
| The same, largest distance over all angles and both cell sizes | see figure | see figure | +0.725 (largest of 163 points) | for information |  |
| First cell at the wall, all runs | see figure | see figure | -11.0 % (largest of 9 points) | for information |  |
<!-- end of results -->

Limits: written before the runs.

![Mean speed and fluctuations](results/profiles.png)

The flow itself, walls at four angles (speed along the channel):

![Flow at four angles](results/flow_four_angles.png)

## What to keep in mind
- **The wall's setting was fitted here.** The reading height and the extra mixing at the wall were chosen in many trial runs of this same channel. The case shows that one setting serves every angle. It does not prove the level of the speed independently. The channels at friction Reynolds numbers [1000](../box_channel_retau1000/README.md) and [5200](../box_channel_retau5200/README.md), run later with nothing changed, are the independent test: the mean speed is right within 1 % there on the finer cells and 2.6 % too high at 5200 with 40 cells, but at 5200 the run with walls at 14 degrees broke down.
- **Finer cells do not come closer:** +0.3 % with 20 cells, +2.1 % with 40. The finer run also had a shorter and narrower box, so the two are not quite alike.
- The two walls of a channel at 14 or 27 degrees give speeds 0.8 to 0.9 friction speeds apart, close to the limit of 1. The difference sits in the first five cells.
- The first two or three cells at the wall are too slow, by up to 11 % in the first. Read nothing off them.
- The fluctuations along the stream are up to a tenth too strong between 0.1 and 0.2 of the half-width and about a tenth too weak from 0.3 to 0.6. The sharp peak at the wall lies inside the first cell and is not resolved.
- Earlier versions of the wall gave errors up to 40 % or passed by errors that cancelled; some of those runs are still in the public study folder `studies/lbm_box_20261228`. Only the eight runs listed in `setup/runs.txt` count.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables, compared a sample of the reference values with their source and worked out derived figures again. The corrections asked for were made the same day and have not been reviewed again.

## Repeat it
Get `LM_Channel_2000_mean_prof.dat` at the address in the sources, put it into `solvers/turbulence_box/data/`, go to that folder, and give the program a name and a line of [`setup/runs.txt`](setup/runs.txt):

```
julia --project=../pbcav_s1030/src/pbcav channel.jl flat20 geo=flat sample=3.5 mix=2 lx=6.4 ly=3.2 units=40 skip=16 device=cuda
```
