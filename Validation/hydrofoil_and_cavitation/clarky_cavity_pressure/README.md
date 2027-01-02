# Clark-Y 11.7 %: wall pressure under a vapour sheet

**In one sentence:** the wall pressure under the computed vapour sheet does not agree with the tunnel: at 10 degrees the sheet ends too early and the mean distance is 0.20, at 8 degrees it ends too late and the mean distance is 0.09.

## What is tested
Under a vapour sheet the wall pressure is flat, at the vapour pressure, and rises where the sheet ends. The taps therefore show where the sheet ends and how sharply, without any judgement of pictures.

## The reference
The water-tunnel benchmark of 2025 from the Silesian University of Technology, with eleven pressure taps on the upper side, at a cavitation number of 2.2. See [the sources](reference/SOURCES.md).

## Our calculation
| | |
|---|---|
| Solver | hydrofoil solver: water and vapour as one mixture, steady, SST turbulence model, turbulent from the nose |
| Water | a stand-in liquid, 100 times as dense as its vapour |
| Stream | 8 degrees at Re 510,000 and 10 degrees at Re 470,000; cavitation number 2.21 and 2.24 at the inlet |
| Mesh | 384 x 64 cells between two smooth walls 2.7 chords apart |
| Runs | settled below 1e-8 of the starting imbalance |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Pressure coefficient at 8 degrees, upper side | see figure | see figure | 0.0908 (mean of 11 points) | 0.0500 | **does not agree** |
| Pressure coefficient at 10 degrees, upper side | see figure | see figure | 0.201 (mean of 11 points) | 0.0500 | **does not agree** |
| 8 degrees, worst tap (at 0.12 of the chord) | see figure | see figure | -0.412 (largest of 11 points) | for information |  |
| 10 degrees, worst tap (at 0.28 of the chord) | see figure | see figure | +0.743 (largest of 11 points) | for information |  |
<!-- end of results -->

Limits: the common ones of this folder ([list](../../README.md)). A wider limit was written before the runs (root mean square distance below 0.2): met at 8 degrees (0.14), missed at 10 degrees (0.27).

![Wall pressure](results/pressure.png)

![Computed sheet at 10 degrees](results/flow.png)

## What to keep in mind
- **10 degrees.** In the tunnel the flat part reaches beyond the tap at 0.28 of the chord. Ours ends at 0.23. At that tap the pressure is wrong by 0.74, and behind it, up to the trailing edge, ours stays 0.08 to 0.35 too high.
- **8 degrees.** In the tunnel only the first tap comes near the vapour pressure, and the pressure rises from there on. Ours holds the vapour pressure up to about 0.15 of the chord. So at this condition our sheet is the longer one, and its pressure is wrong in the other direction (-0.41 at the second tap).
- Without vapour the same section is off by 0.053 and 0.064 at 4 and 6 degrees; see [that case](../clarky_wetted_pressure/README.md). The larger errors here come with the vapour.
- At lower cavitation numbers our sheets are too short at every angle; see [the length of the sheet](../clarky_cavity_length/README.md).
- The measured values are means over time; the cavity in the tunnel may have moved. Ours is steady.
- The flow was taken as turbulent from the nose, while the tunnel's model was smooth and at a low Reynolds number.
- At 12 degrees no steady flow of ours exists at this cavitation number, so that row of the paper is not compared. No mesh check.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables, compared every measured value with the paper's tables 1 and 3, worked out the distances again with a program of their own and traced a sample of our numbers to the raw files. No correction was asked for.

## Repeat it
[`setup/run.sh`](setup/run.sh) holds the commands for the public solver; the coordinates lie beside it. Our runs were made before the solver was published.
