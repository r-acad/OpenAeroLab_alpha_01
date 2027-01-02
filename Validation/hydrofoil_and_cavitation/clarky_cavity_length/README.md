# Clark-Y 11.7 %: length of the vapour sheet

**In one sentence:** the computed steady vapour sheets are too short, 0.48 to 0.85 of the length in the tunnel, and at four of the eight conditions where the tunnel has a sheet our calculation finds no steady flow.

## What is tested
How long the vapour sheet grows when the pressure in the water falls. This is the hardest and most useful number of a cavitation model, because drag, noise and erosion follow from it.

## The reference
A water-tunnel benchmark of 2025 from the Silesian University of Technology: the largest length of the cavity, read from high-speed pictures, at 26 pairs of angle and cavitation number. Below 0.75 of the chord the authors call the cavity steady, above it breaks off as clouds. We compare with the eight steady points. See [the sources](reference/SOURCES.md).

## Our calculation
| | |
|---|---|
| Solver | hydrofoil solver: water and vapour as one mixture, steady, SST turbulence model, turbulent from the nose |
| Water | a stand-in liquid, 100 times as dense as its vapour (real water: about 50,000 times) |
| Stream | 4, 6, 8, 10 and 12 degrees, Re 460,000 to 650,000; the cavitation number is taken at the inlet, as in the tunnel |
| Mesh | 384 x 64 cells between two smooth walls 2.7 chords apart |
| Runs | the cavitation number was brought down in steps until no steady flow was found; every run drawn settled below 1e-8 of the starting imbalance |
| Length | the part of the chord above which some cell holds more than a tenth of vapour |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Length of the sheet, eight conditions with a steady sheet in the tunnel (ours is steady at four) | see figure | see figure | 0.178 (mean of 4 of 8 points) | 0.100 | **does not agree** |
| 8 degrees, cavitation number 1.97 | 0.320 chord | 0.272 chord | -0.0481 chord | for information |  |
| 6 degrees, cavitation number 1.48 | 0.500 chord | 0.347 chord | -0.153 chord | for information |  |
| 8 degrees, cavitation number 1.68 | 0.590 chord | 0.335 chord | -0.255 chord | for information |  |
| 10 degrees, cavitation number 2.22 | 0.490 chord | 0.234 chord | -0.256 chord | for information |  |
| Points of the tunnel's steady sheets that we could reach | 8.00 of 8 | 4.00 of 8 | -4.00 of 8 | for information |  |
<!-- end of results -->

Limits: the common ones of this folder ([list](../../README.md)). Before the runs we had asked for 0.6 to 1.1 of the measured length at five of the eight points. Two points meet that.

![Length of the sheet](results/length.png)

![Computed sheets at 8 degrees](results/flow.png)

## What to keep in mind
- **Like is not quite compared with like.** The tunnel gives the largest length over time, ours is a steady length. Runs in time at 10 and 12 degrees, whose cavities breathe, reach only 0.60 and 0.45 of the measured largest length; see [the breathing cavity](../clarky_breathing_cavity/README.md). So this is not the explanation.
- **Four of the eight points are missing because our calculation finds no steady flow there.** Their rows stand empty in [`results/comparison.csv`](results/comparison.csv). Our longest steady sheets at those angles are 0.17 to 0.38 of the chord; the tunnel has 0.64 to 0.73. So the mean difference in the table is the better half of the picture. The seven runs that did not settle stand, without values, in [`results/length.csv`](results/length.csv).
- At 8 degrees our lowest cavitation number is 1.695, compared with a measurement at 1.680.
- On a mesh refined where the sheet ends, at 8 degrees, the flow was not steady at all. The lengths here therefore hold for this mesh only.
- At 10 degrees we tried six other choices in the model, among them another turbulence model and less eddy viscosity inside the vapour. Four settled, with sheets of 0.22 to 0.25 chord where the tunnel has 0.49; two did not ([`results/variants.csv`](results/variants.csv)). None cured the shortness. The cause is open. The [wall pressure under the sheet](../clarky_cavity_pressure/README.md) shows the same fault.
- The flow was taken as turbulent from the nose, while the tunnel's model was smooth and at a low Reynolds number.
- On [another section and another tunnel](../naca66mod_9pc_sheet/README.md), a sheet of a fifth of the chord came out right. The model fails as the sheet grows.
- An earlier table of 27 to 29 November 2026 is superseded by this one.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables, compared every measured length with the paper's table 4 and traced all 39 of our numbers to the raw files. No correction was asked for.

## Repeat it
[`setup/run.sh`](setup/run.sh) holds the commands for the public solver; the coordinates lie beside it. Our runs were made before the solver was published. One step takes one to ten minutes on four processor cores.
