# Clark-Y 11.7 % in water, without vapour: wall pressure

**In one sentence:** the computed pressure on the upper side follows the eleven measured taps with a mean distance of 0.053 at 4 degrees and 0.064 at 6 degrees, both just outside the limit of 0.05; near the trailing edge the computed pressure recovers too much.

## What is tested
The flow before any vapour appears. If the pressure on the upper side is wrong there, every later statement about cavities on this section is wrong too.

## The reference
A water-tunnel benchmark of 2025 from the Silesian University of Technology, with pressure taps on the upper side. We use the rows at a cavitation number of 2.2, where the section carries no vapour at 4 and 6 degrees. See [the sources](reference/SOURCES.md).

## Our calculation
| | |
|---|---|
| Solver | hydrofoil solver, steady, SST turbulence model, turbulent from the nose |
| Stream | Re 460,000; 4 and 6 degrees at a high cavitation number (8.0), which makes vapour impossible; 4 degrees also at the tunnel's own number (2.21 at the inlet) |
| Mesh | 384 x 64 cells, smooth walls without friction 2.7 chords apart, inlet 3.2 chords ahead |
| Runs | all settled to 2e-9 of the starting imbalance |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Pressure coefficient at 4 degrees, upper side | see figure | see figure | 0.0530 (mean of 11 points) | 0.0500 | **does not agree** |
| Pressure coefficient at 6 degrees, upper side | see figure | see figure | 0.0640 (mean of 11 points) | 0.0500 | **does not agree** |
| Pressure coefficient at 4 degrees at the tunnel's own cavitation number (2.2) | see figure | see figure | 0.0492 (mean of 11 points) | for information |  |
| 4 degrees, worst tap (the first, at 0.04 of the chord) | see figure | see figure | -0.122 (largest of 11 points) | for information |  |
| 6 degrees, worst tap (the last, at 0.85 of the chord) | see figure | see figure | +0.139 (largest of 11 points) | for information |  |
| Pressure coefficient at 4 degrees in less compressible water | see figure | see figure | 0.0507 (mean of 11 points) | for information |  |
| Pressure coefficient at 6 degrees in less compressible water | see figure | see figure | 0.0526 (mean of 11 points) | for information |  |
| 4 degrees, if the angle were measured from the flat bottom | see figure | see figure | 0.183 (mean of 11 points) | for information |  |
| 6 degrees, if the angle were measured from the flat bottom | see figure | see figure | 0.186 (mean of 11 points) | for information |  |
<!-- end of results -->

Limits: the common ones of this folder ([list](../../README.md)). A wider limit was written before the runs (root mean square distance at most 0.15); ours is 0.065 and 0.075, so that one is met.

![Wall pressure](results/pressure.png)

## What to keep in mind
- **4 degrees lies at the limit.** With the tunnel's own cavitation number the mean distance is 0.049, just inside. Both angles are judged with the high number, so that the same choice is made for both.
- **The angle was settled with the help of these data.** The paper does not say from which line it is measured. From the chord line our pressures fit; from the flat bottom, which is inclined by 2.1 degrees, they are off by 0.18. So the test shows that one reading fits well, not that the angle was known.
- At the tap at 0.20 of the chord the tunnel shows a bump (1.30 and 1.53 in suction) that our smooth curve does not have. It is present at both angles, so it may belong to the tap or the model.
- Over the last third of the chord our pressure is higher than measured, by up to 0.14. The same happens on our other hydrofoil sections.
- The boundary layer was not tripped in the tunnel, and at this low Reynolds number part of it was surely laminar. Ours is turbulent from the nose.
- The water of the calculation is a stand-in that can be compressed a little. This deepens the suction at the peak by about 3 %. With less compressible water (the stream at 0.05 of its speed of sound instead of 0.2) the mean distance falls from 0.053 to 0.051 at 4 degrees and from 0.064 to 0.053 at 6 ([table](results/less_compressible.csv)).
- The chamber is only one chord wide. Its side walls are not in the calculation.
- No mesh check along the wall or normal to it. Smoothing the coordinates, which have a small kink near 0.055 of the chord, changes the mean distance by less than 0.001.
- The paper gives no lift or drag. Ours are in [`results/loads.csv`](results/loads.csv). Runs at 8, 10 and 12 degrees exist, but the tunnel's flow has vapour there.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables, compared every measured value with the paper's tables 1 and 3, worked out the distances again with a program of their own and traced a sample of our numbers to the raw files. The corrections asked for were made the same day and have not been reviewed again.

## Repeat it
[`setup/run.sh`](setup/run.sh) computes the flows from nothing with the public solver; the coordinates lie beside it. Run as written on 1 January 2027, from nothing, in 33 minutes with 4 threads on a busy machine, it gave at 6 degrees the stored lift 1.01604 and drag 0.017312 to the last digit, and at 4 degrees lift 0.8058 and drag 0.01504, the stored values too. At the tunnel's own cavitation number the stored run has 0.7978 and 0.01490. Our runs were made before the solver was published and started from older settled flows.

**Keep the key `kwlag=2`.** It holds the turbulence back in each step until the flow is near its answer, and does not change the answer. Without it none of our six tries from nothing settled on the 9 % NACA 66(MOD).
