# NACA 66(mod)-312 in water: a section with much laminar flow

**In one sentence:** where our calculation settles, transition agrees with the panel program within 0.012 chord, but the lift is 6.5 to 8 % higher, and 30 % higher without laminar flow; at 0 and 2 degrees with N = 9 transition never settles.

## What is tested
This section keeps the flow laminar over two thirds of the chord near its design lift. That makes it hard: a small shift of transition changes the drag a lot, and the laminar flow comes close to separating. We test whether the solver's transition loop copes.

## The reference
JXfoil, the panel program of this project, and XFOIL for the case without laminar flow. This compares programs; it is no evidence about nature. See [the sources](reference/SOURCES.md).

## Our calculation
| | |
|---|---|
| Solver | hydrofoil solver without vapour, Spalart-Allmaras turbulence model, transition by the e^N rule |
| Stream | Re 3 million, open water; 0 degrees with N = 5 and 9, 2 and 4 degrees with N = 9 |
| Mesh | 448 x 128 cells, outer edge 30 chords away |
| Run | 7 to 12 passes of the loop, each flow settled below 2e-9 of the starting imbalance |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Transition position (two cases settle; one place was held by us) | see figure | see figure | -0.0115 chord (largest of 3 of 8 points) | 0.0200 chord | agrees |
| Drag, four cases, two of them settled | see figure | see figure | -4.76 % (largest of 2 of 4 points) | 2.00 % | **does not agree** |
| Lift, four cases, two of them settled | see figure | see figure | +7.99 % (largest of 2 of 4 points) | 1.00 % | **does not agree** |
| Lift without laminar flow, 0 degrees | 0.167 | 0.218 | +30.5 % | 1.00 % | **does not agree** |
| Drag without laminar flow, 0 degrees | 0.00924 | 0.00945 | +2.23 % | 2.00 % | **does not agree** |
| Not settled, last flow: lift, 0 degrees, N = 9 | 0.254 | 0.261 | +3.03 % | for information |  |
| Not settled, last flow: drag, 0 degrees, N = 9 | 0.00332 | 0.00331 | -0.0875 % | for information |  |
| Not settled, last flow: lift, 2 degrees, N = 9 | 0.411 | 0.473 | +15.1 % | for information |  |
| Not settled, last flow: drag, 2 degrees, N = 9 | 0.00344 | 0.00354 | +2.87 % | for information |  |
<!-- end of results -->

Limits: the common ones for verification ([list](../../README.md)). Before the runs 0.05 chord and 10 % of drag had been written; the cases above keep to them.

![Drag, lift and wall pressure](results/laminar.png)

## What to keep in mind
- **Two of the four cases are missing from the judged rows because their transition does not settle.** At 0 degrees with N = 9 it still crept backwards after twelve passes; the last step was 0.005 chord. At 2 degrees it jumps between two places, 0.675 and 0.690 above, 0.81 and 0.85 below. The ranges stand in [`results/not_settled.csv`](results/not_settled.csv). Their drag is still within 3 % of JXfoil's.
- **Held by us:** at 4 degrees the lower side would stay laminar almost to the trailing edge. The calculation cannot follow that: the first run went to a flow with the lower side separated (lift 0.80) and is void. We then held transition at 0.92 chord.
- **The lift is the open point.** It is 3 to 15 % higher than JXfoil's, and 30 % higher than XFOIL's without laminar flow. Twice the points along the section change nothing; the SST model gives 6 % less than Spalart-Allmaras. The stand-in water explains 1.6 %. The cusped rear of this section makes its lift sensitive to the thickness of the layer there. Against [a measured section of the same family](../naca66mod_9pc_wetted/README.md) our lift is 5 % too high, so the panel programs are probably too low and we too high.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables, traced all five of our flows to the raw files and worked out the percentages again. The corrections asked for were made the same day and have not been reviewed again.

## Repeat it
[`setup/run.sh`](setup/run.sh) holds the commands for the public solver. Run as written on 2 January 2027, from nothing, they repeat our values for N = 9 (the run with N = 5 is not in the file): at 4 degrees lift 0.63177 and drag 0.006548 (stored 0.63171 and 0.006554), turbulent from the nose the same to the last digit. At 0 and 2 degrees, where the place of transition never comes to rest, they end inside the stored band, or 0.5 % below its lower end in drag. That took 5.5 hours with 4 threads on a busy machine. Our own runs were made before the solver was published and started from other stored flows.
