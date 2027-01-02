# NACA 66(mod)-312 in a narrow water tunnel, without vapour

**In one sentence:** at 6 degrees our lift is 21 % higher than in the tunnel, the drag 44 % lower, and the suction too strong along the whole upper side; a second solver of ours gives the same. At 3 and 4 degrees that solver's lift agrees with the tunnel, its drag does not: it is 25 and 35 % low.

## What is tested
The flow before any vapour appears, in a tunnel whose walls stand only 1.28 chords apart. The section is the best known one for vapour sheets, so its flow without vapour must be right first.

## The reference
Tests in the cavitation tunnel of the French Naval Academy: lift and drag from a balance, pressure from ten transducers on the upper side. See [the sources](reference/SOURCES.md).

## Our calculation
| | |
|---|---|
| Solver | hydrofoil solver, steady, SST turbulence model, turbulent from the nose; at 6 degrees |
| Stream | Re 0.8 million; cavitation number 8, which makes vapour impossible |
| Mesh | 384 x 64 cells between two smooth walls 1.28 chords apart, inlet 1.33 chords ahead |
| Run | settled to 6e-10 of the starting imbalance |
| Beside it | an older solver of this project, marched in time, on 384 x 96 cells, at 3, 4, 6 and 8 degrees |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Lift, 6 degrees | 0.791 | 0.957 | +21.0 % | 5.00 % | **does not agree** |
| Drag, 6 degrees | 0.0320 | 0.0178 | -44.4 % | 10.0 % | **does not agree** |
| Pressure coefficient, 6 degrees, upper side | see figure | see figure | 0.153 (mean of 10 points) | 0.0500 | **does not agree** |
| Pressure coefficient, worst place (0.05 of the chord) | see figure | see figure | -0.327 (largest of 10 points) | for information |  |
| Lift in less compressible water, 6 degrees | 0.791 | 0.927 | +17.2 % | for information |  |
| Drag in less compressible water, 6 degrees | 0.0320 | 0.0171 | -46.7 % | for information |  |
| Older solver: pressure coefficient, 6 degrees | see figure | see figure | 0.152 (mean of 10 points) | for information |  |
| Older solver: lift, 6 degrees | 0.791 | 0.951 | +20.2 % | for information |  |
| Older solver: drag, 6 degrees | 0.0320 | 0.0200 | -37.5 % | for information |  |
| Older solver: lift, 8 degrees | 0.950 | 1.15 | +21.2 % | for information |  |
| Older solver: drag, 8 degrees | 0.0380 | 0.0270 | -28.9 % | for information |  |
| Older solver: lift, 4 degrees | 0.720 | 0.723 | +0.458 % | for information |  |
| Older solver: drag, 4 degrees | 0.0250 | 0.0162 | -35.3 % | for information |  |
| Older solver: lift, 3 degrees | 0.627 | 0.604 | -3.70 % | for information |  |
| Older solver: drag, 3 degrees | 0.0200 | 0.0151 | -24.6 % | for information |  |
<!-- end of results -->

Limits: the common ones of this folder ([list](../../README.md)). Wider ones had been written before the runs (lift 0.74 to 0.84, pressure within 0.15); they were missed as well.

![Pressure and loads](results/pressure.png)

## What to keep in mind
- **Two solvers, written separately, give the same lift** at 6 degrees (0.957 and 0.951). A slip in one program is therefore unlikely. What both leave out is more likely the cause, but nothing has been proven:
  - In the tunnel the lift hardly rises between 4 and 6 degrees (0.72, 0.74, 0.79). The authors put this down to a bubble of separated laminar flow at the nose. Our flow is turbulent from the nose.
  - The model fills the tunnel from wall to wall, with small gaps. The layers on the side walls and the flow through the gaps are not in a calculation in two dimensions.
- The effective angle of the pressure tests may have been 6.3 to 6.5 degrees. At that angle our suction would be even further off.
- At 4 degrees the older solver's lift is right within 0.5 %, at 3 degrees within 4 %. Its drag is 25 to 38 % too low at every angle, and at 3 and 4 degrees it was still falling when the run ended.
- The stand-in water of the calculation can be compressed a little: the stream runs at 0.25 of its speed of sound. At 0.05 the lift falls by 3 % and the drag by 4 % ([table](results/less_compressible.csv)). This closes little of either gap.
- **The cause of the missing drag is not known here.** On [the 9 % section](../naca66mod_9pc_wetted/README.md), whose nose carried grains, the roughness that our solvers leave out is enough for between half and all of the gap up to 4 degrees. The model of this test was polished steel, so that reason cannot be carried over. With a smooth nose the 9 % section too has more drag in its water tunnel than a near twin in a wind tunnel, and nobody knows why. The layers on the side walls, here 1.28 chords apart, are one candidate; they would not explain why the lift of this section is right at 3 and 4 degrees.
- The older solver's raw files no longer exist; its values come from our dated readings of 13 and 17 September 2026. Earlier claims for this section, of July and August 2026, used another outline or cavitation number and are void.
- No mesh check. The same section with vapour: [here](../naca66mod312_sheet/README.md).
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables, compared the tunnel's loads with the paper's table 2 and its pressures with figure 5 by eye, and traced a sample of our numbers to the raw files. The corrections asked for were made the same day and have not been reviewed again.

## Repeat it
[`setup/run.sh`](setup/run.sh) computes the flow from nothing with the public solver; the coordinates lie beside it. Run as written on 1 January 2027, from nothing, it gave the stored lift 0.95699 and drag 0.017789 to the last digit, in 34 minutes with 4 threads on a busy machine. Our run was made before the solver was published and started from the flow of another section.

**Keep the key `kwlag=2`.** It holds the turbulence back in each step until the flow is near its answer, and does not change the answer. Without it none of our six tries from nothing settled on the 9 % section.
