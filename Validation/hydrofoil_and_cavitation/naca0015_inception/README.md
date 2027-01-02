# NACA 0015: when does vapour first appear?

**In one sentence:** the computed cavitation number at which vapour first appears lies between the tunnel's two values at 4 degrees; at 6 and 8 degrees it is 10 and 12 % above the value at the same speed, and 17 and 14 % above the one at the higher speed.

## What is tested
Vapour can form where the pressure falls to the vapour pressure. A flow calculation without vapour therefore predicts when cavitation begins: when the cavitation number equals minus the lowest pressure coefficient on the surface. This checks the height of the suction peak near the nose.

## The reference
Tests of 2008 in the Medium Cavitation Tunnel of the Hamburg Ship Model Basin, at 6 and 9 metres a second. The pressure was lowered until the first vapour was seen. See [the sources](reference/SOURCES.md).

## Our calculation
| | |
|---|---|
| Solver | hydrofoil solver, steady, SST turbulence model, turbulent from the nose; no vapour in this calculation |
| Stream | Re 1.2 million (the tunnel's 6 m/s); the cavitation number is taken at the tunnel's inlet, 3 chords ahead |
| Mesh | 384 x 64 cells between two smooth walls 2.85 chords apart |
| Runs | one for each angle, all settled to 2e-9 of the starting imbalance |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Inception number at 4 degrees (written before: 1.30 to 1.90) | 1.52 | 1.37 | -0.147 | 0.220 | agrees |
| Inception number at 6 degrees (written before: 1.80 to 2.40) | 1.91 | 2.10 | +0.195 | 0.490 | agrees |
| Inception number at 8 degrees (written before: 2.69 to 3.50) | 2.73 | 3.06 | +0.326 | 0.770 | agrees |
| The same three, by the common limit for a pressure coefficient | see figure | see figure | 0.222 (mean of 3 of 4 points) | 0.0500 | **does not agree** |
| All angles of the tunnel at 6 m/s, in per cent | see figure | see figure | 10.6 % (mean of 3 of 4 points) | for information |  |
| All angles of the tunnel at 9 m/s (Re 1.8 million) | see figure | see figure | 13.8 % (mean of 3 of 6 points) | for information |  |
| Potential flow without walls, the same angles | see figure | see figure | 2.61 % (mean of 3 of 6 points) | for information |  |
<!-- end of results -->

Limits: the first three were written before the runs, but they are wide and not symmetric: they allowed 0.38 to 0.77 above the measured value and 0.04 to 0.22 below it. The table shows the side on which our value fell. Those for 4 and 8 degrees were written when the result at 6 degrees was already known to be high. Meeting them is no proof of accuracy. So the fourth row judges the same three values by the common limit of this folder ([list](../../README.md)) for a pressure coefficient, which is what the inception number is, with the sign changed. That limit is strict for a suction peak, and it is missed at every angle.

![Inception number and wall pressure](results/inception.png)

## What to keep in mind
- Our values follow potential flow closely: 1 to 5 % below it. So the calculation finds the suction peak of an ideal flow. The report calls the tunnel's agreement with that theory good up to 6 degrees; at 4 degrees and 6 m/s vapour even started earlier (1.52 against 1.39).
- From 6 to 10 degrees the tunnel's vapour starts later than the theory says. The report suspects the tunnel walls. Our calculation has these walls, and at 8 degrees they explain, together with the boundary layer, only 0.14 of the 0.47 between theory and tunnel. The rest is open.
- The tunnel's own two speeds differ by 20 % at 4 degrees, 6 % at 6 degrees and 2 % at 8 degrees. The onset was judged by eye.
- No mesh check was made for this section. The first cell at the wall is coarse (a wall distance of 2 to 5 in wall units).
- The report gives no lift, drag or wall pressure, so those cannot be compared. Ours are in [`results/inception.csv`](results/inception.csv). The report's vapour sheet at 6 degrees was not computed.
- **Angles missing:** we computed 4, 6 and 8 degrees only. The tunnel also has 10 degrees (inception at 3.76, or 3.57 at 9 m/s), and at 9 m/s 0 and 2 degrees. Nobody has run them yet.
- The stand-in water of the calculation can be compressed a little (Mach 0.25). This deepens the suction by about 3 %, so a part of our excess at 6 and 8 degrees comes from there.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables, compared every measured value with the report's table and traced our three numbers to the raw files. The corrections asked for were made the same day and have not been reviewed again. Another reviewer had recomputed the numbers on 11 December 2026 and pointed out when the limits were written.

## Repeat it
[`setup/run.sh`](setup/run.sh) computes the flows from nothing with the public solver; the coordinates lie beside it. Run as written on 1 January 2027, from nothing, it gave the stored lift and drag at 4, 6 and 8 degrees to the last digit, in 60 minutes with 4 threads on a busy machine. Our runs were made before the solver was published and started from the flow of another section.

**Keep the key `kwlag=2`.** It holds the turbulence back in each step until the flow is near its answer, and does not change the answer. Without it none of our six tries from nothing settled on the 9 % NACA 66(MOD).
