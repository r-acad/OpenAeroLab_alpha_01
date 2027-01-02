# 30P-30N: slat, main element and flap, Re 5 million

**In one sentence:** the low-speed solver gives the lift of this three-part section within 2 % of one wind-tunnel test and within 6 % of another in the same tunnel, up to the largest lift; but its drag is 14 % too low at 0 degrees and a quarter too high on average from 4 to 16 degrees, its moment is up to 0.023 off where 0.01 is allowed, and its pressures near the largest lift lie 0.05 to 0.15 beside the measured ones, more than our common limit.

## What is tested
A wing section with a slat in front and a flap behind, both turned out 30 degrees. Air passes through two narrow slots, and the wake of each part runs over the next one. This is the most used public test of calculations for landing flaps.

## The reference
Klausmeyer and Lin, NASA TM-112858 (1997): lift, drag, moment and pressures from Langley's low-turbulence pressure tunnel. The lift of a second test in the same tunnel is taken from a later paper. The two tests differ by 0.1 to 0.2 in lift, which shows how well such a section can be measured at all. Pages and reading errors are in [the sources](reference/SOURCES.md).

## Our calculation
| | |
|---|---|
| Solver | low-speed solver, steady march, SST turbulence model, turbulent from the nose of each part; the app's settings, no correction for the stall |
| Stream | Re 5.0 million for the chord with slat and flap folded in, incompressible |
| Mesh | made automatically: 56 rows of cells round each part, first row 0.000002 of the chord high, 151,811 cells |
| Runs | eight angles in rising order, each continued from the one before; all settled, 275 to 440 steps, 4 to 10 minutes each on one RTX 3080 |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Lift at 8 degrees, first test | 3.10 | 3.07 | -1.03 % | 5.00 % | agrees |
| Lift at 16 degrees, first test | 3.90 | 3.92 | +0.483 % | 5.00 % | agrees |
| Largest lift, first test | 4.17 | 4.09 | -1.85 % | 7.00 % | agrees |
| Largest lift, second test | 4.34 | 4.09 | -5.70 % | 7.00 % | agrees |
| Angle of largest lift, first test | 21.3 degrees | 21.0 degrees | -0.300 degrees | for information |  |
| Lift, all angles, first test | see figure | see figure | 0.668 % (mean of 4 of 8 points) | for information |  |
| Lift, all angles, second test | see figure | see figure | 4.54 % (mean of 7 of 8 points) | for information |  |
| Drag at 0 degrees, first test | 0.0337 | 0.0290 | -13.9 % | 10.0 % | **does not agree** |
| Drag at the same lift, lift 2.6 to 3.9, first test | see figure | see figure | 24.1 % (mean of 5 points) | 10.0 % | **does not agree** |
| The same, worst point | see figure | see figure | +33.4 % (largest of 5 points) | for information |  |
| Moment about the quarter chord, 0 to 23 degrees, worst angle, first test | see figure | see figure | -0.0226 (largest of 7 points) | 0.0100 | **does not agree** |
| The same, mean | see figure | see figure | 0.00884 (mean of 7 points) | for information |  |
| Pressure coefficient near 21 degrees, slat, upper side (reading error 0.05) | see figure | see figure | 0.0988 (mean of 9 points) | 0.0500 | **does not agree** |
| Pressure coefficient near 21 degrees, slat, lower side as far as its lip (reading error 0.05) | see figure | see figure | 0.104 (mean of 3 points) | 0.0500 | **does not agree** |
| Pressure coefficient near 21 degrees, main element, upper side | see figure | see figure | 0.145 (mean of 28 points) | 0.0500 | **does not agree** |
| Pressure coefficient near 21 degrees, main element, lower side | see figure | see figure | 0.0757 (mean of 9 points) | 0.0500 | **does not agree** |
| Pressure coefficient near 21 degrees, flap, upper side | see figure | see figure | 0.107 (mean of 23 points) | 0.0500 | **does not agree** |
| Pressure coefficient near 21 degrees, flap, lower side | see figure | see figure | 0.0524 (mean of 12 points) | 0.0500 | **does not agree** |
| Mesh check at 21 degrees: lift on 273,440 cells against 151,811 | 4.09 | 4.11 | +0.322 % | for information |  |
<!-- end of results -->

Limits: those for the lift were written down before the first mesh was made (5 % at 8 and 16 degrees against the nearer test, 7 % for the largest lift). For drag, moment and pressures no limit was written, so the common limits of this folder apply ([list](../../README.md)).

![Lift, and where the flow leaves the flap](results/lift.png)

![Drag and moment](results/drag_moment.png)

![Pressures near 21 degrees](results/pressure.png)

![Air speed at 6 and 18 degrees](results/flow.png)

## What to keep in mind
- **The drag is far worse than the lift.** From 4 to 16 degrees ours is 6 to 33 % too high. The tunnel's own drag jumps: it rises by almost a third from 4 to 8 degrees, where its flap separates, and falls again; ours grows evenly. The report puts the tunnel's uncertainty at 0.001, about 3 %, so that does not explain it. The eleven calculations by others in figure 2(b) have still more drag: at least 0.044 at 8 degrees and 0.059 at 16, ours 0.038 and 0.053. Above 16 degrees the tunnel's drag was not measured.
- **The moment** lies within 0.006 up to 10 degrees. At 15 and 18 degrees ours turns the nose down by 0.02 more than the tunnel's.
- **The close agreement in lift may be luck.** Figure 2 of the same report shows the lift of other programs as well. Of the eleven that solve the same kind of equations as ours (figure 2(b)), ours lies below ten at 8 degrees and below all at 16 and 21. Of the six simpler ones (figure 2(a)), one lies below ours at 16 degrees (3.69) and another at 21 (4.02). CFL3D with nearly the same turbulence model gives up to 11 % more lift than we do below 15 degrees ([that comparison](../30p30n_second_program/README.md)). Two errors may cancel here.
- **The pressures miss the common limit on all six walls.** It is 0.05, which is 1 to 3 % of the local suction on the upper sides, and for the slat no larger than the reading error. Most of our distance lies on the front of the main element and of the flap, where the tunnel has more suction. Part of that belongs to the tunnel: its angle is 0.3 degrees higher and its stream has Mach 0.2. At the end of the flap ours has more suction than the tunnel.
- In the tunnel the flow over the flap separates near 8 degrees and lies on again near 12. Ours separates at 0.73 to 0.81 of the flap's chord from 0 to 10 degrees and lies on from 15 degrees.
- The table compares four of our eight angles with the first test and seven with the second. We draw no line between two measured points more than 5 degrees apart; that leaves out 10, 18 and 21 degrees for the first test. Neither test reaches 25 degrees.
- The tunnel had free transition; ours is turbulent from the noses.
- The outline was changed a little so that it can be meshed: two lips of the slat rounded with radius 0.0005 and 0.001 of the chord, the inner corner of the hollow with 0.008, the two sharp trailing edges opened to 0.0006. No wall point lies more than 0.0033 of the chord from the published outline.
- Mesh check at two angles only; on 273,440 cells the lift is 0.3 % higher at 6 and at 21 degrees.
- An independent reviewer read both tests again and recomputed the lift comparison. The drag and the moment were added after the review named below.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables, compared a sample of the reference values with their source, traced a sample of our numbers to the raw files and worked out derived figures again. The corrections asked for were made the same day and have not been reviewed again.

## Repeat it
From the repository's folder, on a computer with an NVIDIA card:

```
julia --startup-file=no --threads=4 --project=solvers/pbcav_s1030/src/pbcav Validation/controls_and_flaps/30p30n_lift/setup/run_elements.jl controls_and_flaps/30p30n_lift my_results cuda
```

The outline is [`setup/outlines.csv`](setup/outlines.csv), the settings are [`setup/run.toml`](setup/run.toml). This script was written for this folder after the runs shown here; its mesh has 151,498 cells, 0.2 % fewer than the original one.
