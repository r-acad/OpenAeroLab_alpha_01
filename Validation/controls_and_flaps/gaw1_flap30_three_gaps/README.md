# GA(W)-1 with a slotted flap at 35 degrees, three widths of the slot

**In one sentence:** up to the largest lift the solver gives the lift within 5 % at all three widths of the slot, and at 10.4 degrees, the tunnel's largest lift, it puts the widths in the right order; but with the middle slot its flow leaves the flap at two thirds of the flap's chord where the tunnel's stays on.

## What is tested
The width of the slot between wing and flap decides whether the flow stays on the flap. The test asks whether the solver sees that effect: 2, 3 and 5 % of the chord, flap of 30 % of the chord at 35 degrees.

## The reference
Wentz and Ostowari, NASA CR-3687 (1983), the tunnel at Wichita: lift from figure 7(a), speeds near the wall from figure 22(a), the state of the flow from pressures and velocity pictures. See [the sources](reference/SOURCES.md).

## Our calculation
| | |
|---|---|
| Solver | low-speed solver, steady march, SST turbulence model, turbulent from the nose of each part, no correction for the stall |
| Stream | Re 2.2 million for the chord with the flap folded in, incompressible |
| Mesh | layers of cells along the walls and four-sided cells outside, 86,486 to 87,911 cells |
| Runs | three to five angles for each slot; all settled, 207 to 409 steps, 2 to 4 minutes each on one RTX 3080 |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Gap 2 %: lift at 0.1 degrees | 2.78 | 2.84 | +1.96 % | 5.00 % | agrees |
| Gap 2 %: lift at 5.3 degrees | 3.32 | 3.47 | +4.49 % | 5.00 % | agrees |
| Gap 3 %: lift at 0.1 degrees | 2.77 | 2.71 | -2.48 % | 5.00 % | agrees |
| Gap 3 %: lift at 5.3 degrees | 3.31 | 3.36 | +1.33 % | 5.00 % | agrees |
| Gap 5 %: lift at 0.1 degrees | 2.41 | 2.43 | +0.794 % | 5.00 % | agrees |
| Gap 5 %: lift at 5.3 degrees | 2.97 | 3.00 | +0.761 % | 5.00 % | agrees |
| Gap 2 %: where the flow leaves the flap at 5.3 degrees | 1.00 flap chord | 0.942 flap chord | -0.0580 flap chord | 0.100 flap chord | agrees |
| Gap 3 %: where the flow leaves the flap at 5.3 degrees | 1.00 flap chord | 0.675 flap chord | -0.325 flap chord | 0.100 flap chord | **does not agree** |
| Gap 5 %: where the flow leaves the flap at 5.3 degrees (band 0.4 to 0.7 written before) | 0.550 flap chord | 0.410 flap chord | -0.140 flap chord | 0.150 flap chord | agrees |
| The same against the tunnel's pressures, which turn flat at 0.5 | 0.500 flap chord | 0.410 flap chord | -0.0900 flap chord | for information |  |
| Lift lost at 0.1 degrees by opening the gap from 3 to 5 % | 0.368 | 0.280 | -0.0881 | 0.100 | agrees |
| Gap 2 %: lift at 10.4 degrees, the tunnel's largest | 3.56 | 3.71 | +4.00 % | for information |  |
| Gap 3 %: lift at 10.4 degrees, the tunnel's largest | 3.70 | 3.83 | +3.37 % | for information |  |
| Gap 5 %: lift at 10.4 degrees, the tunnel's largest | 3.38 | 3.51 | +3.80 % | for information |  |
| Gap 3 %: lift at 12.5 degrees, after the tunnel's largest | 2.63 | 3.63 | +38.0 % | for information |  |
| Gap 3 %: speed near the wall, main section, 0.60 chord, mean distance | see figure | see figure | 0.222 of the stream (mean of 6 points) | for information |  |
| Gap 3 %: speed near the wall, main section, 0.80 chord, mean distance | see figure | see figure | 0.270 of the stream (mean of 6 points) | for information |  |
| Gap 3 %: speed near the wall, flap, 0.075 chord behind its nose, mean distance | see figure | see figure | 0.112 of the stream (mean of 5 points) | for information |  |
| Gap 3 %: speed near the wall, flap, 0.15 chord, mean distance | see figure | see figure | 0.0817 of the stream (mean of 6 points) | for information |  |
| Gap 3 %: speed near the wall, flap, its trailing edge, mean distance | see figure | see figure | 0.387 of the stream (mean of 3 points) | for information |  |
| Spalart-Allmaras model, gap 3 %: lift at 0.1 and 5.3 degrees, worst | see figure | see figure | +4.40 % (largest of 2 points) | for information |  |
| Stall correction, gap 3 %: lift at 0.1 and 5.3 degrees, worst | see figure | see figure | -13.9 % (largest of 2 points) | for information |  |
| Spalart-Allmaras model, gap 5 %: lift at 0.1 and 5.3 degrees, worst | see figure | see figure | +7.25 % (largest of 2 points) | for information |  |
<!-- end of results -->

Limits: written down and stored in the version history before the runs: lift within 5 % at 0.1 and 5.3 degrees; the flow on the flap to at least 0.9 of its chord with 2 and 3 %, separated between 0.4 and 0.7 with 5 % (in the table 0.55, give or take 0.15); the lift lost between 3 and 5 % within 0.10.

![Lift with three slots](results/lift.png)

![Speed near the wall with the middle slot](results/velocity.png)

## What to keep in mind
- **Middle slot, 3 %: our flow leaves the flap at 0.68 of its chord.** The tunnel's stays on. At the flap's trailing edge the tunnel has speeds of 0.30 to 0.36 of the stream close to the wall, ours run slightly backwards. The lift agrees all the same, within 1.3 %; so the lift alone says little about the flap.
- **Wide slot, 5 %: the place passes narrowly.** Our flow leaves the flap at 0.41 of its chord; the band written before the runs begins at 0.4. The report says "at about mid-flap chord", and its pressures (figure 8(b)) turn flat at 0.5. We judge by the larger of the two differences.
- **The order of the widths is right at 10.4 degrees only.** At 0.1 and 5.3 degrees the tunnel has the same lift with 2 and with 3 %, within 0.01; we have 0.13 and 0.11 more with 2 %.
- **Near the wall of the main section ours is too slow**, by 0.2 to 0.3 of the stream's speed up to 0.009 chords above it: our boundary layer there is thicker. Ours is turbulent from the nose, the tunnel had grit at 5 % of the chord above. Near the flap's nose our air is faster by 0.17 to 0.20, from 0.0025 chords above the wall on. The tunnel's speeds are about 2 % high, because they are not corrected for its walls. The velocity comparison had no limit and is for information.
- **The loss of lift after the top is missed.** With 3 % the tunnel falls from 3.70 at 10.4 degrees to 2.63 at 12.6; we compute 3.62 there, 38 % too much.
- With 2 and 5 % our last angle is 10.4 degrees and the lift still rises there, so our largest lift was not found.
- The Spalart-Allmaras model is as good at 2 and 3 %, but misses the limit at 5 % (7 % too much lift). The option "stall correction" is worse here (14 % too little lift with 3 %).
- The report's table for the place of the flap and its stated slot differ by 0.3 % of the chord; we used the stated slot.
- **No mesh check of this case yet**; a similar flap changed by less than 0.5 % on a finer mesh ([29 % flap](../gaw1_fowler29/README.md)).
- An independent reviewer recomputed the lift comparison.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables, compared a sample of the reference values with their source and traced a sample of our numbers to the raw files. The corrections asked for were made the same day and have not been reviewed again.

## Repeat it
From the repository's folder, on a computer with an NVIDIA card:

```
julia --startup-file=no --threads=4 --project=solvers/pbcav_s1030/src/pbcav Validation/controls_and_flaps/30p30n_lift/setup/run_elements.jl controls_and_flaps/gaw1_flap30_three_gaps my_results cuda gap3
```

Outlines and settings are in [`setup`](setup/run.toml). The runs shown were made with the code before it was added to the public repository, and with another mesh program; for the 29 % flap the public code gave up to 0.9 % less lift.
