# GA(W)-1 with a slotted flap at four angles, Re 2.2 million

**In one sentence:** the largest lift comes out within 2.5 % at three of the four flap angles, but at low angles of attack the lift is 5 to 12 % too low and the computed flow leaves the flap early, and the sudden loss of lift after the top is not predicted.

## What is tested
A 17 % thick section with a flap of 29 % of the chord that slides back and turns down, leaving one slot. The flap angle goes from 35 to 60 degrees. The test asks whether the solver can rank flap settings and find the largest lift.

## The reference
Wentz and Seetharam, NASA CR-2443 (1974), a university tunnel at Wichita: lift from figure 10. **The angles printed in that figure are about 2 degrees too low; we corrected them.** Three pieces of evidence, all from the report itself, are in [the sources](reference/SOURCES.md).

## Our calculation
| | |
|---|---|
| Solver | low-speed solver, steady march, SST turbulence model, turbulent from the nose of each part, no correction for the stall |
| Stream | Re 2.2 million for the chord with the flap folded in, incompressible |
| Mesh | layers of cells along the walls and four-sided cells outside, 86,639 to 89,249 cells |
| Runs | 7 to 10 angles for each flap angle in rising order, mostly 1 to 3 minutes each on one RTX 3080; all settled, flap 40 at 8 degrees only when it was approached from above |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Flap 35 degrees: lift from 0 to 6 degrees, worst angle | see figure | see figure | -5.99 % (largest of 3 points) | 5.00 % | **does not agree** |
| Flap 35 degrees: largest lift | 3.66 | 3.67 | +0.388 % | 7.00 % | agrees |
| Flap 35 degrees: its angle | 10.2 degrees | 11.4 degrees | +1.16 degrees | 2.00 degrees | agrees |
| Flap 40 degrees: lift from 0 to 6 degrees, worst angle | see figure | see figure | -12.1 % (largest of 4 points) | 5.00 % | **does not agree** |
| Flap 40 degrees: largest lift | 3.65 | 3.71 | +1.74 % | 7.00 % | agrees |
| Flap 40 degrees: its angle | 10.2 degrees | 10.0 degrees | -0.160 degrees | 2.00 degrees | agrees |
| Flap 50 degrees: lift from 0 to 6 degrees, worst angle | see figure | see figure | -12.1 % (largest of 5 points) | 5.00 % | **does not agree** |
| Flap 50 degrees: largest lift (still rising at the last angle: at least) | 3.66 | 3.41 | -6.81 % | for information |  |
| Flap 50 degrees: its angle (at least) | 7.66 degrees | 9.00 degrees | +1.34 degrees | for information |  |
| Flap 60 degrees: lift from 0 to 6 degrees, worst angle | see figure | see figure | -4.95 % (largest of 6 points) | 5.00 % | agrees |
| Flap 60 degrees: largest lift | 3.33 | 3.41 | +2.34 % | 7.00 % | agrees |
| Flap 60 degrees: its angle | 5.25 degrees | 5.36 degrees | +0.110 degrees | 2.00 degrees | agrees |
| Largest lift at 60 degrees less that at 40 | -0.313 | -0.298 | +0.0146 | for information |  |
| Flap 40 degrees, after the largest lift, 12 degrees | 2.91 | 3.62 | +24.2 % | for information |  |
| Mesh check, flap 40 degrees: lift on 186,513 cells against 86,981, worst angle | see figure | see figure | -0.476 % (largest of 5 points) | 2.00 % | agrees |
| Spalart-Allmaras model, flap 40 degrees: lift from 0 to 6 degrees, worst angle | see figure | see figure | -4.89 % (largest of 2 points) | for information |  |
| Spalart-Allmaras model, flap 40 degrees: largest lift | 3.65 | 3.77 | +3.36 % | for information |  |
| Stall correction, flap 40 degrees: lift from 0 to 6 degrees, worst angle | see figure | see figure | -22.2 % (largest of 2 points) | for information |  |
| Laminar noses, flap 40 degrees: lift at 0 and 4 degrees, worst | see figure | see figure | -8.11 % (largest of 2 points) | for information |  |
<!-- end of results -->

Limits: written down on 29 December 2026 before the first settled result, for the flap at 40 degrees, and applied here to all four. That they came first is shown only by the time written in our log, not by the version history.

![Lift at four flap angles](results/lift.png)

![Air speed at 4 degrees, black line: edge of the separated flow](results/flow.png)

## What to keep in mind
- **The lift at low angles misses the limit at three of four flap angles.** The flow leaves the flap at 0.64 (flap 35), 0.49 (flap 40) and 0.25 (flap 50) of its chord; photographs of wool tufts in the report show, at flap 40, some separation on the flap at 0 degrees and the flow beginning to lie on again at 5.
- **The loss of lift after the top is missed.** At flap 40 the tunnel falls from 3.65 at 10 degrees to 2.59 at 13; we compute 3.62 at 12 degrees. A right largest lift is therefore no proof of a right stall.
- **The correction of the tunnel's angles was found after our first results.** With the printed angles the lift at flap 40 and 0 degrees would be 18 % too low instead of 12 %. The largest lift itself does not depend on it, only its angle.
- At flap 50 the lift still rises at our last angle, 9 degrees: the largest lift is at least 3.41, and it is not judged.
- Laminar noses do not cure it: with the flow laminar over the first 5 % of the main section and 10 % (above) and 50 % (below) of the flap, the lift at flap 40 changes by +4.5 % at 0 degrees, +3.8 % at 4 and -1.3 % at 8. It is still 8 % below the tunnel at 0 degrees and 7 % at 4.
- The Spalart-Allmaras model keeps the flow on the flap longer: at flap 40 the lift at low angles is within 5 %, and the largest lift 3.4 % too high. Its stall comes too late as well.
- The option "stall correction" makes this flap worse (22 % too little lift at 0 degrees). It is off unless asked for.
- The mesh check covers flap 40 only.
- The outline of the hollow that holds the flap is not in the report's tables. We read it from a drawing, to about 0.001 of the chord.
- An independent reviewer read the curves again, confirmed the correction of the angles and recomputed the lift comparison.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables, compared a sample of the reference values with their source and traced a sample of our numbers to the raw files. The corrections asked for were made the same day and have not been reviewed again.

## Repeat it
From the repository's folder, on a computer with an NVIDIA card:

```
julia --startup-file=no --threads=4 --project=solvers/pbcav_s1030/src/pbcav Validation/controls_and_flaps/30p30n_lift/setup/run_elements.jl controls_and_flaps/gaw1_fowler29 my_results cuda flap40
```

Outlines and settings are in [`setup`](setup/run.toml). The runs shown were made with the code before it was added to the public repository, and with another mesh program. With the public code the lift at flap 40 came out 0.9 % (0 degrees), 0.7 % (4 degrees) and 0.1 % (10 degrees) lower (`results/mesh_check.csv`, rows "merged").
