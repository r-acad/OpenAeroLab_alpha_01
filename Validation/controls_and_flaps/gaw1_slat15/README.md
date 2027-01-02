# GA(W)-1 with a slat, alone and with a slotted flap, Re 0.62 million

**In one sentence:** at this low Reynolds number the solver does not agree with the tunnel: the largest lift is 9 to at least 21 % too high, and the lift gained by the slat is overrated by 37 and 52 %.

## What is tested
A slat of 15 % of the chord in front of the section, alone and together with a slotted flap at 30 and 40 degrees. For a designer the question is how much lift the slat adds.

## The reference
Braden, Whipkey, Jones and Lilley, NASA CR-166018 (1983), Lockheed-Georgia's tunnel: lift from figure 35, and figures 33 and 34 for the same flaps without the slat. See [the sources](reference/SOURCES.md).

## Our calculation
| | |
|---|---|
| Solver | low-speed solver, steady march, SST turbulence model, turbulent from the nose of each part, no correction for the stall |
| Stream | Re 0.62 million for the chord with everything folded in, incompressible |
| Mesh | made automatically, 97,188 cells (slat alone) to 135,858 cells |
| Runs | eight or nine angles for each layout; all settled but one (slat and flap 30 at 18 degrees), 1.5 to 9 minutes each on one RTX 3080 |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Slat and flap 30: lift from 0 to 8 degrees, worst angle | see figure | see figure | +7.33 % (largest of 3 points) | 5.00 % | **does not agree** |
| Slat and flap 30: largest lift (still rising: at least) | 3.59 | 3.95 | +10.2 % | 7.00 % | **does not agree** |
| Slat and flap 30: its angle (at least) | 15.2 degrees | 17.0 degrees | +1.78 degrees | for information |  |
| Slat and flap 40: lift from 0 to 8 degrees, worst angle | see figure | see figure | +9.21 % (largest of 3 points) | 5.00 % | **does not agree** |
| Slat and flap 40: largest lift | 3.37 | 3.68 | +9.01 % | 7.00 % | **does not agree** |
| Slat and flap 40: its angle | 11.9 degrees | 11.7 degrees | -0.150 degrees | 3.00 degrees | agrees |
| Slat alone: largest lift (still rising: at least) | 1.97 | 2.37 | +20.7 % | 7.00 % | **does not agree** |
| Largest lift gained by the slat, flap 30 degrees (at least) | 0.451 | 0.619 | +0.168 | 0.150 | **does not agree** |
| Largest lift gained by the slat, flap 40 degrees | 0.293 | 0.445 | +0.152 | 0.150 | **does not agree** |
| Slat and flap 30, 14 degrees: lift with the slat turned 2 degrees less | 3.87 | 3.57 | -7.69 % | for information |  |
| Spalart-Allmaras model, slat and flap 30: lift from 0 to 8 degrees, worst angle | see figure | see figure | +12.4 % (largest of 3 points) | for information |  |
<!-- end of results -->

Limits: written down and stored in the version history before the first mesh was made (lift within 5 % from 0 to 8 degrees; largest lift within 7 % and 3 degrees; gain by the slat within 0.15).

![Lift of the three layouts](results/lift.png)

![Air speed with slat and flap at 30 degrees](results/flow.png)

## What to keep in mind
- **The angle of the largest lift is the only judged quantity that agrees**, and only for slat and flap 40.
- **With slat alone and with slat and flap 30 our largest lift was not found.** The lift still rises at the last settled angle, so the difference is at least the one shown.
- The same solver does much better on [another section with slat and flap at Re 5 million](../30p30n_lift/README.md). The cause of the difference is not known. Candidates: the tunnel's flow was laminar over part of each nose, ours is turbulent from the noses; the walls; the slat's angle.
- **The slat's angle is our reading.** The report gives the angle of a line through the slat, not the angle it was turned by; we derived 15 degrees from a drawing, uncertain by about 1. Turned 2 degrees less, the lift falls by 2 % at 8 degrees and by 8 % at 14 (`results/slat_angle.csv`). That could explain much of the excess near the top, not that at low angles.
- **The tunnel's angles for the slat alone are in doubt:** figure and table of the report differ by 2 to 3 degrees. Only its largest lift is judged.
- Slat alone at 4 degrees: our lift is 0.62, the curve of the tunnel has 0.77. Our flow leaves the main section behind the slat there.
- With slat and flap 40 the tunnel's point near -0.4 degrees is out of line with its neighbours. Without it our lift at 0 degrees would be 5 % too low instead of 8 %.
- The report does not say whether its lift was corrected for the tunnel walls.
- No mesh check of this case yet.
- An independent reviewer read the curves again and recomputed the comparison.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables, compared a sample of the reference values with their source and traced a sample of our numbers to the raw files.

## Repeat it
From the repository's folder, on a computer with an NVIDIA card:

```
julia --startup-file=no --threads=4 --project=solvers/pbcav_s1030/src/pbcav Validation/controls_and_flaps/30p30n_lift/setup/run_elements.jl controls_and_flaps/gaw1_slat15 my_results cuda slat_flap30
```

Outlines and settings are in [`setup`](setup/run.toml). The runs shown were made with the code before it was added to the public repository.
