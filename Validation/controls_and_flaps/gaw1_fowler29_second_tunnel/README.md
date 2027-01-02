# GA(W)-1 with a slotted flap in a second tunnel, Re 0.62 million

**In one sentence:** at a low Reynolds number the solver gives the lift with the flap at 30 degrees within 4 % and the largest lift 6 % too high; at 40 degrees it is right at 0 degrees, 7 % too high at 4, and finds no steady flow at 5 and 6 degrees.

## What is tested
The same flap as in [the first tunnel](../gaw1_fowler29/README.md), at a Reynolds number 3.5 times lower. There the tunnel's own flow partly leaves the flap, as ours does.

## The reference
Braden, Whipkey, Jones and Lilley, NASA CR-166018 (1983), Lockheed-Georgia's tunnel with blowing at the side walls: lift from figures 33 and 34. See [the sources](reference/SOURCES.md).

## Our calculation
| | |
|---|---|
| Solver | low-speed solver, steady march, SST turbulence model, turbulent from the nose of each part, no correction for the stall |
| Stream | Re 0.62 million for the chord with the flap folded in, incompressible |
| Mesh | layers of cells along the walls and four-sided cells outside, 88,007 and 88,769 cells |
| Runs | flap 30: nine angles, all settled, 1 to 3 minutes each on one RTX 3080. Flap 40: ten angles, of which **5 and 6 degrees did not settle** in 15 minutes each |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Flap 30 degrees: lift from 0 to 6 degrees, worst settled angle | see figure | see figure | +3.90 % (largest of 4 points) | 5.00 % | agrees |
| Flap 30 degrees: largest lift | 3.14 | 3.34 | +6.35 % | 7.00 % | agrees |
| Flap 30 degrees: its angle | 10.0 degrees | 10.7 degrees | +0.690 degrees | 2.00 degrees | agrees |
| Flap 40 degrees: lift from 0 to 6 degrees, worst settled angle | see figure | see figure | +7.07 % (largest of 3 of 5 points) | 5.00 % | **does not agree** |
| Flap 40 degrees: largest lift | 3.08 | 3.23 | +4.93 % | 7.00 % | agrees |
| Flap 40 degrees: its angle | 7.98 degrees | 6.87 degrees | -1.11 degrees | 2.00 degrees | agrees |
| Flap 40 degrees, after the largest lift, 10 degrees | 2.61 | 2.93 | +12.2 % | for information |  |
| Spalart-Allmaras model, flap 30 degrees: lift from 0 to 6 degrees, worst angle | see figure | see figure | +11.1 % (largest of 2 points) | for information |  |
| Spalart-Allmaras model, flap 30 degrees: largest lift (at least) | 3.14 | 3.48 | +11.0 % | for information |  |
| Spalart-Allmaras model, flap 40 degrees: lift from 0 to 6 degrees, worst angle | see figure | see figure | +17.6 % (largest of 3 points) | for information |  |
| Spalart-Allmaras model, flap 40 degrees: largest lift | 3.08 | 3.42 | +10.9 % | for information |  |
<!-- end of results -->

Limits: written down and stored in the version history before the runs (lift within 5 % at every settled angle from 0 to 6 degrees; largest lift within 7 % and 2 degrees).

![Lift at two flap angles](results/lift.png)

## What to keep in mind
- **Flap 40, 5 and 6 degrees: not settled, not judged.** The lift swings there between about 3.1 and 3.2; the tunnel has 3.01 at 6 degrees. Just below, at 4 degrees, our flow leaves the flap at 0.62 of its chord; just above, at 7 degrees, it stays on to 0.96. Between the two the steady march finds no flow that stands still. The largest lift of this flap (3.23 near 7 degrees) rests on the settled points on both sides.
- After its largest lift flap 40 stalls as in the tunnel, but less suddenly: 2.92 at 10 degrees, the tunnel 2.61.
- The Spalart-Allmaras model is clearly worse in this tunnel: 11 and 18 % too much lift at low angles.
- **The report does not say whether its lift was corrected for the tunnel walls.** A usual correction is a few per cent.
- No mesh check of this case yet.
- An independent reviewer read the curves again and recomputed the comparison.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables, compared a sample of the reference values with their source and traced a sample of our numbers to the raw files.

## Repeat it
From the repository's folder, on a computer with an NVIDIA card:

```
julia --startup-file=no --threads=4 --project=solvers/pbcav_s1030/src/pbcav Validation/controls_and_flaps/30p30n_lift/setup/run_elements.jl controls_and_flaps/gaw1_fowler29_second_tunnel my_results cuda flap30
```

Outlines and settings are in [`setup`](setup/run.toml). The runs shown were made with the code before it was added to the public repository, and with another mesh program; in the first tunnel's case the public code gave up to 0.9 % less lift.
