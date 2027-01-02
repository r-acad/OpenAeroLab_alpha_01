# The flow solver beside the panel method: transition and drag

**In one sentence:** at Re 1 million and 8 to 11 degrees the flow solver and the panel method, which share no equation for the turbulent flow, put transition within 0.005 of the chord of each other, close behind the nose; but at the same lift their drag differs by 5 to 9 % on average, and at the same angle their lift by 6 % (at Re 0.5 million by 4 to 11 %).

## What is tested
Whether the numbers depend on the way of calculating. The panel method joins a frictionless flow to a thin boundary layer; the flow solver computes the whole field. Agreement is no proof, both can be wrong, but a large difference would show a fault in one of them.

## The reference
JXfoil, this repository's panel method, with its default equations (XFOIL's with [three published changes](../../panel_method/largest_lift_twelve_sections/reference/SOURCES.md)) and with XFOIL's own. It is not the truth; its own comparisons with tunnels are in [panel_method](../../panel_method). See [the sources](reference/SOURCES.md).

## Our calculation
| | |
|---|---|
| Solver | low-speed solver, steady march, SST turbulence model |
| Transition | first part: predicted, Ncrit 9 in both; second part: at 1 % of the chord in both (panel method, lower side: 3 %, see below) |
| Stream | NACA 0012 at Re 0.5 and 1 million; NACA 0006, 2412 and 4412 at Re 3 million; incompressible |
| Mesh | first part Standard, 73,728 cells, sharp trailing edge; second part the mesh for blunt edges, 175,104 and 700,416 cells (shown: the finer) |
| Runs | 25 and 26 December 2026, all settled; panel method repeated on 1 January 2027, 160 panels |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Re 1 million, 8 to 11 degrees: place of transition, upper side, largest distance | see figure | see figure | -0.00499 chord (largest of 4 points) | 0.0200 chord | agrees |
| Re 0.5 million, 0 to 8 degrees: place of transition, upper side, largest distance | see figure | see figure | +0.0206 chord (largest of 4 points) | 0.0200 chord | **does not agree** |
| Re 1 million, 8 to 11 degrees: lift at the same angle | see figure | see figure | 5.61 % (mean of 4 points) | 1.00 % | **does not agree** |
| Re 0.5 million, 2 to 8 degrees: lift at the same angle | see figure | see figure | 7.20 % (mean of 3 points) | 1.00 % | **does not agree** |
| Re 1 million: drag at the same lift | see figure | see figure | 4.74 % (mean of 4 points) | 2.00 % | **does not agree** |
| Re 0.5 million: drag at the same lift | see figure | see figure | 9.34 % (mean of 4 points) | 2.00 % | **does not agree** |
| Re 3 million, same transition: drag at the same lift, four points | see figure | see figure | 6.86 % (mean of 4 points) | 2.00 % | **does not agree** |
| Re 3 million, same transition: drag at the same lift, worst point | see figure | see figure | -10.6 % (largest of 4 points) | for information |  |
| Re 3 million: lift at the same angle, four points | see figure | see figure | 1.48 % (mean of 4 points) | 1.00 % | **does not agree** |
| XFOIL's equations: drag at the same lift, four points | see figure | see figure | 2.48 % (mean of 4 points) | for information |  |
| XFOIL's equations: drag at the same lift, worst point | see figure | see figure | +5.38 % (largest of 4 points) | for information |  |
| XFOIL's equations, lower strip ahead of the stagnation point: drag, worst point | see figure | see figure | +16.3 % (largest of 4 points) | for information |  |
<!-- end of results -->

Limits: for the place of transition at Re 1 million 0.02 was written before the run. For everything else the common limits for a comparison with another program apply ([list](../../README.md)): 0.02 of the chord for transition, 2 % for the drag, 1 % for the lift. They judge the rows with the panel method's default equations; those with XFOIL's are for information. From 8 to 11 degrees transition lies at 0.02 to 0.04 of the chord, so a limit of 0.02 says little there.

![Place of transition, NACA 0012](results/transition.png)

![Drag against lift, NACA 2412 and 4412](results/drag.png)

## What to keep in mind
- **A correction of our records.** Until 1 January 2027 they said that the two methods differ by 16 % in drag at 8 degrees and by 15 % at 10 degrees. That was a mistake in the set-up of the panel method: at these angles the flow divides on the lower side behind 1 % of the chord, so a strip there is never reached, and the program took the whole lower side as laminar. The picture shows the jump. With the strip at 3 % the difference from XFOIL's equations falls to 0.7 and 5 %.
- **The panel method has two sets of equations.** At Re 3 million our drag is within 1 to 5 % of that with XFOIL's and 4 to 11 % below that with the default ones. So the panel method itself is not sure to a few per cent.
- **The lift differs more than the limit allows.** At the same angle ours is 3 to 8 % lower at Re 1 million; at Re 0.5 million it is 11 % higher at 2 degrees and 4 to 6 % lower at 4 and 8. We have no measurement at these Reynolds numbers to tell which is right.
- At Re 0.5 million and 4 degrees, where transition runs quickly towards the nose, the two differ by 0.021 of the chord, just past the limit. Nothing was computed between 4 and 8 degrees, so the straight line in the picture there means nothing.
- On the lower side our solver always starts the turbulence at 90 % of the chord at the latest; the panel method lets it stay laminar to the end.
- **Below Re 0.5 million the flow solver does not settle** with predicted transition: at 0.2 and 0.3 million the laminar layer leaves the surface over a large part of the chord. The app says so before such a run.
- From 175,104 to 700,416 cells the drag grows by 2 to 2.5 % in the second part. No second mesh for the first part.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables, traced a sample of our numbers to the raw files and worked out derived figures again. The corrections asked for were made the same day and have not been reviewed again.

## Repeat it
From the repository's folder. The panel method, one processor core, about two minutes:

```
julia --project=third_party/JXfoil Validation/low_speed/beside_panel_program/setup/panel_method.jl
```

The flow solver at Re 1 million, with an NVIDIA card (one to two minutes an angle); for Re 0.5 million change `reynolds` and `alphas` in [`setup/run.toml`](setup/run.toml):

```
julia --project=third_party/JXfoil Validation/tools/run_low_speed.jl low_speed/beside_panel_program my_results
```

The app's settings cannot give a place of transition, so the second part cannot be repeated with them.
