# NLF(1)-0416: the optional stall correction against its authors' calculation

**In one sentence:** our version of a published correction for the stall gives the same largest lift as its authors' program within 1 %, one degree later; at 8 and 10 degrees our lift is 3 to 4 % lower, but 2 to 3 % lower it is without the correction too.

## What is tested
Whether the optional stall correction does in our solver what it does in its authors' program. This tests the building of the option, not its truth: both programs can be wrong together.

## The reference
Griffin and others, 2026: their two calculated curves for this section, with and without the correction, read from the vector drawing of their figure 9. Their program marches in time and averages. See [the sources](reference/SOURCES.md).

## Our calculation
| | |
|---|---|
| Solver | low-speed solver, steady march, SST turbulence model; with the correction its constant 0.275, as published |
| Stream | Re 4 million, incompressible in both programs |
| Transition | main runs: at 1 % of the chord on both sides; theirs, and two more of ours at 14 degrees: turbulent from the nose |
| Mesh | Airfoil Lab's Standard mesh, 73,728 cells; three runs on the Fine mesh, 127,232 cells |
| Runs | 27 December 2026, each from a fresh start, 117 to 432 steps |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Default: lift at the same angle, 4 to 12 degrees | see figure | see figure | 2.83 % (mean of 4 points) | for information |  |
| Default: largest lift | 1.88 | 1.93 | +2.41 % | for information |  |
| Default: angle of the largest lift | 15.0 degrees | 16.0 degrees | +1.00 degrees | for information |  |
| Default, turbulent from the nose: lift at 14 degrees | 1.85 | 1.80 | -2.70 % | for information |  |
| With the stall correction: lift at the same angle, 8 to 12 degrees, largest difference | see figure | see figure | -3.60 % (largest of 4 points) | 3.00 % | **does not agree** |
| With the stall correction: largest lift | 1.62 | 1.60 | -0.730 % | 3.00 % | agrees |
| With the stall correction: angle of the largest lift | 12.0 degrees | 13.0 degrees | +1.00 degrees | 1.00 degrees | agrees |
| With the stall correction: lift past the top, at 14 degrees | 1.45 | 1.53 | +5.26 % | 8.00 % | agrees |
| With the stall correction, turbulent from the nose: lift at 14 degrees | 1.45 | 1.45 | -0.513 % | for information |  |
| Change of lift by the correction, 4 to 14 degrees, mean distance | see figure | see figure | 0.0244 (mean of 6 points) | for information |  |
| With the stall correction: lift at 12 degrees on 127,232 cells against 73,728 | 1.58 | 1.57 | -1.07 % | for information |  |
| With the stall correction: lift at 14 degrees on 127,232 cells against 73,728 | 1.53 | 1.50 | -1.87 % | for information |  |
<!-- end of results -->

Limits: written before the runs, for the correction only: 3 % in lift at 8 to 12 degrees, 3 % and 1 degree at the top, 8 % past it. The first was missed, by 0.6 points at 8 and 0.1 points at 10 degrees.

![Lift without and with the correction](results/lift.png)

## What to keep in mind
- **The miss at 8 and 10 degrees was there before the correction.** Without it the two programs differ by 3.0 and 2.4 % at these angles. The SST models are not the same: theirs takes the production of turbulence from strain and rotation, ours from strain alone, one constant differs, and our main runs are laminar over the first 1 % of the chord. Turbulent from the nose we are 0.5 % below them at 14 degrees with the correction, and 2.7 % without.
- **What the correction itself does is nearly the same.** It takes 0.04, 0.06, 0.11 and 0.17 off our lift at 8, 10, 12 and 13 degrees; off theirs 0.03, 0.05, 0.10 and 0.20. Past the top it takes less off ours (0.31 against 0.39 at 14 degrees).
- **The first version in our solver was wrong.** An independent review found that the lowered constant also decided where the correction acts. Everything here was run again after the repair; older results were thrown away. The review covers the equations, the tests and the runs at 1 % of the chord.
- **It is an option, switched off by default.** On this section it makes the largest lift 9 % too low against the tunnel, the default 9 % too high ([that comparison](../nlf0416_re4m_stall/README.md), with natural transition; here the tunnel's points are with roughness). Elsewhere it gets the largest lift right for a wrong reason ([NACA 4412](../naca4412_separation/README.md)).
- **Two answers near the top.** At 13 degrees a run started from the flow at 12 degrees settled at a lift of 1.616, the one from a fresh start (shown) at 1.603. The correction switches on abruptly, and that allows more than one steady flow.
- **Not settled:** 17 degrees (without the correction); 13 degrees (with it, finer mesh). These angles stand in [the table of results](results/loads.csv) with empty values, and nothing is compared there. With the correction fresh starts at 15 to 17 degrees did not settle in an earlier version and were not repeated. Theirs are averages in time there.
- Their curves were read from the drawing's own coordinates, so the reading error is small, below 0.001. Values are quoted, the figure is not copied.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables, compared a sample of the reference values with their source.

## Repeat it
From the repository's folder, with an NVIDIA card (one to five minutes an angle):

```
julia --project=third_party/JXfoil Validation/tools/run_low_speed.jl low_speed/nlf0416_published_stall_model my_results
```

This is turbulent from the nose, like the authors' runs: the app's settings cannot give a place of transition, so expect the two values "from the nose" at 14 degrees, not our main runs. Without the correction: `lowspeed_separation = "standard"` in [`setup/run.toml`](setup/run.toml).
