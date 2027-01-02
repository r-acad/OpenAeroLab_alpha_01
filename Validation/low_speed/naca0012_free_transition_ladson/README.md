# NACA 0012 with natural transition, Re 2 to 9 million

**In one sentence:** the computed drag at 0 and 10 degrees lies about 8 % from Langley's on average if the solver is given that tunnel's level of disturbances; with the program's default level, meant for a quiet stream, the drag at 0 degrees is 22 % too low, because the flow stays laminar too long.

## What is tested
The drag of a smooth section at four Reynolds numbers. At small angles it is set by where the boundary layer turns turbulent; the solver predicts that place from the growth of small waves, and has to be told how disturbed the stream is (Ncrit: a low number for a disturbed stream, 9 for a quiet one).

## The reference
Tests by Ladson in Langley's low-turbulence pressure tunnel, NASA TM 4074 (1988), smooth surface, Mach 0.15: twelve printed points. See [the sources](reference/SOURCES.md).

## Our calculation
| | |
|---|---|
| Solver | low-speed solver, steady march, SST turbulence model, transition predicted from growing waves and laminar separation |
| Stream | Re 2.00, 3.94, 5.97 and 8.86 million; Ncrit 9 (default) and Ncrit 5 (this tunnel); for comparison turbulent from the nose |
| Mesh | Airfoil Lab's Standard mesh, 73,728 cells, sharp trailing edge, far boundary open |
| Runs | twelve points three times, each at the tunnel's own angle; 24 and 26 December 2026; all settled, 19 to 70 seconds each on one RTX 3080 |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Ncrit 9, the program's default: drag at 0 degrees, four Reynolds numbers | see figure | see figure | 22.3 % (mean of 4 points) | 10.0 % | **does not agree** |
| Ncrit 9, the program's default: drag at 10 degrees, four Reynolds numbers | see figure | see figure | 8.68 % (mean of 4 points) | 10.0 % | agrees |
| Ncrit 9, the program's default: drag at 15 degrees, near the stall | see figure | see figure | 12.9 % (mean of 4 points) | for information |  |
| Ncrit 9, the program's default: drag, worst of all twelve points | see figure | see figure | -24.5 % (largest of 12 points) | for information |  |
| Ncrit 9, the program's default: lift at 10 degrees, four Reynolds numbers | see figure | see figure | 0.686 % (mean of 4 points) | 5.00 % | agrees |
| Ncrit 9, the program's default: lift at 15 degrees, near the stall | see figure | see figure | 3.67 % (mean of 4 points) | for information |  |
| Ncrit 5, this tunnel's level: drag at 0 degrees, four Reynolds numbers | see figure | see figure | 7.73 % (mean of 4 points) | 10.0 % | agrees |
| Ncrit 5, this tunnel's level: drag at 10 degrees, four Reynolds numbers | see figure | see figure | 8.12 % (mean of 4 points) | 10.0 % | agrees |
| Ncrit 5, this tunnel's level: drag at 15 degrees, near the stall | see figure | see figure | 11.7 % (mean of 4 points) | for information |  |
| Ncrit 5, this tunnel's level: drag, worst of all twelve points | see figure | see figure | -20.0 % (largest of 12 points) | for information |  |
| Ncrit 5, this tunnel's level: lift at 10 degrees, four Reynolds numbers | see figure | see figure | 0.605 % (mean of 4 points) | 5.00 % | agrees |
| Ncrit 5, this tunnel's level: lift at 15 degrees, near the stall | see figure | see figure | 3.46 % (mean of 4 points) | for information |  |
| Turbulent from the nose: drag at 0 degrees, four Reynolds numbers | see figure | see figure | 29.4 % (mean of 4 points) | for information |  |
| Turbulent from the nose: drag at 10 degrees, four Reynolds numbers | see figure | see figure | 20.6 % (mean of 4 points) | for information |  |
| Turbulent from the nose: drag at 15 degrees, near the stall | see figure | see figure | 13.4 % (mean of 4 points) | for information |  |
| Turbulent from the nose: drag, worst of all twelve points | see figure | see figure | +53.7 % (largest of 12 points) | for information |  |
| Turbulent from the nose: lift at 10 degrees, four Reynolds numbers | see figure | see figure | 0.621 % (mean of 4 points) | for information |  |
| Turbulent from the nose: lift at 15 degrees, near the stall | see figure | see figure | 1.19 % (mean of 4 points) | for information |  |
<!-- end of results -->

Limits: none was written for this comparison before the runs, so the common limits of this folder apply ([list](../../README.md)). The points near the stall are for information.

![Drag against Reynolds number at 0, 10 and 15 degrees](results/drag.png)

## What to keep in mind
- **Ncrit 5 was not chosen from this test**, but from the transition measured on another section, the NLF(1)-0416, in the same tunnel. The report itself says that the tunnel's turbulence was unknown at the time and had probably risen since the 1940s, when it was low. So a low Ncrit is plausible, but not proven.
- **The default is wrong for this tunnel.** Whoever compares with a tunnel, or flies in a disturbed stream, has to choose Ncrit.
- Near the stall, at 15 degrees, the drag is about 12 % too low at any level and the lift 3 to 4 % too high. Transition is then at the nose and no longer the cause: the turbulence model keeps the flow attached too long. The worst point is the one at Re 2 million, 15.25 degrees, one degree before the tunnel's stall: drag -20 %.
- The measured points scatter: at 10 degrees the drag at Re 3.94 million is lower than at 5.97 and 8.86 million, which no smooth curve explains. Against that point we are 13 % too high, against its neighbours 6 to 8 % too low.
- Turbulent from the nose the drag at 0 degrees is 16 to 54 % too high. That is the price of leaving transition out.
- No mesh check of these points yet. Ours is incompressible, the tunnel ran at Mach 0.15.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables, compared a sample of the reference values with their source.

## Repeat it
From the repository's folder, with an NVIDIA card (about one minute an angle):

```
julia --project=third_party/JXfoil Validation/tools/run_low_speed.jl low_speed/naca0012_free_transition_ladson my_results
```

[`setup/run.toml`](setup/run.toml) holds the three angles of Re 2.00 million with the default level. The other points: `reynolds` and `alphas` from [`reference/points.csv`](reference/points.csv), `ncrit = 5.0`, or `lowspeed_transition = "turbulent"`. In Airfoil Lab: load [`setup/naca0012.dat`](setup/naca0012.dat), choose the low-speed solver and the same settings.
