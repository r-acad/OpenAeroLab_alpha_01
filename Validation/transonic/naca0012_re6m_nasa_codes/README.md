# NACA 0012 at low speed against NASA's programs, SST model

**In one sentence:** the transonic solver gives the lift of NASA's CFL3D within 1 % at 0, 10 and 15 degrees and the right drag at 0 degrees, but 3.5 and 5 % too much drag at 10 and 15 degrees, where 2 % is allowed, and at 15 degrees pressure and friction leave their limits too.

## What is tested
Whether the equations are solved rightly at Mach 0.15, which is slow for a solver made for transonic flow. All programs use the SST model, turbulent from the nose, but not quite the same form: ours is the one of 2003, NASA's results use the older one (SSTm). NASA writes that the forms give very close results for this section. So a difference comes mainly from the numerics; the form of the model adds 1 to 1.5 % of the drag (below). This says nothing about how well the model describes a wind tunnel.

## The reference
CFL3D on a mesh of 897 x 257 points, from NASA's Turbulence Modeling Resource. FUN3D and NTS of the same page are added for information; the three differ by up to 0.7 % in lift and 4 % in drag. See [the sources](reference/SOURCES.md).

## Our calculation
| | |
|---|---|
| Solver | transonic solver, implicit method, SST, Airfoil Lab's face flux |
| Stream | Mach 0.15, Re 6 million |
| Mesh | 196,608 cells, outer boundary 30 chords away with a vortex correction |
| Runs | all settled; 0 degrees 2,183 s and 15 degrees 2,926 s on 8 processor threads, 10 degrees 4,598 s on 4 |

## Result
"Reference" is CFL3D unless the line says otherwise.

<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| 0 degrees: lift | -8.00e-06 | 0 | +8.00e-06 | 0.00100 | agrees |
| 0 degrees: drag | 0.00809 | 0.00813 | +0.420 % | 2.00 % | agrees |
| 0 degrees: pressure coefficient, around the section | see figure | see figure | 0.00120 (mean of 511 of 513 points) | 0.0200 | agrees |
| 0 degrees: friction coefficient, upper side, 0.02 to 0.98 chord | see figure | see figure | 0.710 % (mean of 171 points) | 3.00 % | agrees |
| 10 degrees: lift | 1.08 | 1.08 | -0.184 % | 1.00 % | agrees |
| 10 degrees: drag | 0.0124 | 0.0128 | +3.50 % | 2.00 % | **does not agree** |
| 10 degrees: pressure coefficient, around the section | see figure | see figure | 0.0118 (mean of 511 of 513 points) | 0.0200 | agrees |
| 10 degrees: friction coefficient, upper side, 0.02 to 0.98 chord | see figure | see figure | 1.19 % (mean of 171 points) | 3.00 % | agrees |
| 15 degrees: lift | 1.51 | 1.49 | -0.837 % | 1.00 % | agrees |
| 15 degrees: drag | 0.0222 | 0.0233 | +5.10 % | 2.00 % | **does not agree** |
| 15 degrees: pressure coefficient, around the section | see figure | see figure | 0.0352 (mean of 511 of 513 points) | 0.0200 | **does not agree** |
| 15 degrees: friction coefficient, upper side, 0.02 to 0.98 chord | see figure | see figure | 8.96 % (mean of 171 points) | 3.00 % | **does not agree** |
| 15 degrees: friction coefficient, upper side, only 0.02 to 0.7 chord | see figure | see figure | 1.47 % (mean of 111 points) | for information |  |
| 0 degrees: drag against the mean of the three programs | 0.00809 | 0.00813 | +0.503 % | for information |  |
| 10 degrees: lift against the mean of the three programs | 1.08 | 1.08 | -0.334 % | for information |  |
| 10 degrees: drag against the mean of the three programs | 0.0125 | 0.0128 | +2.63 % | for information |  |
| 15 degrees: lift against the mean of the three programs | 1.51 | 1.49 | -0.997 % | for information |  |
| 15 degrees: drag against the mean of the three programs | 0.0223 | 0.0233 | +4.70 % | for information |  |
| 0 degrees, mesh check: drag on 196,608 cells against 49,152 | 0.00799 | 0.00813 | +1.68 % | for information |  |
| 10 degrees, mesh check: drag on 196,608 cells against 49,152 | 0.0134 | 0.0128 | -4.21 % | for information |  |
| 15 degrees, mesh check: drag on 196,608 cells against 49,152 | 0.0265 | 0.0233 | -12.1 % | for information |  |
<!-- end of results -->

Limits: the common ones for a comparison with another program ([list](../../README.md)). For 0 and 15 degrees they were written down before the runs; for 0 degrees the lift may be off by 0.001.

![Wall pressure and friction](results/wall.png)

## What to keep in mind
- **This is not independent evidence for the drag.** One constant of the face flux (0.15) was chosen in November 2026 on this section, at this Mach and Reynolds number, by comparing with the same page at the same angles.
- **Where the excess of drag comes from (further runs, 1 January 2027).**
  - *The form of the turbulence model is a part.* With the older form, which NASA's programs use, on the same mesh:

    | Angle | Lift | Drag | Drag against CFL3D | Drag with our form, against CFL3D |
    |---:|---:|---:|---:|---:|
    | 10 degrees | 1.0775 | 0.01262 | +2.1 % | +3.5 % |
    | 15 degrees | 1.4999 | 0.02308 | +4.0 % | +5.1 % |

    Both still miss the limit of 2 %, at 10 degrees narrowly.
  - *The mesh is not the cause at 10 degrees.* On 786,432 cells the drag was 0.01279, as on the 196,608 cells of this page. That run was stopped by mistake before it had settled: the drag had moved by 0.05 % over the last 40 steps, the lift was still rising slowly (1.0755). At 15 degrees the finer mesh was not run; there the last refinement still lowered the drag by 12 %.
  - The rest is open.
- **At 15 degrees** the suction peak at the nose is 1 % too low, and towards the trailing edge the friction falls faster than CFL3D's: at 0.9 of the chord it is about a fifth lower. There the friction is nearly zero, so a small difference is a large percentage; up to 0.7 of the chord the curves agree well. In both programs the flow is just about to separate at 0.986 of the chord.
- The SST model has several forms. Ours limits the eddy viscosity with the strain rate and caps the production at 10 times the dissipation (Menter's 2003 form), CFL3D uses the vorticity and, as far as its input shows, 20 (the form of 1994). The page says that four forms give very close results for this case; ours is not one of the four.
- CFL3D's outer boundary is almost 500 chords away, ours 30; both apply a vortex correction there.
- The run at 10 degrees is one day older than the two others; the flow equations did not change in between.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables, compared a sample of the reference values with their source and traced a sample of our numbers to the raw files. The corrections asked for were made the same day and have not been reviewed again.

## Repeat it
From the repository's folder, 40 to 50 minutes an angle with 8 processor threads; the last number is the angle:

```
bash Validation/transonic/naca0012_re6m_nasa_codes/setup/run.sh my_results 8 10
```
