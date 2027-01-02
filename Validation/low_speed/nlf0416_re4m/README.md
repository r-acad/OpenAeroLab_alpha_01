# NLF(1)-0416 with natural transition, Re 4 million

**In one sentence:** from -4 to 10 degrees the low-speed solver gives the drag of this natural-laminar section within 4 % and its lift 0.02 to 0.04 too high; near the stall, at 12 degrees, the drag is 13 % too low.

## What is tested
A section made for long laminar flow. Its drag depends on where the boundary layer turns turbulent, and the solver has to find that place by itself, on both sides, while the flow converges.

## The reference
Wind-tunnel tests by Somers, NASA TP-1861 (1981), in Langley's low-turbulence pressure tunnel: lift and drag from figure 11(d), transition from figures 9 and 10 (microphones). See [the sources](reference/SOURCES.md) for pages and reading errors.

## Our calculation
| | |
|---|---|
| Solver | low-speed solver, steady march, SST turbulence model, transition predicted from growing waves and laminar separation |
| Stream | Re 4.0 million; disturbance level Ncrit 5 |
| Mesh | Airfoil Lab's Standard mesh, 73,728 cells, far boundary open |
| Runs | ten angles, each from a fresh start; all settled, 98 to 320 steps, 32 to 84 seconds each on one RTX 3080 |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Lift at the same angle, -3 to 13 degrees | see figure | see figure | 4.18 % (mean of 9 points) | 5.00 % | agrees |
| Lift at the same angle, largest distance | see figure | see figure | +0.0419 (largest of 10 points) | for information |  |
| Drag at the same lift | see figure | see figure | 3.62 % (mean of 9 of 10 points) | 10.0 % | agrees |
| Drag at the same lift, worst point | see figure | see figure | -13.1 % (largest of 9 of 10 points) | for information |  |
| Transition, lower side, at the same lift | see figure | see figure | -0.0220 chord (largest of 5 points) | 0.0500 chord | agrees |
| Transition, upper side, at the same lift (Ncrit was fitted to it) | see figure | see figure | -0.0104 chord (largest of 4 points) | for information |  |
| Mesh check at 0 degrees: drag on 127,232 cells against 73,728 | 0.00575 | 0.00564 | -1.93 % | for information |  |
<!-- end of results -->

Limits: none was written before these runs, so the common limits of this folder apply ([list](../../README.md)).

![Lift, drag and transition](results/polar.png)

## What to keep in mind
- **The disturbance level was fitted to this tunnel.** Ncrit 5 was chosen with the panel method so that the upper side's transition fits the measured one. Agreement on the upper side is therefore no proof. Lift, drag and the lower side were not used for the choice. With Ncrit 9, the usual value for a quiet stream, transition lies 0.04 to 0.06 of the chord too far back.
- The computed lift lies 0.02 to 0.04 above the measured one at every angle. That is more than the chart's reading error at most angles, so it is a real difference.
- **Not shown here: the stall.** [Another page](../nlf0416_re4m_stall/README.md) has it, with Ncrit 9 in place of 5 and otherwise the same settings: there the largest lift is 9 % too high and comes nearly two degrees late. With Ncrit 5 the stall was not computed.
- At 12 degrees, near the stall, the computed drag is 13 % too low. At 13 degrees our lift is above the tunnel's largest, so the drag cannot be compared at the same lift; at the same angle it is 8 % too low.
- The report names a correction for the tubes of its wake rake that would raise the measured drag by up to 2 % and is not in the data. With it our drag would read up to 2 % lower against the tunnel's than it does here.
- The mesh check covers one angle. A family of four meshes is being computed.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables, compared a sample of the reference values with their source, traced a sample of our numbers to the raw files and worked out derived figures again. The corrections asked for were made the same day and have not been reviewed again.

## Repeat it
In Airfoil Lab: load [`setup/nlf0416.dat`](setup/nlf0416.dat), choose the low-speed solver, Reynolds number 4,000,000, predicted transition, Ncrit 5, and a sweep over the angles. Or, from the repository's folder:

```
julia --project=third_party/JXfoil Validation/tools/run_low_speed.jl low_speed/nlf0416_re4m my_results
```
