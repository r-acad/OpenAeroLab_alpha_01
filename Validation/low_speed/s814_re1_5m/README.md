# S814, 24 % thick wind-turbine section, Re 1.5 million

**In one sentence:** with its default setting the low-speed solver puts the largest lift of this thick section 22 % too high and four degrees late; the optional stall correction brings it to 3 % below the measured one, at the right angle.

## What is tested
A thick section for the inner part of a wind-turbine blade. Its flow leaves the wall slowly from the trailing edge, from about 8 degrees on, and the place of transition on the upper side then jumps forwards.

## The reference
Wind-tunnel tests by Somers in the low-turbulence tunnel at Delft, NREL/SR-440-6919 (1997), smooth surface: lift, drag, and transition from infrared pictures. See [the sources](reference/SOURCES.md).

## Our calculation
| | |
|---|---|
| Solver | low-speed solver, steady march, SST turbulence model, transition predicted from growing waves and laminar separation |
| Two models | the program's default, and its option against late separation (the stall correction of Griffin and others, 2026, with their constant 0.275) |
| Stream | Re 1.5 million; disturbance level Ncrit 9, the program's default |
| Mesh | Airfoil Lab's Standard mesh, 73,728 cells, sharp trailing edge, far boundary open |
| Runs | 4 to 17 degrees, 28 December 2026; the default settled at 4 to 15 degrees, the correction at all angles but 13 |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Default: lift at the same angle, 4 to 8 degrees, attached flow | see figure | see figure | 3.70 % (mean of 3 points) | 5.00 % | agrees |
| Default: lift at the same angle, worst up to the measured stall at 10.8 degrees | see figure | see figure | +9.53 % (largest of 4 points) | for information |  |
| Default: largest lift | 1.32 | 1.61 | +22.0 % | 5.00 % | **does not agree** |
| Default: angle of the largest lift | 10.8 degrees | 15.0 degrees | +4.24 degrees | 1.50 degrees | **does not agree** |
| Default: drag at the same lift, 4 to 8 degrees, attached flow | see figure | see figure | 12.6 % (mean of 3 points) | 10.0 % | **does not agree** |
| Default: drag at the same lift, worst point of the polar | see figure | see figure | -29.3 % (largest of 3 of 9 points) | for information |  |
| Default: transition, upper side, at the same lift, largest distance | see figure | see figure | +0.0680 chord (largest of 3 of 9 points) | 0.0500 chord | **does not agree** |
| Default: transition, upper side, at the same lift, mean distance | see figure | see figure | 0.0307 chord (mean of 3 of 9 points) | for information |  |
| Default: transition, lower side, at the same lift, largest distance | see figure | see figure | -0.0240 chord (largest of 3 of 9 points) | 0.0500 chord | agrees |
| Default: transition, lower side, at the same lift, mean distance | see figure | see figure | 0.0175 chord (mean of 3 of 9 points) | for information |  |
| With the stall correction: lift at the same angle, 4 to 8 degrees, attached flow | see figure | see figure | 1.55 % (mean of 3 points) | for information |  |
| With the stall correction: lift at the same angle, worst up to the measured stall at 10.8 degrees | see figure | see figure | -2.29 % (largest of 4 points) | for information |  |
| With the stall correction: largest lift | 1.32 | 1.29 | -2.62 % | for information |  |
| With the stall correction: angle of the largest lift | 10.8 degrees | 11.0 degrees | +0.240 degrees | for information |  |
| With the stall correction: drag at the same lift, 4 to 8 degrees, attached flow | see figure | see figure | 7.67 % (mean of 3 points) | for information |  |
| With the stall correction: drag at the same lift, worst point of the polar | see figure | see figure | +68.1 % (largest of 5 points) | for information |  |
<!-- end of results -->

Limits: the common ones of this folder ([list](../../README.md)), set after the runs; only the default is judged by them. The rule written before the runs asked another question, whether the correction should become the default. The answer was no: on a finer mesh it missed one of the conditions.

![Lift and drag](results/polar.png)

![Place of transition](results/transition.png)

![The flow at 8, 11 and 14 degrees, without and with the correction](results/flow.png)

## What to keep in mind
- **The one miss in transition is a matter of a steep curve.** At 8 degrees our lift is 1.288; near that lift the measured place runs from 0.275 of the chord (lift 1.240) over 0.165 (1.276) to 0.110 (1.309). At 4 and 6 degrees ours is 0.01 and 0.02 ahead of the measured one.
- Transition in the report is the place where the flow comes back to the wall behind a laminar bubble, not where it leaves it. Ours is the place where we switch the turbulence on.
- At 8 degrees the default has 29 % too little drag at the same lift, because its lift is already too high.
- Two of the default's points (11 and 15 degrees) rest on a transition place away from the one the method itself asks for. The largest lift at 15 degrees is one of them; at 14 degrees, which is not, it is the same to 0.001.
- The tests with grit strips are not compared: the report says that the grains thickened the layer so much that they lowered the lift.
- No mesh check of the default on this section yet; a sweep on the Fine mesh (127,232 cells) is queued. On the NACA 4412 and the NACA 63(3)-618 the corrected largest lift moved by 1.1 % and 0.3 % on that mesh.
- Today's public version lets the correction act only over the section, not behind its trailing edge. On the S814 and the NACA 4412 that raises the corrected largest lift by 0.2 % and 0.5 %; the values here are from before that change.
- **Points without a partner.** The drag and the place of transition can only be compared where the tunnel has the same lift. Ours is higher than the last point of its drag curve (lift 1.32) at 10, 11, 12, 13, 14 and 15 degrees (default), so the table counts these angles as missing.
- **Not settled:** 16 degrees (default); 13 degrees (correction). These angles stand in [the table of results](results/loads.csv) with empty values, and nothing is compared there.
- **Not a blind test of the correction.** Its authors used this section in their own paper.
- **Why the stall correction lowers the largest lift, and why a good number is no proof of it.** It lets the layer separate earlier. On the NACA 4412 at 13.9 degrees, where another tunnel measured the layer itself, it separates far too early, at 54 % of the chord (NASA's CFL3D with nearly the same turbulence model: 78 %, our default: 79 %), and the lift falls 18 % below the measured one. So it gets the number for a wrong reason, and stays an option, switched off by default.
- An independent reviewer read the stored runs again and confirmed the largest lifts.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables, compared a sample of the reference values with their source and traced a sample of our numbers to the raw files.

## Repeat it
From the repository's folder, with an NVIDIA card (one to two minutes an angle, up to five near the stall):

```
julia --project=third_party/JXfoil Validation/tools/run_low_speed.jl low_speed/s814_re1_5m my_results
```

This gives the default. For the correction set `lowspeed_separation = "corrected"` in [`setup/run.toml`](setup/run.toml). In Airfoil Lab: load [`setup/s814.dat`](setup/s814.dat), choose the low-speed solver, the Reynolds number, predicted transition, Ncrit 9. Like the app, our runs started from a flow on a coarser mesh, but some near the stall from the angle before; there a few thousandths in lift may differ.
