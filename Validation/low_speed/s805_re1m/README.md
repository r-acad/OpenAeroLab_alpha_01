# S805, 13.5 % thick wind-turbine section, Re 1 million

**In one sentence:** in a very quiet tunnel, with nothing fitted, the low-speed solver finds the place of transition within 0.025 of the chord on both sides, and, up to 8 degrees, the lift within 5 % and the drag within 5 % on average; its largest lift is 14 % too high, and 2 % too low with the optional stall correction.

## What is tested
Natural transition on both sides at a moderate Reynolds number, and a flat top: the measured lift stays between 1.17 and 1.19 from 11 to 14 degrees.

## The reference
Wind-tunnel tests by Somers in the low-turbulence tunnel at Delft, NREL/SR-440-6917 (1997), smooth surface: lift, drag, and transition from a microphone probe moved along the surface. See [the sources](reference/SOURCES.md).

## Our calculation
| | |
|---|---|
| Solver | low-speed solver, steady march, SST turbulence model, transition predicted from growing waves and laminar separation |
| Two models | the program's default, and its option against late separation (the stall correction of Griffin and others, 2026, with their constant 0.275) |
| Stream | Re 1.0 million; disturbance level Ncrit 9, the program's default |
| Mesh | Airfoil Lab's Standard mesh, 73,728 cells, sharp trailing edge, far boundary open |
| Runs | 4 to 17 degrees, 28 December 2026; all 22 settled |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Default: lift at the same angle, 4 to 8 degrees, attached flow | see figure | see figure | 2.13 % (mean of 3 points) | 5.00 % | agrees |
| Default: lift at the same angle, worst up to the measured stall at 14.2 degrees | see figure | see figure | +15.5 % (largest of 8 points) | for information |  |
| Default: largest lift | 1.19 | 1.36 | +14.4 % | 5.00 % | **does not agree** |
| Default: angle of the largest lift | 14.2 degrees | 13.0 degrees | -1.20 degrees | 1.50 degrees | agrees |
| Default: drag at the same lift, 4 to 8 degrees, attached flow | see figure | see figure | 4.95 % (mean of 3 points) | 10.0 % | agrees |
| Default: drag at the same lift, worst point of the polar | see figure | see figure | -11.3 % (largest of 3 of 7 points) | for information |  |
| Default: transition, upper side, at the same lift, largest distance | see figure | see figure | -0.0249 chord (largest of 3 of 7 points) | 0.0500 chord | agrees |
| Default: transition, upper side, at the same lift, mean distance | see figure | see figure | 0.0162 chord (mean of 3 of 7 points) | for information |  |
| Default: transition, lower side, at the same lift, largest distance | see figure | see figure | -0.00739 chord (largest of 3 of 7 points) | 0.0500 chord | agrees |
| Default: transition, lower side, at the same lift, mean distance | see figure | see figure | 0.00430 chord (mean of 3 of 7 points) | for information |  |
| With the stall correction: lift at the same angle, 4 to 8 degrees, attached flow | see figure | see figure | 3.87 % (mean of 3 points) | for information |  |
| With the stall correction: lift at the same angle, worst up to the measured stall at 14.2 degrees | see figure | see figure | -5.61 % (largest of 8 points) | for information |  |
| With the stall correction: largest lift | 1.19 | 1.17 | -1.59 % | for information |  |
| With the stall correction: angle of the largest lift | 14.2 degrees | 14.0 degrees | -0.200 degrees | for information |  |
| With the stall correction: drag at the same lift, 4 to 8 degrees, attached flow | see figure | see figure | 3.85 % (mean of 3 points) | for information |  |
| With the stall correction: drag at the same lift, worst point of the polar | see figure | see figure | +72.9 % (largest of 6 of 8 points) | for information |  |
<!-- end of results -->

Limits: the common ones of this folder ([list](../../README.md)), set after the runs; only the default is judged by them. The rule written before the runs asked another question, whether the correction should become the default. The answer was no: on a finer mesh it missed one of the conditions.

![Lift and drag](results/polar.png)

![Place of transition](results/transition.png)

![The flow at 8, 14 and 17 degrees, without and with the correction](results/flow.png)

## What to keep in mind
- This is the cleanest test of the transition prediction in this folder: the tunnel's disturbances are 0.02 to 0.04 %, and Ncrit 9 is simply the default.
- Transition in the report is the place where the flow comes back to the wall behind a laminar bubble, not where it leaves it.
- **The angle of the largest lift means little on a flat top.** From 11 to 14 degrees the measured lift changes by little more than 1 %. We take 14.2 degrees, the highest point, which the report's text names too. On [the page of the NACA 63(3)-618](../naca633618_re1_5m/README.md), also flat, the source names the beginning of the flat part, and we take that. By that rule the S805 would count from about 11 degrees, and our 13.0 degrees would be nearly 2 degrees late, past the limit.
- The default's lift is above the measured largest from 10 degrees on, so its drag can only be compared up to 8 degrees.
- With the correction the drag near the top is far too high: +73 % at the worst point, where the measured polar ends. The report also says that the wake was wider than its rake at high angles and the drag was extended by hand.
- One corrected point (11 degrees) rests on a transition place away from the one the method itself asks for.
- No mesh check of the default on this section yet; a sweep on the Fine mesh (127,232 cells) is queued. On the NACA 4412 and the NACA 63(3)-618 the corrected largest lift moved by 1.1 % and 0.3 % on that mesh.
- Today's public version lets the correction act only over the section, not behind its trailing edge. On the S814 and the NACA 4412 that raises the corrected largest lift by 0.2 % and 0.5 %; the values here are from before that change.
- **Points without a partner.** The drag and the place of transition can only be compared where the tunnel has the same lift. Ours is higher than the last point of its drag curve (lift 1.14) at 10, 11, 12 and 13 degrees (default); 13 and 14 degrees (correction), so the table counts these angles as missing.
- **Why the stall correction lowers the largest lift, and why a good number is no proof of it.** It lets the layer separate earlier. On the NACA 4412 at 13.9 degrees, where another tunnel measured the layer itself, it separates far too early, at 54 % of the chord (NASA's CFL3D with nearly the same turbulence model: 78 %, our default: 79 %), and the lift falls 18 % below the measured one. So it gets the number for a wrong reason, and stays an option, switched off by default.
- An independent reviewer read the stored runs again and confirmed the largest lifts.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables, compared a sample of the reference values with their source and traced a sample of our numbers to the raw files. The corrections asked for were made the same day and have not been reviewed again.

## Repeat it
From the repository's folder, with an NVIDIA card (one to two minutes an angle, up to five near the stall):

```
julia --project=third_party/JXfoil Validation/tools/run_low_speed.jl low_speed/s805_re1m my_results
```

This gives the default. For the correction set `lowspeed_separation = "corrected"` in [`setup/run.toml`](setup/run.toml). In Airfoil Lab: load [`setup/s805.dat`](setup/s805.dat), choose the low-speed solver, the Reynolds number, predicted transition, Ncrit 9. Like the app, our runs started from a flow on a coarser mesh, but some near the stall from the angle before; there a few thousandths in lift may differ.
