# NLF(1)-0416 at the stall, Re 4 million

**In one sentence:** with its default setting the low-speed solver puts the largest lift of this section 9 % too high and nearly two degrees late; with the optional stall correction it is 5 % too low and one degree early.

## What is tested
The stall of a section made for long laminar flow. Below the stall the same section is the subject of [another page](../nlf0416_re4m/README.md), with the disturbance level fitted to this tunnel; here everything is left at the program's default.

## The reference
Wind-tunnel tests by Somers, NASA TP-1861 (1981), smooth surface: lift and drag from figure 11(d), transition from figure 9(d) (microphone on the pressure holes). See [the sources](reference/SOURCES.md).

## Our calculation
| | |
|---|---|
| Solver | low-speed solver, steady march, SST turbulence model, transition predicted from growing waves and laminar separation |
| Two models | the program's default, and its option against late separation (the stall correction of Griffin and others, 2026, with their constant 0.275) |
| Stream | Re 4.0 million; disturbance level Ncrit 9, the program's default |
| Mesh | Airfoil Lab's Standard mesh, 73,728 cells, sharp trailing edge, far boundary open |
| Runs | 4 to 18 degrees, 28 December 2026; the default settled at all 12 angles, the correction at 4 to 13 degrees but not at 14 |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Default: lift at the same angle, 4 to 8 degrees, attached flow | see figure | see figure | 4.86 % (mean of 3 points) | 5.00 % | agrees |
| Default: lift at the same angle, worst up to the measured stall at 14.2 degrees | see figure | see figure | +5.46 % (largest of 8 points) | for information |  |
| Default: largest lift | 1.77 | 1.92 | +8.91 % | 5.00 % | **does not agree** |
| Default: angle of the largest lift | 14.2 degrees | 16.0 degrees | +1.75 degrees | 1.50 degrees | **does not agree** |
| Default: drag at the same lift, 4 to 8 degrees, attached flow | see figure | see figure | 11.6 % (mean of 3 points) | 10.0 % | **does not agree** |
| Default: drag at the same lift, whole polar up to the largest lift | see figure | see figure | 13.9 % (mean of 6 of 10 points) | for information |  |
| Default: drag at the same lift, worst point of the polar | see figure | see figure | -22.1 % (largest of 6 of 10 points) | for information |  |
| Default: transition, lower side, at the same lift, largest distance | see figure | see figure | +0.0383 chord (largest of 6 of 10 points) | 0.0500 chord | agrees |
| Default: transition, lower side, at the same lift, mean distance | see figure | see figure | 0.0225 chord (mean of 6 of 10 points) | for information |  |
| With the stall correction: lift at the same angle, 4 to 8 degrees, attached flow | see figure | see figure | 3.36 % (mean of 3 points) | for information |  |
| With the stall correction: lift at the same angle, worst up to the measured stall at 14.2 degrees | see figure | see figure | +4.36 % (largest of 7 of 8 points) | for information |  |
| With the stall correction: largest lift | 1.77 | 1.68 | -4.69 % | for information |  |
| With the stall correction: angle of the largest lift | 14.2 degrees | 13.0 degrees | -1.25 degrees | for information |  |
| With the stall correction: drag at the same lift, 4 to 8 degrees, attached flow | see figure | see figure | 9.91 % (mean of 3 points) | for information |  |
| With the stall correction: drag at the same lift, worst point of the polar | see figure | see figure | +26.4 % (largest of 7 points) | for information |  |
| Default with Ncrit 5: drag at the same lift, 4 to 8 degrees, attached flow | see figure | see figure | 3.46 % (mean of 3 points) | for information |  |
| Stall correction with Ncrit 5: drag at the same lift, 4 to 8 degrees, attached flow | see figure | see figure | 1.98 % (mean of 3 points) | for information |  |
<!-- end of results -->

Limits: the common ones of this folder ([list](../../README.md)), set after the runs; only the default is judged by them. The rule written before the runs asked another question, whether the correction should become the default. The answer was no: on a finer mesh it missed one of the conditions.

![Lift and drag](results/polar.png)

![Place of transition](results/transition.png)

![The flow at 10, 12 and 13 degrees, without and with the correction](results/flow.png)

## What to keep in mind
- **The corrected largest lift is its last angle that settled.** At 13 degrees the lift is 1.684; at 14 degrees it kept wandering between 1.41 and 1.67. The true top of the corrected model is therefore not closed in from above.
- **The drag depends on the disturbance level.** With Ncrit 9 the default's drag is 12 % too low at 4, 6 and 8 degrees, with Ncrit 5, which suits this tunnel, 3 %. Both are in the table.
- The report names a correction for the tubes of its wake rake that would raise the measured drag by up to 2 % and is not in the data. With it our drag would read up to 2 % lower still.
- The report gives no transition on the upper side above a lift of 0.67, below our lowest angle here. Only the lower side can be compared. The holes stand 0.05 of the chord apart, which is the uncertainty of each measured place.
- With a rough nose the measured largest lift is the same (1.769 at 14.3 degrees). Ours, turbulent from the nose in runs of 27 December, was 1.929 with the default (+9 %) and 1.603 with the correction (-9 %).
- No mesh check of the default on this section yet; a sweep on the Fine mesh (127,232 cells) is queued. On the NACA 4412 and the NACA 63(3)-618 the corrected largest lift moved by 1.1 % and 0.3 % on that mesh.
- Today's public version lets the correction act only over the section, not behind its trailing edge. On the S814 and the NACA 4412 that raises the corrected largest lift by 0.2 % and 0.5 %; the values here are from before that change.
- **Points without a partner.** The drag and the place of transition can only be compared where the tunnel has the same lift. Ours is higher than the last point of its drag curve (lift 1.77) at 13, 14, 15 and 16 degrees (default), so the table counts these angles as missing.
- **Not settled:** 14 degrees (correction). These angles stand in [the table of results](results/loads.csv) with empty values, and nothing is compared there.
- **Not a blind test of the correction.** Its largest lift on this section was known when the rules of the comparison were written on 27 December 2026, and its authors used this section in their own paper.
- **Why the stall correction lowers the largest lift, and why a good number is no proof of it.** It lets the layer separate earlier. On the NACA 4412 at 13.9 degrees, where another tunnel measured the layer itself, it separates far too early, at 54 % of the chord (NASA's CFL3D with nearly the same turbulence model: 78 %, our default: 79 %), and the lift falls 18 % below the measured one. So it gets the number for a wrong reason, and stays an option, switched off by default.
- An independent reviewer read the stored runs again and confirmed the largest lifts.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables, compared a sample of the reference values with their source and traced a sample of our numbers to the raw files.

## Repeat it
From the repository's folder, with an NVIDIA card (one to two minutes an angle, up to five near the stall):

```
julia --project=third_party/JXfoil Validation/tools/run_low_speed.jl low_speed/nlf0416_re4m_stall my_results
```

This gives the default. For the correction set `lowspeed_separation = "corrected"` in [`setup/run.toml`](setup/run.toml). In Airfoil Lab: load [`setup/nlf0416.dat`](setup/nlf0416.dat), choose the low-speed solver, the Reynolds number, predicted transition, Ncrit 9. Like the app, our runs started from a flow on a coarser mesh, but some near the stall from the angle before; there a few thousandths in lift may differ.
