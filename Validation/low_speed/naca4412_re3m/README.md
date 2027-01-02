# NACA 4412 up to the stall, Re 3 million

**In one sentence:** with its default setting the low-speed solver gives this section 8 % too much lift and a quarter too little drag at moderate angles, and a largest lift 21 % too high, four degrees late; the optional stall correction brings the largest lift within 1 %, but for a wrong reason.

## What is tested
A cambered section, 12 % thick, whose flow leaves the wall slowly from the trailing edge forwards. The turbulence model has to say when that begins, and the largest lift depends on it.

## The reference
NACA Report 824 (1945): lift and drag in Langley's low-turbulence tunnel, smooth surface, read from the page image. See [the sources](reference/SOURCES.md).

## Our calculation
| | |
|---|---|
| Solver | low-speed solver, steady march, SST turbulence model, transition predicted from growing waves and laminar separation |
| Two models | the program's default, and its option against late separation (the stall correction of Griffin and others, 2026, with their constant 0.275) |
| Stream | Re 3.0 million; disturbance level Ncrit 9, the program's default |
| Mesh | Airfoil Lab's Standard mesh, 73,728 cells, sharp trailing edge, far boundary open |
| Runs | 4 to 18 degrees, default and correction, 28 December 2026; all 24 settled, in 40 seconds to 4 minutes each on one RTX 3080 |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Default: lift at the same angle, 4 to 8 degrees, attached flow | see figure | see figure | 7.85 % (mean of 3 points) | 5.00 % | **does not agree** |
| Default: lift at the same angle, worst up to the measured stall at 13.2 degrees | see figure | see figure | +11.1 % (largest of 7 points) | for information |  |
| Default: largest lift | 1.52 | 1.85 | +21.5 % | 5.00 % | **does not agree** |
| Default: angle of the largest lift | 13.2 degrees | 17.0 degrees | +3.85 degrees | 1.50 degrees | **does not agree** |
| Default: drag at the same lift, 4 to 8 degrees, attached flow | see figure | see figure | 24.5 % (mean of 3 points) | 10.0 % | **does not agree** |
| Default: drag at the same lift, worst point of the polar | see figure | see figure | -27.8 % (largest of 3 of 11 points) | for information |  |
| With the stall correction: lift at the same angle, 4 to 8 degrees, attached flow | see figure | see figure | 4.91 % (mean of 3 points) | for information |  |
| With the stall correction: lift at the same angle, worst up to the measured stall at 13.2 degrees | see figure | see figure | +7.46 % (largest of 7 points) | for information |  |
| With the stall correction: largest lift | 1.52 | 1.51 | -0.938 % | for information |  |
| With the stall correction: angle of the largest lift | 13.2 degrees | 14.0 degrees | +0.850 degrees | for information |  |
| With the stall correction: drag at the same lift, 4 to 8 degrees, attached flow | see figure | see figure | 18.5 % (mean of 3 points) | for information |  |
| With the stall correction: drag at the same lift, worst point of the polar | see figure | see figure | -19.6 % (largest of 5 of 8 points) | for information |  |
| Default with Ncrit 5: drag at the same lift, 4 to 8 degrees, attached flow | see figure | see figure | 12.7 % (mean of 3 points) | for information |  |
| Stall correction with Ncrit 5: drag at the same lift, 4 to 8 degrees, attached flow | see figure | see figure | 5.06 % (mean of 3 points) | for information |  |
| Stall correction: largest settled lift on 127,232 cells against 73,728 | 1.51 | 1.49 | -1.13 % | for information |  |
<!-- end of results -->

Limits: the common ones of this folder ([list](../../README.md)), set after the runs; only the default is judged by them. The rule written before the runs asked another question, whether the correction should become the default. The answer was no: on a finer mesh it missed one of the conditions.

![Lift and drag](results/polar.png)

![The flow at 12, 14 and 17 degrees, without and with the correction](results/flow.png)

## What to keep in mind
- **The tunnel's level is itself in doubt.** Coles and Wadcock measured a lift of 1.67 on the same section at 13.9 degrees and half the Reynolds number, both sides tripped: a tenth more than this tunnel's largest lift. There our default is 1 % low and the correction 18 % low. Against the higher level the default's error would be about 10 %, not 21 %.
- **Much of the missing drag is the place of transition.** With an earlier transition (Ncrit 5, which suits this tunnel's drag better) the default's drag error at 4, 6 and 8 degrees falls from 25 % to 13 %. Ncrit 5 was chosen with a panel method from the measured drag, so these rows are for information. What is left at 8 degrees (-23 %) is not transition.
- The measured points are few: 1.8, 7.6, 9.6, 11.75 degrees and so on. Between 1.8 and 7.6 degrees we compare with a straight line, and the drag rises steeply between two points at a lift of 1.03 and 1.17.
- The corrected lift at 14 degrees depends on where the run starts: 1.506 or 1.531 in two runs, 1.506 or 1.524 with the transition point held. The flow has two answers there. The table uses the lower one.
- Mesh: on 127,232 cells the corrected flow settles at 13 degrees with a lift of 1.489, 1.1 % below the Standard mesh's largest; at 14 degrees it does not settle. The default was not yet run on that mesh; a sweep is queued.
- Today's public version lets the correction act only over the section, not behind its trailing edge. On the S814 and the NACA 4412 that raises the corrected largest lift by 0.2 % and 0.5 %; the values here are from before that change.
- **Points without a partner.** The drag can only be compared where the tunnel has the same lift. Ours is higher than the last point of its drag curve (lift 1.43) at 10, 11, 12, 13, 14, 15, 16 and 17 degrees (default); 12, 13 and 14 degrees (correction), so the table counts these angles as missing.
- **Not settled:** 14 degrees (correction, finer mesh). These angles stand in [the table of results](results/loads.csv) with empty values, and nothing is compared there.
- **Not a blind test of the correction.** Its largest lift on this section was known when the rules of the comparison were written on 27 December 2026.
- **Why the stall correction lowers the largest lift, and why a good number is no proof of it.** It lets the layer separate earlier. On this section at 13.9 degrees, where another tunnel measured the layer itself, it separates far too early, at 54 % of the chord (NASA's CFL3D with nearly the same turbulence model: 78 %, our default: 79 %), and the lift falls 18 % below the measured one. So it gets the number for a wrong reason, and stays an option, switched off by default.
- An independent reviewer read the stored runs again and confirmed the largest lifts.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables, compared a sample of the reference values with their source and traced a sample of our numbers to the raw files.

## Repeat it
From the repository's folder, with an NVIDIA card (one to two minutes an angle, up to five near the stall):

```
julia --project=third_party/JXfoil Validation/tools/run_low_speed.jl low_speed/naca4412_re3m my_results
```

This gives the default. For the correction set `lowspeed_separation = "corrected"` in [`setup/run.toml`](setup/run.toml). In Airfoil Lab: load [`setup/naca4412.dat`](setup/naca4412.dat), choose the low-speed solver, the Reynolds number, predicted transition, Ncrit 9. Like the app, our runs started from a flow on a coarser mesh, but some near the stall from the angle before; there a few thousandths in lift may differ.
