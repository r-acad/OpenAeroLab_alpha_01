# NACA 63(3)-618, Re 1.5 million

**In one sentence:** the lift up to 8 degrees is within 4 %, but the drag there is a quarter too low and the largest lift 12 % too high; the optional stall correction makes the largest lift 7 % too low and the drag near the stall up to three times the measured one.

## What is tested
A thick cambered section whose measured lift stays flat at 1.42 from 10.5 to 18.6 degrees: the separated region grows while the lift does not fall.

## The reference
Wind-tunnel tests by Alber and others at the Technical University of Berlin (Wind Energy Science, 2022), smooth surface: lift from a balance, drag from a wake rake. See [the sources](reference/SOURCES.md).

## Our calculation
| | |
|---|---|
| Solver | low-speed solver, steady march, SST turbulence model, transition predicted from growing waves and laminar separation |
| Two models | the program's default, and its option against late separation (the stall correction of Griffin and others, 2026, with their constant 0.275) |
| Stream | Re 1.5 million; disturbance level Ncrit 9, the program's default |
| Mesh | Airfoil Lab's Standard mesh, 73,728 cells, sharp trailing edge, far boundary open |
| Runs | 4 to 17 degrees, 28 December 2026; the default settled at all 11 angles, the correction at all but 10 degrees |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Default: lift at the same angle, 4 to 8 degrees, attached flow | see figure | see figure | 3.09 % (mean of 3 points) | 5.00 % | agrees |
| Default: lift at the same angle, worst up to the measured stall at 10.5 degrees | see figure | see figure | +4.01 % (largest of 4 points) | for information |  |
| Default: largest lift | 1.42 | 1.60 | +12.3 % | 5.00 % | **does not agree** |
| Default: angle of the largest lift | 10.5 degrees | 15.0 degrees | +4.51 degrees | 1.50 degrees | **does not agree** |
| Default: drag at the same lift, 4 to 8 degrees, attached flow | see figure | see figure | 24.1 % (mean of 3 points) | 10.0 % | **does not agree** |
| Default: drag at the same lift, worst point of the polar | see figure | see figure | -29.6 % (largest of 3 of 9 points) | for information |  |
| With the stall correction: lift at the same angle, 4 to 8 degrees, attached flow | see figure | see figure | 1.49 % (mean of 3 points) | for information |  |
| With the stall correction: lift at the same angle, worst up to the measured stall at 10.5 degrees | see figure | see figure | -2.79 % (largest of 3 of 4 points) | for information |  |
| With the stall correction: largest lift | 1.42 | 1.32 | -7.28 % | for information |  |
| With the stall correction: angle of the largest lift | 10.5 degrees | 12.0 degrees | +1.51 degrees | for information |  |
| With the stall correction: drag at the same lift, 4 to 8 degrees, attached flow | see figure | see figure | 14.6 % (mean of 3 points) | for information |  |
| With the stall correction: drag at the same lift, worst point of the polar | see figure | see figure | +193 % (largest of 5 points) | for information |  |
| Default with Ncrit 5: drag at the same lift, 4 to 8 degrees, attached flow | see figure | see figure | 9.33 % (mean of 3 points) | for information |  |
| Stall correction with Ncrit 5: drag at the same lift, 4 to 8 degrees, attached flow | see figure | see figure | 26.2 % (mean of 3 points) | for information |  |
| Stall correction with Ncrit 5: largest lift | 1.42 | 1.28 | -9.75 % | for information |  |
| Stall correction: largest settled lift on 127,232 cells against 73,728 | 1.32 | 1.32 | -0.265 % | for information |  |
<!-- end of results -->

Limits: the common ones of this folder ([list](../../README.md)), set after the runs; only the default is judged by them. The rule written before the runs asked another question, whether the correction should become the default. The answer was no: on a finer mesh it missed one of the conditions.

![Lift and drag](results/polar.png)

![The flow at 8, 12 and 16 degrees, without and with the correction](results/flow.png)

## What to keep in mind
- **The tunnel is not a quiet one.** Its disturbances are given as up to 0.3 %, ten times those of the Delft and Langley tunnels; the authors' own calculations use Ncrit 5. With Ncrit 5 our drag error at 4, 6 and 8 degrees falls from 24 % to 9 %. With the correction and Ncrit 5 the flow separates too early at 8 degrees already, with 56 % too much drag there.
- NACA's own tunnel gives this section a largest lift of only about 1.40 at twice the Reynolds number (NACA Report 824, page 173), so the measured level is certain to about 2 %.
- The angle of the largest lift means little on a flat top. We take 10.5 degrees, where the lift stops rising and where table 6 of the paper puts the largest lift. The highest single point, 1.424, lies at 12.5 degrees; counted from there the default is still 2.5 degrees late, past the limit. On [the page of the S805](../s805_re1m/README.md) we take the highest point, because its report names that one.
- The paper calls its drag valid only up to the stall at 10.5 degrees.
- One of the default's points (10 degrees) rests on a transition place away from the one the method itself asks for. The small step between 11 and 12 degrees in the default's curve comes with a jump of the lower side's transition.
- The model in the tunnel had an edge 0.17 % of the chord thick; ours is closed to a point.
- Mesh: on 127,232 cells the corrected largest lift is 1.3157 against 1.3192 (-0.3 %). The default was not yet run on that mesh; a sweep is queued.
- Today's public version lets the correction act only over the section, not behind its trailing edge. On the S814 and the NACA 4412 that raises the corrected largest lift by 0.2 % and 0.5 %; the values here are from before that change.
- **Points without a partner.** The drag can only be compared where the tunnel has the same lift. Ours is higher than the last point of its drag curve (lift 1.42) at 10, 11, 12, 13, 14 and 15 degrees (default), so the table counts these angles as missing.
- **Not settled:** 10 degrees (correction); 11 degrees (correction, finer mesh). These angles stand in [the table of results](results/loads.csv) with empty values, and nothing is compared there.
- **Why the stall correction lowers the largest lift, and why a good number is no proof of it.** It lets the layer separate earlier. On the NACA 4412 at 13.9 degrees, where another tunnel measured the layer itself, it separates far too early, at 54 % of the chord (NASA's CFL3D with nearly the same turbulence model: 78 %, our default: 79 %), and the lift falls 18 % below the measured one. So it gets the number for a wrong reason, and stays an option, switched off by default.
- An independent reviewer read the stored runs again and confirmed the largest lifts.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables, compared a sample of the reference values with their source and traced a sample of our numbers to the raw files. The corrections asked for were made the same day and have not been reviewed again.

## Repeat it
From the repository's folder, with an NVIDIA card (one to two minutes an angle, up to five near the stall):

```
julia --project=third_party/JXfoil Validation/tools/run_low_speed.jl low_speed/naca633618_re1_5m my_results
```

This gives the default. For the correction set `lowspeed_separation = "corrected"` in [`setup/run.toml`](setup/run.toml). In Airfoil Lab: load [`setup/naca633618.dat`](setup/naca633618.dat), choose the low-speed solver, the Reynolds number, predicted transition, Ncrit 9. Like the app, our runs started from a flow on a coarser mesh, but some near the stall from the angle before; there a few thousandths in lift may differ.
