# GA(W)-1 in two wind tunnels, Re 2 million

**In one sentence:** the default's lift is above that of both tunnels: up to 8 degrees by 7 % on average against NASA's (with the wall correction that its report shows but does not apply) and by 16 % against Wichita's, and at the top by 12 and 14 %; up to 8 degrees the two tunnels themselves differ by as much as 0.08 in lift.

## What is tested
A 17 % thick section with a blunt trailing edge, which two tunnels measured at nearly the same Reynolds number. The blunt edge is computed as it is, with a mesh block of its own behind it.

## The reference
NASA TN D-7428 (McGhee and Beasley, 1973, Langley) and NASA CR-2833 (Wentz, Seetharam and Fiscko, 1977, Wichita State University; the model has an aileron, here at zero). Both with grit near the nose. **They are not like for like:** NASA took the lift from pressures at mid-span and printed it without its correction for the tunnel walls. The report's figure 8 shows that correction, and we apply it: 2.2 % less lift, and an angle up to 0.2 degrees higher. Wichita used a balance, and a sister report from that tunnel applies the usual corrections. NASA's grit stood at 8 % of the chord, Wichita's at 5 %. See [the sources](reference/SOURCES.md).

## Our calculation
| | |
|---|---|
| Solver | low-speed solver, steady march, SST turbulence model, turbulent from the nose |
| Two models | the program's default, and its option against late separation (the stall correction of Griffin and others, 2026, with their constant 0.275) |
| Stream | Re 2.2 million |
| Mesh | Airfoil Lab's Standard mesh for a blunt edge, far boundary open |
| Runs | 31 December 2026 and 1 January 2027; the default settled at 0 to 18 degrees, the runs with the stall correction at -12 to 18 degrees except 16 |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Default, NASA's tunnel, wall correction applied: lift at the same angle, 0 to 8 degrees, attached flow | see figure | see figure | 7.21 % (mean of 5 points) | 5.00 % | **does not agree** |
| Default, NASA's tunnel, wall correction applied: largest lift | 1.56 | 1.75 | +12.2 % | 5.00 % | **does not agree** |
| Default, NASA's tunnel, wall correction applied: angle of the largest lift | 16.2 degrees | 18.0 degrees | +1.82 degrees | 1.50 degrees | **does not agree** |
| Default, Wichita's tunnel: lift at the same angle, 0 to 8 degrees, attached flow | see figure | see figure | 16.4 % (mean of 5 points) | 5.00 % | **does not agree** |
| Default, Wichita's tunnel: largest lift | 1.54 | 1.75 | +13.7 % | 5.00 % | **does not agree** |
| Default, Wichita's tunnel: angle of the largest lift | 16.2 degrees | 18.0 degrees | +1.80 degrees | 1.50 degrees | **does not agree** |
| With the stall correction, NASA's tunnel, wall correction applied: lift at the same angle, 0 to 8 degrees, attached flow | see figure | see figure | 1.83 % (mean of 5 points) | for information |  |
| With the stall correction, NASA's tunnel, wall correction applied: largest lift | 1.56 | 1.43 | -8.15 % | for information |  |
| With the stall correction, NASA's tunnel, wall correction applied: angle of the largest lift | 16.2 degrees | 14.0 degrees | -2.18 degrees | for information |  |
| With the stall correction, Wichita's tunnel: lift at the same angle, 0 to 8 degrees, attached flow | see figure | see figure | 8.67 % (mean of 5 points) | for information |  |
| With the stall correction, Wichita's tunnel: largest lift | 1.54 | 1.43 | -6.96 % | for information |  |
| With the stall correction, Wichita's tunnel: angle of the largest lift | 16.2 degrees | 14.0 degrees | -2.20 degrees | for information |  |
| Default, NASA's tunnel, as printed: lift at the same angle, 0 to 8 degrees, attached flow | see figure | see figure | 4.29 % (mean of 5 points) | for information |  |
| Default, NASA's tunnel, as printed: largest lift | 1.59 | 1.75 | +9.73 % | for information |  |
| Default, NASA's tunnel, as printed: angle of the largest lift | 16.0 degrees | 18.0 degrees | +2.00 degrees | for information |  |
| With the stall correction, NASA's tunnel, as printed: lift at the same angle, 0 to 8 degrees, attached flow | see figure | see figure | 3.36 % (mean of 5 points) | for information |  |
| With the stall correction, NASA's tunnel, as printed: largest lift | 1.59 | 1.43 | -10.2 % | for information |  |
| With the stall correction, NASA's tunnel, as printed: angle of the largest lift | 16.0 degrees | 14.0 degrees | -2.00 degrees | for information |  |
| With the stall correction, Wichita's tunnel: lift at -11.9 degrees (downward, ours is stronger) | -0.748 | -0.811 | -8.45 % | for information |  |
<!-- end of results -->

Limits: the common ones of this folder ([list](../../README.md)). NASA's tunnel is judged with the report's wall correction applied; the rows against the values as printed are for information. For the stall correction against Wichita's tunnel limits of 7 % in largest lift and 2.5 degrees in its angle had been written before the runs; 6.96 % is too close to the limit to be called met or missed, since the figure can only be read to 1.3 %.

![Lift against both tunnels](results/lift.png)

![The flow at 8, 14 and 18 degrees, without and with the stall correction](results/flow.png)

## What to keep in mind
- **NASA's wall correction.** The report says that it amounts to about 2 % and is not in the data. Its figure 8 gives one polar of the same model at Re 6 million without and with it. From its marks we read a factor of 0.978 for the lift (single pairs: 0.967 to 0.989) and an angle that is higher by 0.157 degrees times the lift, less 0.07; we use both at Re 2 million. Against the values as printed, the default up to 8 degrees would lie within the limit (4.3 %), its largest lift would not (+9.7 %).
- With the wall correction the two tunnels differ by 0.02 at the top and by 0.08 at 6 and 8 degrees, without it by 0.06 and 0.11. The largest lift with our stall correction is then 8 % low, not 10 %.
- **The default's largest lift is a lower bound:** the lift still rises at 18 degrees, the last angle run.
- With the stall correction the runs at 12 degrees gave 1.384 and 1.377 in two runs.
- **Not settled:** 16 degrees with the stall correction. The angle stands in [the table of results](results/loads.csv) with empty values, and nothing is compared there.
- Downward lift at -12 degrees is 8 % too strong even with the stall correction.
- Drag is not compared. Wichita measured it with a balance and corrected it for the end plates; NASA's drag at this Reynolds number has not been read yet.
- Both tunnels tripped the layer behind the nose, at 5 and 8 % of the chord; ours is turbulent from the nose. What this does to the lift was not computed.
- No mesh check for this section yet; a sweep on the Fine mesh is queued.
- An independent reviewer recomputed the largest lifts on 1 January 2027 and asked for the remark that the tunnels are not like for like.
- **Why the stall correction lowers the largest lift, and why a good number is no proof of it.** It lets the layer separate earlier. On the NACA 4412 at 13.9 degrees, where another tunnel measured the layer itself, it separates far too early, at 54 % of the chord (NASA's CFL3D with nearly the same turbulence model: 78 %, our default: 79 %), and the lift falls 18 % below the measured one. So it gets the number for a wrong reason, and stays an option, switched off by default.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables, compared a sample of the reference values with their source and worked out derived figures again. The corrections asked for were made the same day and have not been reviewed again.

## Repeat it
From the repository's folder, with an NVIDIA card (about seven minutes an angle; with the stall correction up to forty near the stall):

```
julia --project=third_party/JXfoil Validation/tools/run_low_speed.jl low_speed/gaw1_re2m my_results
```

This gives the default; for the stall correction set `lowspeed_separation = "corrected"` in [`setup/run.toml`](setup/run.toml).
