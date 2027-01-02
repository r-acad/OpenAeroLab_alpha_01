# NACA 0009 with a plain flap, Re 1.34 million

**In one sentence:** the lift at 0 degrees is right within 5 % with 20 degrees of flap, but 19 % too high with 30, and the largest lift is 26 to 48 % too high; the measurement itself is a poor judge of the largest lift.

## What is tested
A thin symmetric section whose last quarter turns down by 20 and 30 degrees, without a gap. Thin sections stall from the nose, which is hard to compute.

## The reference
Spearman, NACA TN 1517 (1948), figure 3, 4 by 6 foot tunnel at Langley: lift at 0 degrees and largest lift, gap sealed, smooth model.

## Our calculation
| | |
|---|---|
| Solver | low-speed solver, steady march, SST turbulence model, transition predicted (Ncrit 4, for a turbulent tunnel) |
| Settings | without and with the option "stall correction" |
| Stream | Re 1.34 million, incompressible |
| Mesh | 81,920 cells, drawn together at the hinge |
| Runs | angles in rising order, on one RTX 3080 |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Largest lift, flap 0 (still rising at the last angle: at least) | 0.920 | 1.36 | +48.3 % | for information |  |
| Its angle, flap 0 (at least) | 10.0 degrees | 15.0 degrees | +5.00 degrees | for information |  |
| Largest lift, flap 20 | 1.25 | 1.76 | +41.1 % | 7.00 % | **does not agree** |
| Its angle, flap 20 | 10.0 degrees | 12.8 degrees | +2.85 degrees | for information |  |
| Change of the largest lift, flap 20 (one top not reached) | 0.330 | 0.400 | +0.0697 | for information |  |
| Lift at 0 degrees, flap 20 | 0.800 | 0.802 | +0.281 % | 10.0 % | agrees |
| Lift at 0 degrees, flap 30 | 0.840 | 1.00 | +19.3 % | 10.0 % | **does not agree** |
| With the stall correction, largest lift, flap 0 (still rising at the last angle: at least) | 0.920 | 1.16 | +26.6 % | for information |  |
| With the stall correction, its angle, flap 0 (at least) | 10.0 degrees | 13.0 degrees | +3.00 degrees | for information |  |
| With the stall correction, largest lift, flap 20 (still rising at the last angle: at least) | 1.25 | 1.57 | +25.9 % | for information |  |
| With the stall correction, its angle, flap 20 (at least) | 10.0 degrees | 11.0 degrees | +1.00 degrees | for information |  |
| With the stall correction, change of the largest lift, flap 20 (one top not reached) | 0.330 | 0.409 | +0.0794 | for information |  |
| With the stall correction, lift at 0 degrees, flap 20 | 0.800 | 0.761 | -4.84 % | 10.0 % | agrees |
| With the stall correction, cells at the hinge halved, flap 20: lift, worst angle | see figure | see figure | -0.902 % (largest of 8 of 9 points) | 2.00 % | agrees |
<!-- end of results -->

Limits: written down on 28 and 29 December 2026; that they came before the results is shown only by the time in our log, not by the version history.

![Lift with the flap at 0, 20 and 30 degrees; the tunnel's largest lift is a single point](results/lift.png)

## What to keep in mind
- **This tunnel is a poor judge of the largest lift.** Its own value for the section without flap is 0.92 upwards and -1.10 downwards, although the section is symmetric. NASA's low-turbulence tunnel measured about 1.25 on a smooth model at Re 3 million (NACA Report 824, read by eye). Against that ours, at least 1.36, is still too high by 9 % or more.
- **With 30 degrees of flap the solver gives no usable largest lift.** Without the correction only the run at 0 degrees settled; with it none did.
- Several largest lifts are lower bounds, because the next angle did not settle or was not run. They are judged only where the lower bound is already outside the limit.
- Ncrit 4 is an assumption for that tunnel. It was not adjusted.
- **Mesh check:** for 20 degrees of flap with the correction, cells half as long at the hinge change the lift by less than 1 % at every settled angle. At 11 degrees the run with the finer cells did not settle, hence eight of nine points. The whole mesh was not refined.
- The runs were made with a state of the solver that is not in the version history.
- An independent reviewer recomputed the comparison.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables, compared a sample of the reference values with their source and traced a sample of our numbers to the raw files. The corrections asked for were made the same day and have not been reviewed again.

## Repeat it
From the repository's folder, on a computer with an NVIDIA card:

```
julia --startup-file=no --threads=2 --project=third_party/JXfoil Validation/controls_and_flaps/gaw1_aileron20/setup/run_control.jl controls_and_flaps/naca0009_flap25 my_results run flap20
```

The other sweeps are named in [`setup/run.toml`](setup/run.toml); the outlines as computed are beside it.
