# NACA 65(2)-415 with a plain flap and a smooth nose, Re 2.2 million

**In one sentence:** with the option "stall correction" the largest lift is right within 3.2 % at all three flap angles, but with 15 degrees of flap the lift at 0 degrees is 13 % too low; with the app's default the largest lift is at least 14 to 16 % too high.

## What is tested
A 15 % thick laminar section whose last quarter turns down by 10 and 15 degrees, without a gap. The place where the flow turns turbulent is part of the calculation.

## The reference
Horton, Racisz and Paradiso, NACA TN 2149 (1950), low-turbulence tunnel at Langley, figure 13: lift against angle, smooth surface.

## Our calculation
| | |
|---|---|
| Solver | low-speed solver, steady march, SST turbulence model, transition predicted (Ncrit 9) |
| Settings | without and with the option "stall correction" |
| Stream | Re 2.2 million, incompressible |
| Mesh | 86,016 cells, drawn together at the hinge |
| Runs | angles in rising order, on one RTX 3080 |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Largest lift, flap 0 (still rising at the last angle: at least) | 1.40 | 1.60 | +14.4 % | 7.00 % | **does not agree** |
| Its angle, flap 0 (at least) | 15.0 degrees | 15.0 degrees | 0 degrees | for information |  |
| Largest lift, flap 10 (still rising at the last angle: at least) | 1.57 | 1.81 | +15.5 % | 7.00 % | **does not agree** |
| Its angle, flap 10 (at least) | 13.5 degrees | 13.0 degrees | -0.500 degrees | for information |  |
| Largest lift, flap 15 (still rising at the last angle: at least) | 1.67 | 1.94 | +15.9 % | 7.00 % | **does not agree** |
| Its angle, flap 15 (at least) | 14.0 degrees | 13.0 degrees | -1.00 degrees | for information |  |
| Change of the largest lift, flap 10 (one top not reached) | 0.170 | 0.211 | +0.0409 | for information |  |
| Change of the largest lift, flap 15 (one top not reached) | 0.270 | 0.334 | +0.0643 | for information |  |
| Lift at 0 degrees, flap 0 | 0.360 | 0.362 | +0.00170 | 0.0600 | agrees |
| Lift at 0 degrees, flap 10 | 0.920 | 1.04 | +0.120 | 0.0600 | **does not agree** |
| Lift at 0 degrees, flap 15 | 1.15 | 1.27 | +0.123 | 0.0600 | **does not agree** |
| With the stall correction, largest lift, flap 0 | 1.40 | 1.39 | -0.600 % | 7.00 % | agrees |
| With the stall correction, its angle, flap 0 | 15.0 degrees | 15.0 degrees | 0 degrees | 2.50 degrees | agrees |
| With the stall correction, largest lift, flap 10 | 1.57 | 1.62 | +3.24 % | 7.00 % | agrees |
| With the stall correction, its angle, flap 10 | 13.5 degrees | 11.1 degrees | -2.44 degrees | 2.50 degrees | agrees |
| With the stall correction, largest lift, flap 15 | 1.67 | 1.72 | +3.23 % | 7.00 % | agrees |
| With the stall correction, its angle, flap 15 | 14.0 degrees | 10.8 degrees | -3.21 degrees | 2.50 degrees | **does not agree** |
| With the stall correction, change of the largest lift, flap 10 | 0.170 | 0.229 | +0.0592 | 0.0400 | **does not agree** |
| With the stall correction, change of the largest lift, flap 15 | 0.270 | 0.333 | +0.0625 | 0.0405 | **does not agree** |
| With the stall correction, lift at 0 degrees, flap 0 | 0.360 | 0.356 | -0.00382 | 0.0600 | agrees |
| With the stall correction, lift at 0 degrees, flap 10 | 0.920 | 0.991 | +0.0709 | 0.0600 | **does not agree** |
| With the stall correction, lift at 0 degrees, flap 15 | 1.15 | 0.997 | -0.153 | 0.0600 | **does not agree** |
<!-- end of results -->

Limits: written down on 30 December 2026 before the runs; the version history shows it.

![Lift with the flap at 0, 10 and 15 degrees](results/lift.png)

![Air speed with the stall correction, flap at 0 and 10 degrees](results/flow.png)

## What to keep in mind
- **The correction is off unless asked for.** Without it the lift still rises at the last angle that settled, at every flap angle, so the excess of 14 to 16 % is a lower bound.
- **The correction has a price at low angles.** With 15 degrees of flap the computed flow leaves the flap already at an angle of attack of 0: lift 0.997 against 1.15. Without the correction it is 1.273, 11 % too high.
- **The gain from the flap is 0.06 too large:** 0.23 and 0.33 with the correction, against 0.17 and 0.27 in the tunnel. Our limit was 0.04. The tunnel's values are read to 0.02 each, so part of it may be reading.
- With the flap turned, the largest lift comes 2 to 3 degrees too early with the correction. With 15 degrees of flap the computed lift is almost flat from 11 to 13 degrees and 14 did not settle, so the place of its top is uncertain.
- **The stall comes suddenly in the calculation:** without flap the lift falls from 1.39 at 15 degrees to 0.69 at 16. The tunnel's lift falls gently, to 1.28 at 18 degrees. Such a stalled flow is not steady, and our value after the fall means little.
- The transition limit Ncrit 9 is the usual one for a quiet stream; it was not adjusted.
- There is no check with a finer mesh.
- An independent reviewer recomputed the comparison.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables, compared a sample of the reference values with their source and traced a sample of our numbers to the raw files.

## Repeat it
From the repository's folder, on a computer with an NVIDIA card:

```
julia --startup-file=no --threads=2 --project=third_party/JXfoil Validation/controls_and_flaps/gaw1_aileron20/setup/run_control.jl controls_and_flaps/naca65415_flap25_smooth my_results run flap15_corrected
```

The other sweeps are named in [`setup/run.toml`](setup/run.toml); the outlines as computed are beside it.
