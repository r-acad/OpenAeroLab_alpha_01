# NACA 65(2)-415 with a plain flap and a rough nose, Re 2.2 million

**In one sentence:** the largest lift is a quarter too high with the app's default and 9 to 13 % too high with the option "stall correction", and the gain from the flap is 0.05 to 0.08 too large; the grains on the tunnel model's nose are not modelled.

## What is tested
A 15 % thick section whose last quarter turns down by 10 and 20 degrees, without a gap. The test asks for the largest lift and for what the flap adds to it when the nose is rough.

## The reference
Horton, Racisz and Paradiso, NACA TN 2149 (1950), low-turbulence tunnel at Langley, figure 14: lift against angle with grains of 0.011 inch on the nose.

## Our calculation
| | |
|---|---|
| Solver | low-speed solver, steady march, SST turbulence model, turbulent from the nose |
| Settings | without and with the option "stall correction" |
| Stream | Re 2.2 million, incompressible |
| Mesh | 86,016 cells, drawn together at the hinge |
| Runs | 8 to 12 angles for each flap angle in rising order, on one RTX 3080 |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Largest lift, flap 0 | 1.24 | 1.59 | +28.0 % | 7.00 % | **does not agree** |
| Its angle, flap 0 | 13.0 degrees | 16.6 degrees | +3.63 degrees | 2.50 degrees | **does not agree** |
| Largest lift, flap 10 | 1.39 | 1.81 | +30.1 % | 7.00 % | **does not agree** |
| Its angle, flap 10 | 11.5 degrees | 14.4 degrees | +2.95 degrees | 2.50 degrees | **does not agree** |
| Largest lift, flap 20 | 1.59 | 1.98 | +24.7 % | 7.00 % | **does not agree** |
| Its angle, flap 20 | 10.0 degrees | 13.2 degrees | +3.24 degrees | 2.50 degrees | **does not agree** |
| Change of the largest lift, flap 10 | 0.150 | 0.222 | +0.0718 | 0.0400 | **does not agree** |
| Change of the largest lift, flap 20 | 0.350 | 0.396 | +0.0455 | 0.0525 | agrees |
| Lift at 0 degrees, flap 0 | 0.300 | 0.321 | +0.0211 | 0.0600 | agrees |
| Lift at 0 degrees, flap 10 | 0.710 | 0.886 | +0.176 | 0.0600 | **does not agree** |
| Lift at 0 degrees, flap 20 | 0.990 | 1.06 | +0.0744 | 0.0600 | **does not agree** |
| With the stall correction, largest lift, flap 0 | 1.24 | 1.35 | +8.51 % | 7.00 % | **does not agree** |
| With the stall correction, its angle, flap 0 | 13.0 degrees | 15.0 degrees | +1.96 degrees | 2.50 degrees | agrees |
| With the stall correction, largest lift, flap 10 | 1.39 | 1.57 | +13.1 % | 7.00 % | **does not agree** |
| With the stall correction, its angle, flap 10 | 11.5 degrees | 11.4 degrees | -0.0500 degrees | 2.50 degrees | agrees |
| With the stall correction, largest lift, flap 20 | 1.59 | 1.77 | +11.5 % | 7.00 % | **does not agree** |
| With the stall correction, its angle, flap 20 | 10.0 degrees | 10.5 degrees | +0.530 degrees | 2.50 degrees | agrees |
| With the stall correction, change of the largest lift, flap 10 | 0.150 | 0.227 | +0.0771 | 0.0400 | **does not agree** |
| With the stall correction, change of the largest lift, flap 20 | 0.350 | 0.427 | +0.0768 | 0.0525 | **does not agree** |
| With the stall correction, lift at 0 degrees, flap 10 | 0.710 | 0.730 | +0.0203 | 0.0600 | agrees |
| With the stall correction, lift at 0 degrees, flap 20 | 0.990 | 1.02 | +0.0317 | 0.0600 | agrees |
<!-- end of results -->

Limits: written down on 29 December 2026 before any run on this section; the version history does not show it, only the time in our log.

![Lift with the flap at 0, 10 and 20 degrees](results/lift.png)

![Flap at 10 degrees, angle of attack 0: without and with the stall correction](results/flow.png)

## What to keep in mind
- **The grains are not modelled.** In our calculation the flow is turbulent from the nose, but the surface is smooth. Real grains thicken the layer of slowed air and lower the largest lift, so ours must come out too high. How much of the excess this explains we cannot say.
- **The excess is there without the flap too** (28 % by default). It is not caused by large flap angles.
- **Flap at 10 degrees, angle of attack 0: the default gives 0.886, the tunnel 0.71.** The computed flow stays on the flap, the real one seems to leave it. With the correction it is 0.730. With a smooth nose the same tunnel reads 0.92.
- With the correction the run at 10 degrees of flap and 10 degrees of angle did not settle; it is marked and not used. Without flap no run at 0 degrees was made with the correction.
- The flow picture was made on the app's own mesh, where the lift is 0.895 and 0.737 instead of 0.886 and 0.730.
- No sweep was repeated on a finer mesh. At an angle of attack of 0 the app's own standard mesh gives lifts within 1 % of these, and its fine mesh at 10 degrees of flap 0.885.
- The runs were made with a state of the solver that is not in the version history. The public program now also turns the flap by itself; its outline is the same.
- An independent reviewer recomputed the comparison.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables, compared a sample of the reference values with their source and traced a sample of our numbers to the raw files.

## Repeat it
From the repository's folder, on a computer with an NVIDIA card:

```
julia --startup-file=no --threads=2 --project=third_party/JXfoil Validation/controls_and_flaps/gaw1_aileron20/setup/run_control.jl controls_and_flaps/naca65415_flap25_rough my_results run flap20
```

The other sweeps are named in [`setup/run.toml`](setup/run.toml); the outlines as computed are beside it.
