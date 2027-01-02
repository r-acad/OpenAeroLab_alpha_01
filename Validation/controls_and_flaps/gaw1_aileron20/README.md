# GA(W)-1 with a 20 % aileron, Re 2.2 million

**In one sentence:** with the option "stall correction" the largest lift is 5.5 to 7.3 % too low with the aileron between 10 degrees up and 20 down, where the change the aileron makes is right within 0.013, and about 16 % too low with it 20 degrees up; with the app's default the largest lift is 9 to 14 % too high.

## What is tested
A 17 % thick section whose last fifth turns up or down. The test asks how much largest lift the aileron adds or takes away, and where the lift stops rising.

## The reference
Wentz, Seetharam and Fiscko, NASA CR-2833 (1977), university tunnel at Wichita, figure 2(a): lift against angle, gap sealed, grit on the nose. As a second witness for the aileron at rest: McGhee and Beasley, NASA TN D-7428 (1973), the same section in NASA's own tunnel.

## Our calculation
| | |
|---|---|
| Solver | low-speed solver, steady march, SST turbulence model, turbulent from the nose |
| Settings | the app's default, and the same with the option "stall correction" |
| Stream | Re 2.2 million, incompressible |
| Mesh | the app's standard mesh: 207,168 cells with the aileron at rest, 256,320 with it turned |
| Runs | angles in rising order by steps of 2 degrees through the app, on one RTX 3080 |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Largest lift, aileron 0 (still rising at the last angle: at least) | 1.54 | 1.75 | +13.7 % | 7.00 % | **does not agree** |
| Its angle, aileron 0 (at least) | 16.2 degrees | 18.0 degrees | +1.80 degrees | for information |  |
| Largest lift, aileron 20 | 1.91 | 2.07 | +8.56 % | 7.00 % | **does not agree** |
| Its angle, aileron 20 | 14.2 degrees | 15.3 degrees | +1.19 degrees | 2.50 degrees | agrees |
| Change of the largest lift, aileron 20 (one top not reached) | 0.368 | 0.321 | -0.0469 | for information |  |
| Lift at 0 degrees, aileron 0 | 0.374 | 0.453 | +0.0792 | 0.0600 | **does not agree** |
| Lift at 0 degrees, aileron 20 | 0.966 | 0.990 | +0.0235 | 0.100 | agrees |
| With the stall correction, largest lift, aileron -20 (still rising at the last angle: at least) | 1.05 | 0.887 | -15.8 % | 7.00 % | **does not agree** |
| With the stall correction, its angle, aileron -20 (at least) | 18.3 degrees | 18.0 degrees | -0.270 degrees | for information |  |
| With the stall correction, largest lift, aileron -10 | 1.29 | 1.20 | -7.28 % | 7.00 % | **does not agree** |
| With the stall correction, its angle, aileron -10 | 16.1 degrees | 15.6 degrees | -0.500 degrees | 2.50 degrees | agrees |
| With the stall correction, largest lift, aileron 0 (too close to the limit of 7 % to decide) | 1.54 | 1.43 | -6.96 % | for information |  |
| With the stall correction, its angle, aileron 0 | 16.2 degrees | 14.0 degrees | -2.20 degrees | 2.50 degrees | agrees |
| With the stall correction, largest lift, aileron 10 | 1.74 | 1.64 | -5.49 % | 7.00 % | agrees |
| With the stall correction, its angle, aileron 10 | 16.3 degrees | 13.4 degrees | -2.94 degrees | 2.50 degrees | **does not agree** |
| With the stall correction, largest lift, aileron 20 | 1.91 | 1.79 | -5.82 % | 7.00 % | agrees |
| With the stall correction, its angle, aileron 20 | 14.2 degrees | 11.9 degrees | -2.24 degrees | 2.50 degrees | agrees |
| With the stall correction, change of the largest lift, aileron -20 (one top not reached) | -0.485 | -0.544 | -0.0590 | for information |  |
| With the stall correction, change of the largest lift, aileron -10 | -0.245 | -0.232 | +0.0130 | 0.0400 | agrees |
| With the stall correction, change of the largest lift, aileron 10 | 0.202 | 0.214 | +0.0116 | 0.0400 | agrees |
| With the stall correction, change of the largest lift, aileron 20 | 0.368 | 0.364 | -0.00400 | 0.0552 | agrees |
| With the stall correction, lift at 0 degrees, aileron -20 | -0.487 | -0.468 | +0.0185 | 0.100 | agrees |
| With the stall correction, lift at 0 degrees, aileron -10 | -0.168 | -0.150 | +0.0181 | 0.0600 | agrees |
| With the stall correction, lift at 0 degrees, aileron 0 | 0.374 | 0.426 | +0.0521 | 0.0600 | agrees |
| With the stall correction, lift at 0 degrees, aileron 10 | 0.691 | 0.720 | +0.0288 | 0.0600 | agrees |
| With the stall correction, lift at 0 degrees, aileron 20 | 0.966 | 0.958 | -0.00803 | 0.100 | agrees |
| With the stall correction, lift at 0 degrees gained from aileron -10 to +10 | 0.859 | 0.870 | +1.25 % | 10.0 % | agrees |
| With the stall correction, lift at -11.86 degrees, aileron 0 | -0.748 | -0.811 | -8.45 % | 7.00 % | **does not agree** |
| With the stall correction, lift at -11.73 degrees, aileron -20 | -1.28 | -1.41 | -9.49 % | 7.00 % | **does not agree** |
| Largest lift, aileron 0, against NASA's own tunnel (at least) | 1.59 | 1.75 | +9.73 % | for information |  |
| The same, with the wall correction of NASA's report | 1.56 | 1.75 | +12.2 % | for information |  |
| With the stall correction, largest lift, aileron 0, against NASA's own tunnel | 1.59 | 1.43 | -10.2 % | for information |  |
| The same, with the wall correction of NASA's report | 1.56 | 1.43 | -8.15 % | for information |  |
<!-- end of results -->

Limits: written down on 30 December 2026 before the runs; the version history shows it.

![Lift of the section with the aileron at three angles, and its largest lift](results/lift.png)

![Aileron 20 degrees down, with the stall correction](results/flow.png)

## What to keep in mind
- **The correction is off unless asked for.** What a user gets by default is on the unsafe side: at least 13.7 % too much largest lift with the aileron at rest (the lift still rises at our last angle, 18 degrees), 8.6 % with it 20 degrees down, and the gain is then too small. At an angle of 0 the default gives 0.08 too much lift with the aileron at rest.
- **Aileron at rest, with the correction: -6.96 % against a limit of 7 % is no pass.** The tunnel's curve is read to 1.3 %, 16 degrees does not settle, and two settled runs at 12 degrees differ by 0.5 %. We do not judge this line.
- With the aileron 20 degrees up the lift still rises at 18 degrees; it is 15.8 % below the tunnel there. With the aileron 10 degrees up it misses the limit narrowly, by 0.3 %.
- With the correction the lift stops rising 2 to 3 degrees too early for the aileron at rest and down.
- **Pulling downwards, the section is too strong even with the correction:** 8 to 9 % at -11.8 degrees. The safe side holds only for upward lift.
- **The default was run only with the aileron at rest and 20 degrees down.** The other three angles are still to be run with it.
- Five angles did not settle, all with the correction: 16 degrees at rest, 18 with the aileron 10 down, 16 and 18 with it 20 down, 20 with it 20 up. They stand in `results/loads.csv` with empty loads.
- We had allowed 900 seconds an angle. That was not enough at several angles; the limit was raised to 1800 and for a few to 5400 seconds after the first runs.
- **The two tunnels disagree by up to 0.11 in lift below the stall, as much as the errors judged here.** They are not quite alike: NASA's values are printed without a correction for the walls, its grit sits at 8 % of the chord instead of 5, and its lift comes from pressures, not from a balance. NASA's report shows the correction in one polar: 2.2 % less lift, and an angle up to 0.2 degrees higher. With it the tunnels still differ by up to 0.08; our default is then at least 12 % above NASA's largest lift instead of 10, and with the stall correction we are 8 % below it instead of 10. No judged row uses NASA's values.
- There is no check with a finer mesh.
- The drag of the report comes from a balance with a correction for the end plates; we do not compare it.
- The stall correction was published by others and keeps its published constants. We chose it on other sections.
- An independent reviewer recomputed the comparison; the points above on the safe side, the two tunnels and the aileron at rest are corrections the review asked for.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables, compared a sample of the reference values with their source and traced a sample of our numbers to the raw files. The corrections asked for were made the same day and have not been reviewed again.

## Repeat it
From the repository's folder, on a computer with an NVIDIA card:

```
julia --startup-file=no --threads=2 --project=third_party/JXfoil Validation/controls_and_flaps/gaw1_aileron20/setup/run_control.jl controls_and_flaps/gaw1_aileron20 my_results run neutral
```

The other sweeps are named in [`setup/run.toml`](setup/run.toml). In the app: load `setup/gaw1.dat`, add a control with its hinge at 0.80 of the chord, halfway up, and ask for the low-speed solver.
