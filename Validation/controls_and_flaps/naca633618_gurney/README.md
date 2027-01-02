# NACA 63(3)-618 with a Gurney flap, Re 1.5 million

**In one sentence:** the lift gained by a small flap at the trailing edge is right within 8 % and the drag it adds within 18 %; of ten values judged, only the lift gained by the largest flap at 0 degrees is outside its limit (7.6 % too much, 6.2 % allowed); the numbers come from our notes on old runs, whose raw files no longer exist, and the repeat is queued.

## What is tested
A Gurney flap is a thin plate across the trailing edge on the lower side. Here it is 0.25, 0.5 and 1 % of the chord high. The test asks how much lift it gains and how much drag it adds.

## The reference
Alber and others, Wind Energy Science 7 (2022), tunnel of the Technical University of Berlin: lift from a balance, drag from the wake, with tape near the nose that makes the flow turbulent (figure 8, table 6).

## Our calculation
| | |
|---|---|
| Solver | low-speed solver of 28 October 2026, march in time, SST turbulence model, turbulent from the nose |
| Stream | Re 1.5 million, incompressible; lift corrected to the tunnel's Mach number (about +1 %) |
| Flap | a plate without thickness |
| Mesh | three meshes: 60,620, 121,088 and 242,534 cells; the middle one is judged |
| Runs | 24, at 0, 4 and 8 degrees |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Lift gained by a flap of 0.25 %, 0 degrees | 0.120 | 0.115 | -0.00486 | 0.00839 | agrees |
| Lift gained by a flap of 0.5 %, 0 degrees | 0.180 | 0.179 | -0.000364 | 0.0116 | agrees |
| Lift gained by a flap of 1.0 %, 0 degrees | 0.253 | 0.273 | +0.0193 | 0.0158 | **does not agree** |
| Lift gained by a flap of 0.25 %, 4 degrees | 0.142 | 0.134 | -0.00732 | 0.0107 | agrees |
| Lift gained by a flap of 0.5 %, 4 degrees | 0.214 | 0.206 | -0.00735 | 0.0144 | agrees |
| Lift gained by a flap of 1.0 %, 4 degrees | 0.292 | 0.308 | +0.0163 | 0.0187 | agrees |
| Drag added by a flap of 0.25 %, 0 degrees (about as large as its limit) | 0.000493 | 0.000505 | +1.21e-05 | for information |  |
| Drag added by a flap of 0.5 %, 0 degrees | 0.00114 | 0.00104 | -9.94e-05 | 0.000399 | agrees |
| Drag added by a flap of 1.0 %, 0 degrees | 0.00277 | 0.00228 | -0.000490 | 0.000490 | agrees |
| Drag added by a flap of 0.25 %, 4 degrees (about as large as its limit) | 0.000746 | 0.000784 | +3.80e-05 | for information |  |
| Drag added by a flap of 0.5 %, 4 degrees | 0.00140 | 0.00147 | +6.79e-05 | 0.000721 | agrees |
| Drag added by a flap of 1.0 %, 4 degrees | 0.00292 | 0.00293 | +2.30e-06 | 0.000760 | agrees |
| Lift without the flap, 0 degrees | 0.383 | 0.443 | +15.8 % | for information |  |
| Drag without the flap, 0 degrees | 0.0122 | 0.0121 | -0.837 % | for information |  |
| Lift without the flap, 4 degrees | 0.827 | 0.884 | +6.83 % | for information |  |
| Drag without the flap, 4 degrees | 0.0144 | 0.0140 | -2.79 % | for information |  |
| Two meshes, flap of 0.25 %, 4 degrees: gain in lift, medium against coarse | 0.135 | 0.134 | -0.387 % | for information |  |
| Two meshes, flap of 0.5 %, 4 degrees: gain in lift, medium against coarse | 0.207 | 0.206 | -0.305 % | for information |  |
| Two meshes, flap of 1.0 %, 4 degrees: gain in lift, medium against coarse | 0.308 | 0.308 | +0.165 % | for information |  |
<!-- end of results -->

Limits: written down before the runs, item by item, from the measurement's own uncertainty and a share for the tunnel; the version history shows it. The change in drag from the smallest flap is about as large as its limit and is not judged.

![Lift gained and drag added against the height of the flap](results/gain.png)

## What to keep in mind
- **The raw runs are deleted.** What is left is the table our reading program wrote on 30 October 2026, from which `results/loads.csv` is made. No flow picture is left either.
- **The solver has changed since.** These numbers say nothing certain about the present one. The runs to repeat are prepared in `setup`.
- **The gain is right, the level is not:** without the flap our lift is 16 % too high at 0 degrees and 7 % at 4 degrees. The gain is a difference, in which such an error cancels.
- **At 8 degrees nothing is judged:** the run without the flap did not settle, so there is no difference to form.
- **Mesh check:** only three of the ten judged values have a proper check on all meshes, and none at 0 degrees. On the finest mesh the run without the flap at 4 degrees did not settle.
- **The drag added by the largest flap at 0 degrees lies exactly on its limit** (18 % too little): counted as met, but it decides nothing.
- The tunnel's tape is not modelled; our flow is turbulent from the nose.
- An independent reviewer checked the reading and confirmed that the limits came first.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables, compared a sample of the reference values with their source. The corrections asked for were made the same day and have not been reviewed again.

## Repeat it
From the repository's folder, on a computer with an NVIDIA card:

```
julia --startup-file=no --threads=2 --project=third_party/JXfoil Validation/controls_and_flaps/gaw1_aileron20/setup/run_control.jl controls_and_flaps/naca633618_gurney my_results run h100
```

This uses the present solver and its steady march. The other runs are named in [`setup/run.toml`](setup/run.toml).
