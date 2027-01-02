# Shock tube on the 39-direction lattice (3D card solver)

**In one sentence:** the 39-direction lattice of the three-dimensional card solver does not reproduce Sod's shock tube: the temperature hardly moves, the shock runs a fifth too slowly, and with the solver's default lowest density the thin side of the tube is not even thin.

## What is tested
For supersonic flow this solver has a second lattice with 39 directions and an equation for the temperature. A tube with dense gas on the left and thin gas on the right is opened at time 0. A shock, a contact face and an expansion run through it, and each has an exact speed and height. A solver that is to be used above the speed of sound must pass this.

## The reference
The exact solution for Sod's starting states. See [the sources](reference/SOURCES.md).

## Our calculation
| | |
|---|---|
| Solver | three-dimensional card solver, 39 directions, entropic collision, temperature with feedback, one cell size |
| Tube | 144 cells, 48 cells to the unit of length, the two states meet in the middle |
| States | density 1, temperature 1 left; 0.125 and 0.8 right; both at rest |
| Read | after 24 steps (time 0.41), before anything from the ends reaches the part that is compared. The errors are means over the middle part, 1.05 times the shock's path plus 0.1 to each side. That takes in some undisturbed gas on the left: between the true ends of the waves they are 8 % in density, 36 % in speed and 13 % in pressure with the low floor |

The two runs differ in one setting, `macro_density_floor`, the lowest density the program lets through. Its default, 0.42, is higher than the density on the right of this tube.

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Density, mean error over the largest value, low floor, after 24 steps | 0 % | 5.75 % | +5.75 % | 2.00 % | **does not agree** |
| Speed, the same | 0 % | 25.1 % | +25.1 % | 2.00 % | **does not agree** |
| Pressure, the same | 0 % | 9.69 % | +9.69 % | 2.00 % | **does not agree** |
| Place of the shock, tube lengths | 0 | -0.0470 | -0.0470 | 0.0100 | **does not agree** |
| **Default floor 0.42**: density | 0 % | 15.1 % | +15.1 % | 2.00 % | **does not agree** |
| **Default floor 0.42**: speed | 0 % | 34.2 % | +34.2 % | 2.00 % | **does not agree** |
| Temperature, low floor, after 24 steps | 0 % | 12.6 % | +12.6 % | for information |  |
<!-- end of results -->

Limits: written before the runs.

![Density and temperature in the tube](results/tube.png)

## What to keep in mind
- The rise at the right end of the picture comes in from the end of the tube, which this solver fills with its free stream (density 1). It has not yet reached the part that is compared.
- **The temperature stays near 1 everywhere**, where it should fall to 0.71 behind the expansion and rise to 1.14 behind the shock. Ahead of the shock, where nothing has happened yet, it reads 1.00 instead of the 0.80 we started it with: the starting temperature is lost within the first steps. The cause was not searched for.
- Without the temperature the rest follows: the shock moves at 1.40 instead of 1.75, the gas behind it at 0.59 instead of 0.93, and the pressure jumps at the contact face, where it should not.
- **With the default setting the program lifts the thin side from 0.125 to 0.43** and says nothing. Any flow with a density below 0.42 of the free stream is changed in this way, for example in the wake of a supersonic body.
- Our first run had the two states meeting in the wrong place, because the place is counted from another origin than we had thought; it was thrown away and the run repeated.
- A file that the program names step 20 holds the state after 24 steps, because it works in groups of 8. An older reading of ours (June 2026) fitted the time instead and is replaced by this page.
- No run with other cells, other collision settings or the shifted lattice was made. This solver is not to be used for shocks in this state; the [finite volume solver](../thermal_shock_tubes/README.md) passes the same test.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables, compared a sample of the reference values with their source, traced a sample of our numbers to the raw files, worked out derived figures again and read the set-up. The corrections asked for were made the same day and have not been reviewed again.

## Repeat it
See [`setup/how_to_run.md`](setup/how_to_run.md).
