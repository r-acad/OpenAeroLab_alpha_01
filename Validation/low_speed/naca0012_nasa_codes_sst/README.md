# NACA 0012 against three other programs, SST model, Re 6 million

**In one sentence:** with nearly the same turbulence model, our low-speed solver gives the drag of NASA's comparison case within 2.3 % of the mean of three established programs at 0, 10 and 15 degrees, and the wall pressure and friction of NASA's CFL3D almost line on line; the lift is within 0.8 % at 10 degrees and 1.4 % at 15, where our limit was 1 %.

## What is tested
Whether the equations are solved rightly. All four programs use the SST model, turbulent everywhere, but not quite the same form: ours is the one of 2003, NASA's results use the older one (SSTm), and NASA calls the variations "relatively minor". So a difference is mainly one of numerics; how much the form of the model adds was not tested. This says nothing about how well the model describes a wind tunnel.

## The reference
NASA's Turbulence Modeling Resource publishes this case for checking programs: CFL3D, FUN3D and NTS on the same mesh of 897 x 257 points. They differ among themselves by up to 0.7 % in lift and 4 % in drag. See [the sources](reference/SOURCES.md).

## Our calculation
| | |
|---|---|
| Solver | low-speed solver, incompressible, SST, turbulent everywhere |
| Stream | Re 6 million; free-stream turbulence as in NASA's runs |
| Mesh | three meshes of 63,200, 127,232 and 254,466 cells, outer boundary 30 chords away with a vortex correction. The finest counts |
| Mach number | the others ran at Mach 0.15, we at zero. Our wall pressures are converted to Mach 0.15 by Karman and Tsien's rule, chosen before the runs; the table also gives Prandtl and Glauert's rule and the values as computed |
| Runs | all settled |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Drag, 0 degrees | 0.00809 | 0.00810 | +0.210 % | 3.00 % | agrees |
| Drag, 10 degrees | 0.0125 | 0.0124 | -0.846 % | 3.00 % | agrees |
| Drag, 15 degrees | 0.0223 | 0.0218 | -2.26 % | 3.00 % | agrees |
| Lift, 10 degrees, converted to Mach 0.15 (Karman and Tsien) | 1.08 | 1.09 | +0.761 % | 1.00 % | agrees |
| Lift, 15 degrees, converted to Mach 0.15 (Karman and Tsien) | 1.51 | 1.53 | +1.43 % | 1.00 % | **does not agree** |
| Lift, 10 degrees, converted with the other rule (Prandtl and Glauert) | 1.08 | 1.08 | -0.0871 % | for information |  |
| Lift, 15 degrees, converted with the other rule (Prandtl and Glauert) | 1.51 | 1.51 | -0.112 % | for information |  |
| Lift, 10 degrees, as computed (incompressible) | 1.08 | 1.07 | -1.22 % | for information |  |
| Lift, 15 degrees, as computed (incompressible) | 1.51 | 1.49 | -1.24 % | for information |  |
| Wall pressure, 0 degrees, upper side, mean distance | see figure | see figure | 0.000362 (mean of 103 points) | 0.0200 | agrees |
| Wall pressure, 10 degrees, upper side, mean distance | see figure | see figure | 0.0105 (mean of 103 points) | 0.0200 | agrees |
| Wall pressure, 10 degrees, lower side, mean distance | see figure | see figure | 0.00187 (mean of 103 points) | 0.0200 | agrees |
| Wall pressure, 10 degrees, upper side, as computed (incompressible) | see figure | see figure | 0.0133 (mean of 103 points) | for information |  |
| Wall friction, 0 degrees, upper side, 0.05 to 0.95 chord | see figure | see figure | 0.220 % (mean of 91 points) | 3.00 % | agrees |
| Wall friction, 10 degrees, upper side, 0.05 to 0.95 chord | see figure | see figure | 1.13 % (mean of 91 points) | 3.00 % | agrees |
| Mesh of 127,232 cells: drag, 10 degrees | 0.0125 | 0.0125 | +0.0346 % | for information |  |
| Mesh of 127,232 cells: drag, 15 degrees | 0.0223 | 0.0219 | -1.71 % | for information |  |
| Mesh of 63,200 cells: drag, 10 degrees | 0.0125 | 0.0128 | +2.55 % | for information |  |
| Mesh of 63,200 cells: drag, 15 degrees | 0.0223 | 0.0224 | +0.364 % | for information |  |
| The app as it comes, Standard mesh (73,728 cells): drag, 0 degrees | 0.00809 | 0.00781 | -3.47 % | for information |  |
| The app as it comes, Standard mesh (73,728 cells): drag, 10 degrees | 0.0125 | 0.0120 | -4.00 % | for information |  |
| The app as it comes, Standard mesh (73,728 cells): drag, 15 degrees | 0.0223 | 0.0210 | -5.88 % | for information |  |
| The app as it comes, Standard mesh (73,728 cells): lift, 10 degrees, converted (Karman and Tsien) | 1.08 | 1.10 | +1.49 % | for information |  |
| The app as it comes, Standard mesh (73,728 cells): lift, 15 degrees, converted (Karman and Tsien) | 1.51 | 1.55 | +2.40 % | for information |  |
| The app as it comes, Standard mesh (73,728 cells): wall pressure, 15 degrees, upper side, mean distance | see figure | see figure | 0.0413 (mean of 103 points) | for information |  |
| The app as it comes, Standard mesh (73,728 cells): wall pressure, 15 degrees, lower side, mean distance | see figure | see figure | 0.0105 (mean of 103 points) | for information |  |
<!-- end of results -->

Limits: lift 1 % and drag 3 % were written before the runs. Wall pressure and friction have the common limits of this folder ([list](../../README.md)).

![Wall pressure and friction at 10 degrees](results/wall.png)

## What to keep in mind
- **The one miss hangs on the Mach number conversion.** At 15 degrees the lift is 1.4 % too high with Karman and Tsien's rule, 0.1 % too low with Prandtl and Glauert's, and 1.2 % too low without any. Close to the nose the speed is more than three times that of the stream, where no simple rule is exact. A run at Mach 0.15 would decide it; this solver cannot do one.
- **The sister page uses the other rule.** [The comparison with the Spalart-Allmaras model](../naca0012_nasa_codes_sa/README.md) judges the lift by Prandtl and Glauert's rule, this one by Karman and Tsien's; each was fixed before its own runs. By the other rule the lift at 15 degrees here reads -0.11 % in place of +1.43 % and would meet the limit.
- A part of the 1.4 % may also come from the form of the model.
- From the coarse to the finest mesh the drag falls by 1 % at 0 degrees, 3.3 % at 10 and 2.6 % at 15.
- **What the app gives as it comes** stands in the rows "The app as it comes": its Standard mesh of 73,728 cells and its own free-stream turbulence, run on 1 January 2027. The drag is 3 to 6 % low and the lift 1.5 to 2.4 % high. The mesh and the stream both differ from the runs judged here, so this is the price of the quick setting, not an error of the equations.
- Loads and wall values come from two series of runs, in October and December 2026, with development versions of the solver. At 0 and 10 degrees on the same 127,232 cells they agree within 0.04 % in lift and drag. The October runs' wall files at 15 degrees no longer exist.
- An earlier reading of the October runs, with one run at 15 degrees that had not settled, is superseded by this one.
- An independent reviewer recomputed the October loads.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables, compared a sample of the reference values with their source and traced a sample of our numbers to the raw files. The corrections asked for were made the same day and have not been reviewed again.

## Repeat it
From the repository's folder (graphics card, about 10 minutes):

```
julia --project=third_party/JXfoil Validation/tools/run_low_speed.jl low_speed/naca0012_nasa_codes_sst my_results
```
This uses the app's Fine mesh, which is the middle one of the three.
