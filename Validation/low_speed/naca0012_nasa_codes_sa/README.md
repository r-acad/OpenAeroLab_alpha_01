# NACA 0012 against seven other programs, Spalart-Allmaras model, Re 6 million

**In one sentence:** with the Spalart-Allmaras model our low-speed solver gives lift within 0.3 % and drag within 1.5 % of the mean of seven programs at 0, 10 and 15 degrees; only the wall pressure near the nose at 15 degrees misses its limit, and that hangs on the conversion to Mach 0.15.

## What is tested
Whether the solver's second turbulence model is built in rightly. All eight programs solve the same equations, turbulent everywhere, so a difference is numerics, not physics.

## The reference
NASA's Turbulence Modeling Resource: lift and drag of CFL3D, FUN3D, NTS, JOE, SUMB, TURNS and GGNS, and the wall pressure and friction of CFL3D. Among themselves the seven differ by 1.0 to 1.3 % in lift and 1.6 to 4 % in drag. See [the sources](reference/SOURCES.md).

## Our calculation
| | |
|---|---|
| Solver | low-speed solver, incompressible, Spalart-Allmaras, turbulent everywhere |
| Mesh | 81,920 cells (448 along the section, 128 away from it) |
| Mach number | the others ran at Mach 0.15, we at zero. The lift is multiplied by 1.0114 (Prandtl and Glauert's rule), as fixed before the runs; Karman and Tsien's rule and the values as computed stand beside it. Wall pressures are converted by Karman and Tsien's rule |
| Runs | 0, 10 and 15 degrees, all settled, 134 to 244 steps, 9 to 15 minutes each on the processor |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Drag, 0 degrees | 0.00817 | 0.00825 | +1.06 % | 3.00 % | agrees |
| Drag, 10 degrees | 0.0124 | 0.0125 | +1.42 % | 3.00 % | agrees |
| Drag, 15 degrees | 0.0213 | 0.0213 | +0.200 % | 3.00 % | agrees |
| Lift, 10 degrees, converted to Mach 0.15 (Prandtl and Glauert) | 1.09 | 1.09 | +0.0479 % | 1.50 % | agrees |
| Lift, 15 degrees, converted to Mach 0.15 (Prandtl and Glauert) | 1.55 | 1.55 | -0.286 % | 1.50 % | agrees |
| Lift, 10 degrees, converted with the other rule (Karman and Tsien) | 1.09 | 1.10 | +0.901 % | for information |  |
| Lift, 15 degrees, converted with the other rule (Karman and Tsien) | 1.55 | 1.57 | +1.28 % | for information |  |
| Lift, 10 degrees, as computed (incompressible) | 1.09 | 1.08 | -1.08 % | for information |  |
| Lift, 15 degrees, as computed (incompressible) | 1.55 | 1.53 | -1.41 % | for information |  |
| Wall pressure, 0 degrees, upper side, mean distance | see figure | see figure | 0.000691 (mean of 103 points) | 0.0200 | agrees |
| Wall pressure, 10 degrees, upper side, mean distance | see figure | see figure | 0.0122 (mean of 103 points) | 0.0200 | agrees |
| Wall pressure, 10 degrees, lower side, mean distance | see figure | see figure | 0.00268 (mean of 103 points) | 0.0200 | agrees |
| Wall pressure, 15 degrees, upper side, mean distance | see figure | see figure | 0.0281 (mean of 103 points) | 0.0200 | **does not agree** |
| Wall pressure, 15 degrees, lower side, mean distance | see figure | see figure | 0.00571 (mean of 103 points) | 0.0200 | agrees |
| Wall pressure, 15 degrees, upper side, as computed (incompressible) | see figure | see figure | 0.0190 (mean of 103 points) | for information |  |
| Wall friction, 0 degrees, upper side, 0.05 to 0.95 chord | see figure | see figure | 0.409 % (mean of 91 points) | 3.00 % | agrees |
| Wall friction, 10 degrees, upper side, 0.05 to 0.95 chord | see figure | see figure | 1.51 % (mean of 91 points) | 3.00 % | agrees |
| Mesh of 127,232 cells: drag, 0 degrees | 0.00817 | 0.00823 | +0.797 % | for information |  |
| Mesh of 127,232 cells: drag, 10 degrees | 0.0124 | 0.0125 | +0.892 % | for information |  |
| Mesh of 127,232 cells: lift, 10 degrees, converted (Prandtl and Glauert) | 1.09 | 1.09 | -0.301 % | for information |  |
<!-- end of results -->

Limits: before the runs, drag within 3 % and lift within 1.5 % of the range of the seven programs. Here they are applied to the mean, which is stricter. Wall pressure and friction have the common limits of this folder ([list](../../README.md)).

![Wall pressure and friction](results/wall.png)

## What to keep in mind
- **The miss:** at 15 degrees the pressure coefficient near the nose falls below -11, and the conversion rule overstates it there. As computed, without conversion, the mean distance is 0.019 and would pass.
- **The sister page uses the other rule.** [The comparison with the SST model](../naca0012_nasa_codes_sst/README.md) judges the lift by Karman and Tsien's rule, this one by Prandtl and Glauert's; each was fixed before its own runs. By the other rule the lift at 15 degrees here reads +1.28 % in place of -0.29 %: within the 1.5 % allowed here, outside the 1 % allowed there.
- The wall friction at 15 degrees is drawn but not scored: close to the trailing edge the flow is about to separate, the friction goes through zero, and a difference in per cent means nothing.
- The check on the finer mesh was made on 10 December 2026 with the first form of the same model, before it came into the repository; it covers 0 and 10 degrees. It is not a series of similar meshes, so no mesh error can be stated.
- Airfoil Lab does not offer this model; the solver's own program does.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables, compared a sample of the reference values with their source. The corrections asked for were made the same day and have not been reviewed again.

## Repeat it
From the repository's folder (processor, 10 to 15 minutes an angle with 2 threads; with `cuda` instead of `cpu` on an NVIDIA card):

```
julia --startup-file=no Validation/low_speed/naca0012_nasa_codes_sa/setup/run_sa.jl my_results cpu standard 0 10 15
```
