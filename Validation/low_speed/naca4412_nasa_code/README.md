# NACA 4412 near the stall, against NASA's code

**In one sentence:** with nearly the same turbulence model, turbulent from the nose as theirs, our solver gives the lift of NASA's two programs within 0.5 % and CFL3D's place of separation (79 against 78 % of the chord), wall pressure and friction within the limits; its drag is 1.9 % below CFL3D's and 4.6 % below FUN3D's, where 2 % is allowed.

## What is tested
Flow that has begun to leave the surface near the trailing edge, a hard case for any program. All three programs use the SST turbulence model, but not quite the same form: ours is the one of 2003, NASA's results use the older one (SSTm). NASA calls the variations "relatively minor". So a difference comes mainly from the program, the mesh or the set-up; how much the form of the model adds was not tested.

## The reference
Results published by NASA's Turbulence Modeling Resource: CFL3D and FUN3D on 897 by 257 points, turbulent everywhere, Mach 0.09. NASA says of this case that it does not converge readily to a steady state, and calls its results representative, not the truth. See [the sources](reference/SOURCES.md).

## Our calculation
| | |
|---|---|
| Solver | low-speed solver, steady march, SST turbulence model |
| Stream | 13.87 degrees, Re 1.52 million, incompressible; turbulence 1 % with an eddy viscosity of 10 times the fluid's (the program's default; NASA: 0.086 % and 0.009 times) |
| Transition | turbulent from the nose, as NASA's; a second run is laminar over the first 1 % of the chord on both sides |
| Mesh | Airfoil Lab's Standard mesh, 73,728 cells, sharp trailing edge, far boundary open |
| Runs | 27 December 2026, settled after 174 and 171 steps, about one minute each on one RTX 3080 |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Turbulent from the nose, as NASA's: place where the upper side separates | 0.776 chord | 0.788 chord | +0.0118 chord | 0.0300 chord | agrees |
| Turbulent from the nose, as NASA's: lift against CFL3D | 1.62 | 1.62 | +0.433 % | 3.00 % | agrees |
| Turbulent from the nose, as NASA's: lift against FUN3D | 1.61 | 1.62 | +0.495 % | 3.00 % | agrees |
| Turbulent from the nose, as NASA's: drag against CFL3D | 0.0311 | 0.0305 | -1.88 % | 2.00 % | agrees |
| Turbulent from the nose, as NASA's: drag against FUN3D | 0.0320 | 0.0305 | -4.64 % | 2.00 % | **does not agree** |
| Turbulent from the nose, as NASA's: pressure coefficient, upper side, 0.5 to 98 % of the chord, mean distance | see figure | see figure | 0.00598 (mean of 103 points) | 0.0200 | agrees |
| Turbulent from the nose, as NASA's: pressure coefficient, lower side, 0.5 to 98 % of the chord, mean distance | see figure | see figure | 0.00577 (mean of 103 points) | 0.0200 | agrees |
| Turbulent from the nose, as NASA's: wall friction, upper side, 5 to 60 % of the chord, mean distance | see figure | see figure | 1.91 % (mean of 67 points) | 3.00 % | agrees |
| Laminar over the first 1 %: place where the upper side separates | 0.776 chord | 0.806 chord | +0.0297 chord | 0.0300 chord | agrees |
| Laminar over the first 1 %: lift against CFL3D | 1.62 | 1.65 | +1.98 % | 3.00 % | agrees |
| Laminar over the first 1 %: drag against CFL3D | 0.0311 | 0.0286 | -8.11 % | for information |  |
| Laminar over the first 1 %: drag against FUN3D | 0.0320 | 0.0286 | -10.7 % | for information |  |
| Laminar over the first 1 %: pressure coefficient, upper side, 0.5 to 98 % of the chord, mean distance | see figure | see figure | 0.0324 (mean of 103 points) | for information |  |
| Laminar over the first 1 %: pressure coefficient, lower side, 0.5 to 98 % of the chord, mean distance | see figure | see figure | 0.0134 (mean of 103 points) | for information |  |
| Laminar over the first 1 %: wall friction, upper side, 5 to 60 % of the chord, mean distance | see figure | see figure | 7.78 % (mean of 67 points) | for information |  |
| Turbulent from the nose, as NASA's: displacement thickness of the layer on six lines | see figure | see figure | 7.39 % (mean of 6 points) | for information |  |
| Turbulent from the nose, as NASA's: momentum thickness of the layer on six lines | see figure | see figure | 1.28 % (mean of 6 points) | for information |  |
<!-- end of results -->

Limits: for the place of separation (0.03) and the lift (3 %) they were written before the runs, with the second run in mind; it met them. For the other rows the common limits of this folder apply ([list](../../README.md)). Lift and drag of the run that is turbulent from the nose are judged against both programs; separation, pressure and friction only against CFL3D, because NASA's page gives no such data for FUN3D.

![Pressure and friction along the wall](results/wall.png)

![Our flow, turbulent from the nose; orange: it runs backwards](results/flow.png)

## What to keep in mind
- **The first 1 % of the chord matters.** Kept laminar there, the layer starts thinner: separation moves 0.018 of the chord back, the lift rises by 1.5 % and the drag falls by 6 %. Until 1 January 2027 our records compared only that run with NASA's, called it turbulent from the nose, and put the whole difference down to the program. The like-for-like run of the same day had been made for a picture.
- NASA's two codes differ by 3 % in drag between themselves; ours lies below both, 1.9 % under CFL3D and 4.6 % under FUN3D.
- **No mesh check yet.** The same run on the Fine mesh is queued.
- Friction is compared from 5 to 60 % of the chord: behind it both values go to zero and a percentage means nothing.
- The thickness of the separated layer was read with one rule from both flow fields. The displacement thickness is 4 to 11 % smaller in ours, the momentum thickness the same within about 3 %. There is no common limit for these.
- Agreement with a program of nearly the same model says nothing about nature. For that see [the tunnel's measurements](../naca4412_separation/README.md).
- Ours is incompressible; at Mach 0.09 that changes the pressure by less than 1 %.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables, compared a sample of the reference values with their source and traced a sample of our numbers to the raw files. The corrections asked for were made the same day and have not been reviewed again.

## Repeat it
From the repository's folder, with an NVIDIA card (one to two minutes):

```
julia --project=third_party/JXfoil Validation/tools/run_low_speed.jl low_speed/naca4412_nasa_code my_results
```

In Airfoil Lab: load [`setup/naca4412.dat`](setup/naca4412.dat), choose the low-speed solver, turbulent flow, Re 1.52 million, 13.87 degrees. The app's settings cannot give a place of transition, so the second run cannot be repeated with them.
