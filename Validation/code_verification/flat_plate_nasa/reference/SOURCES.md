# Sources

**NASA Turbulence Modeling Resource, "2D Zero Pressure Gradient Flat Plate Verification Case"** (now kept at <https://tmbwg.github.io/turbmodels/flatplate.html>; results with the SST model at <https://tmbwg.github.io/turbmodels/flatplate_sst.html>). Free to use; the data files were fetched on 21 October 2026.

| File | From |
|---|---|
| `friction_097.csv`, `mean_finest.csv` | `cf_incomp_results_sstv.dat`: three incompressible programs, FUN3D, SC/Tetra and GHOST, as NASA's file names them |
| `along_the_plate.csv` | `cf_plate_sstv.dat`: CFL3D and FUN3D at Mach 0.2 on 545 x 385 points |
| `drag.csv` | `drag_convergence_sstv.dat`, the same two programs |
| `../setup/flatplate_*` | NASA's own grids with 137 x 97 and 273 x 193 points, unchanged; the coarser ones are every second and every fourth point of the first |
