# Sources

**NASA Langley Research Center, Turbulence Modeling Resource: 2D NACA 4412 Airfoil Trailing Edge Separation, SST results.** <https://tmbwg.github.io/turbmodels/naca4412sep_val_sst.html>, read in October and December 2026.

The page calls its results "SSTm"; the forms of the model are listed on <https://tmbwg.github.io/turbmodels/sst.html>. Ours is the one listed there as SST-2003m: it limits the eddy viscosity with the strain rate in place of the vorticity, limits the production at 10 in place of 20 times the dissipation, and rounds two constants (5/9 and 0.44).

| File | From | How |
|---|---|---|
| `loads.csv` | lift and drag printed on the page for CFL3D and FUN3D | taken over; the place of separation is where the friction of the CFL3D file changes sign |
| `pressure.csv`, `friction.csv` | the page's data files `n4412_cfl3d_cp_sst.dat` and `n4412_cfl3d_cfupper_sst.dat` | taken over unchanged |
| `pressure_at.csv` | `pressure.csv` | read at fixed places on straight lines between its points |
| `layer.csv` | the page's file of CFL3D's velocities, `n4412_cfl3d_vel_sst.dat` | displacement and momentum thickness worked out from the velocities, with one rule for CFL3D and ours |
| `../setup/naca4412.dat` | the formula of the NACA four-digit sections | the trailing edge closed to a point |
