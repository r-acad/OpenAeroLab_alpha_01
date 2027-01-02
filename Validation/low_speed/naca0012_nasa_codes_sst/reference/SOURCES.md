# Sources

**Turbulence Modeling Resource, NASA Langley Research Center: 2D NACA 0012 airfoil validation case, SST model.** Free at <https://tmbwg.github.io/turbmodels/naca0012_val_sst.html> (copy of NASA's page; the results of CFL3D and FUN3D are NASA Langley's, those of NTS come from NTS in Russia). Taken on 1 October 2026.

| File | From | How |
|---|---|---|
| `forces.csv` | the table of lift and drag on that page, Mach 0.15, Re 6 million, mesh of 897 x 257 points | read by a program from the stored page. The page gives the lift at 0 degrees as "approx 0": left empty. The rows `mean` are our average of the three programs |
| `cp_cfl3d.csv` | the page's file `n0012cp_cfl3d_sst.dat` | taken as it is; each angle cut at the nose into lower and upper side |
| `cf_cfl3d.csv` | the page's file `n0012cf_cfl3d_sst.dat` (upper side only) | taken as it is |
| `../setup/naca0012_sharp.dat` | the formula on <https://tmbwg.github.io/turbmodels/naca0012_val.html> | the NACA 0012 carried on to where its two sides meet and scaled to chord 1: 11.9 % thick, sharp trailing edge |

The page warns that CFL3D's values in the last cells at the trailing edge carry a high numerical error.

The page calls its results "SSTm"; the forms of the model are listed on <https://tmbwg.github.io/turbmodels/sst.html>. Ours is the one listed there as SST-2003m: it limits the eddy viscosity with the strain rate in place of the vorticity, limits the production at 10 in place of 20 times the dissipation, and rounds two constants (5/9 and 0.44).
