# Sources

**Turbulence Modeling Resource, NASA Langley Research Center: 2D NACA 0012 airfoil validation case, SST model:** <https://tmbwg.github.io/turbmodels/naca0012_val_sst.html> (copy of NASA's page). Taken on 1 October 2026.

| File | From | How |
|---|---|---|
| `forces.csv` | the table of lift and drag, Mach 0.15, Re 6 million | mean of CFL3D, FUN3D and NTS, all on a mesh of 897 x 257 points |
| `friction.csv` | the page's file `n0012cf_cfl3d_sst.dat`, 0 degrees, upper side | read at every 0.05 chord, straight lines between its points |
| `pressure.csv` | the page's file `n0012cp_cfl3d_sst.dat` | the points nearest to 0.015, 0.025 ... 0.985 chord |
| `../setup/naca0012_sharp.dat` | the formula on <https://tmbwg.github.io/turbmodels/naca0012_val.html> | the NACA 0012 carried on to where its two sides meet and scaled to chord 1 |
