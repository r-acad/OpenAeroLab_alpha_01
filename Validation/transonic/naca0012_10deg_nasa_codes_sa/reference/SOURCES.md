# Sources

**Turbulence Modeling Resource, NASA Langley Research Center: 2D NACA 0012 airfoil validation case, Spalart-Allmaras model**, <https://tmbwg.github.io/turbmodels/naca0012_val_sa.html>. Public data of the US government. Taken on 19 November and 10 December 2026.

| File | From | How |
|---|---|---|
| `loads.csv`, line CFL3D | the page's file `n0012clcd_cfl3d_sa.dat` | values unchanged |
| `codes.csv` | the table of lift and drag on that page: CFL3D and FUN3D (NASA Langley), NTS (NTS, Russia), JOE and SUMB (Stanford), TURNS (Stanford and Maryland), GGNS (Boeing). Six on a mesh of 897 x 257 points, GGNS with its own adaptive mesh | read from the stored page |
| `loads.csv`, line mean | our average of the seven programs in `codes.csv` | for information |
| `finest_mesh.csv` | the mesh of 14,680,064 cells of family II in <https://tmbwg.github.io/turbmodels/NACA0012numerics_val/cfl3d_results_sa_withN.dat> | values unchanged, for information |
| `pressures.csv` | the page's file `n0012cp_cfl3d_sa.dat`, 10 degrees | values unchanged, cut at the nose into the two sides |
| `friction.csv` | the page's file `n0012cf_cfl3d_sa.dat`, 10 degrees, upper side only | values unchanged |
| `../setup/naca0012_sharp.dat` | formula on <https://tmbwg.github.io/turbmodels/naca0012_val.html> | computed points: the NACA 0012 carried on to where its two sides meet and scaled to chord 1, 11.9 % thick |
