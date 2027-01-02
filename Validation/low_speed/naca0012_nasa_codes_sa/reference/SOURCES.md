# Sources

**Turbulence Modeling Resource, NASA Langley Research Center: 2D NACA 0012 airfoil validation case, Spalart-Allmaras model.** Free at <https://tmbwg.github.io/turbmodels/naca0012_val_sa.html>. Taken on 19 November and 10 December 2026.

| File | From | How |
|---|---|---|
| `forces.csv` | the table of lift and drag on that page, Mach 0.15, Re 6 million: CFL3D and FUN3D (NASA Langley), NTS (NTS, Russia), JOE and SUMB (Stanford), TURNS (Stanford and Maryland), GGNS (Boeing). Six on a mesh of 897 x 257 points, GGNS with its own adaptive mesh | read by a program from the stored page. The rows `mean` are our average of the seven |
| `cp_cfl3d.csv` | the page's file `n0012cp_cfl3d_sa.dat` | taken as it is; each angle cut at the nose into lower and upper side |
| `cf_cfl3d.csv` | the page's file `n0012cf_cfl3d_sa.dat` (upper side only) | taken as it is |

The section is `solvers/pbcav_s1030/tools/naca0012_tmr_sharp_app1201.dat`: the NACA 0012 carried on to where its two sides meet and scaled to chord 1, as on <https://tmbwg.github.io/turbmodels/naca0012_val.html>.
