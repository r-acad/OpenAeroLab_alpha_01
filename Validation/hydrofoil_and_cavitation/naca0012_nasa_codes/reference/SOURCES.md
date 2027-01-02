# Sources

**Turbulence Modeling Resource, NASA Langley Research Center: 2D NACA 0012 airfoil validation case.** SST model: <https://tmbwg.github.io/turbmodels/naca0012_val_sst.html>; Spalart-Allmaras model: <https://tmbwg.github.io/turbmodels/naca0012_val_sa.html> (copies of NASA's pages). Taken on 1 October, 19 November and 10 December 2026.

| File | From | How |
|---|---|---|
| `forces.csv` | the tables of lift and drag on the two pages, Mach 0.15, Re 6 million, 0 and 10 degrees: for SST the programs CFL3D, FUN3D (NASA Langley) and NTS; for SA also JOE, SUMB, TURNS and GGNS. All but GGNS on a mesh of 897 x 257 points | read by a program from the stored pages. The pages give the lift at 0 degrees as about zero: left empty. The rows `mean` are our average |
| `pressure.csv` | the pages' files `n0012cp_cfl3d_sst.dat` and `n0012cp_cfl3d_sa.dat` | of each side the 99 points nearest to 0.005, 0.015 ... 0.985 of the chord |
| `peak.csv` | the same files | the lowest value and its place |
| `../setup/naca0012_sharp.dat` | the formula on <https://tmbwg.github.io/turbmodels/naca0012_val.html> | the NACA 0012 carried on to where its two sides meet and scaled to chord 1 |

The pages also compare with wind tunnels. That comparison belongs to the low-speed cases of this folder.
