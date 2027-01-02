# Sources

**Turbulence Modeling Resource, NASA Langley Research Center: 2D NACA 0012 airfoil validation case, SST model**, <https://tmbwg.github.io/turbmodels/naca0012_val_sst.html>. Public data of the US government; the values of NTS come from NTS in Russia. Taken on 1 October 2026.

| File | From | How |
|---|---|---|
| `loads.csv`, lines CFL3D | the page's file `n0012clcd_cfl3d_sst.dat` | values unchanged |
| `codes.csv` | the table of lift and drag on that page, mesh of 897 x 257 points | read from the stored page. The lift at 0 degrees is given as about 0 and left empty |
| `loads.csv`, lines mean | our average of the three programs in `codes.csv` | for information |
| `pressures.csv` | the page's file `n0012cp_cfl3d_sst.dat` | values unchanged, each angle cut at the nose into the two sides |
| `friction.csv` | the page's file `n0012cf_cfl3d_sst.dat`, upper side only | values unchanged |
| `../setup/naca0012_sharp.dat` | formula on <https://tmbwg.github.io/turbmodels/naca0012_val.html> | computed points: the NACA 0012 carried on to where its two sides meet and scaled to chord 1, 11.9 % thick |

The page warns that CFL3D's values in the last cells at the trailing edge carry a high numerical error.
