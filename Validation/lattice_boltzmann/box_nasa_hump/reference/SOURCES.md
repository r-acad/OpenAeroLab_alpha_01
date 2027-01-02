# Sources

**Tunnel.** NASA Langley, workshop CFDVAL2004, case 3, files from the Turbulence Modeling Resource, <https://tmbwg.github.io/turbmodels/nasahump_val.html>:
- Greenblatt, D., Paschal, K. B., Yao, C.-S., Harris, J., Schaeffler, N. W., Washburn, A. E.: Experimental Investigation of Separation Control Part 1: Baseline and Steady Suction. AIAA Journal 44 (12), 2006, pages 2820-2830, <https://doi.org/10.2514/1.13817>.
- Naughton, J. W., Viken, S. A., Greenblatt, D.: Skin-Friction Measurements on the NASA Hump Model. AIAA Journal 44 (6), 2006, pages 1255-1265, <https://doi.org/10.2514/1.14192>.

**Other calculations.** Stich, G.-D., Housman, J. A., Kocheemoolayil, J. G., Barad, M. F., Kiris, C. C.: Application of Lattice Boltzmann and Navier-Stokes Methods to NASA's Wall Mounted Hump. American Institute of Aeronautics and Astronautics, 2019. NASA's steady results: program CFL3D, same web page.

| File | From | How |
|---|---|---|
| `pressure.csv` | `noflow_cp.exp.dat` | every tap behind x/c = -1, copied by a program |
| `friction.csv` | `noflow_cf.exp.dat` | the same, with the uncertainty given there |
| `speed_profiles.csv` | `noflow_vel_and_turb.exp.dat` | six stations, copied by a program |
| `summary.csv` | Stich et al., Table 2 | where the flow leaves and returns in the tunnel, each to 0.005 chord |
| `other_codes.csv`, places | Stich et al., Table 2 | as printed |
| `other_codes.csv`, speeds; `mixing.csv` | Stich et al., Figures 23 and 26 | read by us from the lines of the drawing; the tunnel's points in the same figures came back to 0.00002 of the stream's speed |
| `nasa_rans_*.csv` | `nasahump_cfl3d_*_noplenum_sa.dat` | every fourth point; pressure shifted |

Changed by us: all pressures are shifted so that they agree with the tunnel's tap at x/c = -0.618, because the reference pressures of tunnel and calculation differ. Nothing else.
