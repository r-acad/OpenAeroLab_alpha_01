# Sources

**Coles, D.; Wadcock, A. J.: Flying-Hot-Wire Study of Flow Past an NACA 4412 Airfoil at Maximum Lift. AIAA Journal 17 (4), 1979, pages 321-329, <https://doi.org/10.2514/3.61127>.** More on the experiment: Wadcock, A. J.: Structure of the Turbulent Separated Flow Around a Stalled Airfoil, NASA CR-152263, 1979.

The numbers are from the files of NASA's Turbulence Modeling Resource, <https://tmbwg.github.io/turbmodels/naca4412sep_val.html>:

| File | From | How |
|---|---|---|
| `pressure.csv` | `naca4412.cp.expt.dat` | taps of the upper side behind 0.5 chord, copied by a program |
| `speed_profiles.csv` | `exp.profiles.new.dat` | six stations; speed along the chord over its largest value at the station |
| `layer.csv` | the same | our integrals over the tunnel's points, and the greatest shear |
| `layer_nasa_rans.csv` | `n4412_cfl3d_vel_sst.dat` | NASA's steady calculation (CFL3D, SST), integrated by the same program |

What NASA's page says about the data: both boundary layers were tripped, at about 2.5 % chord above and 10.3 % below. The speeds are referred to a place about one chord below and behind the section, not to the stream. To compare, calculated speeds are to be divided by about 0.93 and shear by its square. The pressure fits better without such a correction, for reasons not known, so the page advises to treat all comparisons as qualitative only.
