# Sources

The reference is another program of this repository, the low-speed solver `solvers/pbcav_s1030`, run on 31 December 2026. Nothing here comes from a publication.

| File | From | How |
|---|---|---|
| `low_speed.csv` | the result files of the seven runs | numbers unchanged |
| `low_speed_pressures.csv` | the wall file of the run at 10 degrees | sides named, friction turned so that it is positive towards the trailing edge |
| `largest.csv` | the highest of the seven lifts in `low_speed.csv` | the angles are one degree apart |
| `../setup/naca0012.dat`, `../setup/naca0012_sharp.dat` | the form of NASA's turbulence site, <https://tmbwg.github.io/turbmodels/naca0012_val.html>: closed trailing edge, 11.9 % thick | computed points; the first file was given to the low-speed solver, the second to the transonic one. They are the same section with other points |
