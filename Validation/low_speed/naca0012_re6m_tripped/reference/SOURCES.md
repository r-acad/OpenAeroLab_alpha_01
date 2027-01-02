# Sources

**Ladson, C. L.: Effects of Independent Variation of Mach and Reynolds Numbers on the Low-Speed Aerodynamic Characteristics of the NACA 0012 Airfoil Section. NASA TM 4074, October 1988.** A report of the United States government, free at <https://ntrs.nasa.gov/citations/19880019495>.

| File | From | How |
|---|---|---|
| `lift.csv`, `drag.csv`, `largest.csv` | tables IX, XI and XIII: strips of No. 80, 120 and 180 grit at 5 % of the chord, Re 6 million, Mach 0.15 | printed tables, taken from the data file of NASA's Turbulence Modeling Resource (`CLCD_Ladson_expdata.dat`, <https://tmbwg.github.io/turbmodels/naca0012_val.html>) and checked against the report; repeatability given there 0.004 in lift and 0.0002 in drag. `largest.csv` holds the mean of the three series' highest points |
| `../setup/naca0012.dat` | the formula of the section as NASA's page gives it, with a closed trailing edge | |

The title of table IX says "80-W"; its text describes plain strips of No. 80, and the values are close to the other two, so we count it with them.

**Griffin and others: the stall correction.** arXiv 2610.33268, 2026, <https://arxiv.org/abs/2610.33268>. Only its constant is used here.
