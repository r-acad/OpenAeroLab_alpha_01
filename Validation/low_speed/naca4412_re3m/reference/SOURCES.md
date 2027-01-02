# Sources

**Abbott, I. H.; von Doenhoff, A. E.; Stivers, L. S., Jr.: Summary of Airfoil Data. NACA Report 824, 1945.** A report of the United States government, free at <https://ntrs.nasa.gov/citations/19930090976>.

| File | From | How |
|---|---|---|
| `lift.csv`, `largest.csv` | printed page 141, smooth surface, circles (Re 3.0 million) | read from the page image on 27 December 2026; reading error 0.1 degree and 0.01 in lift |
| `drag.csv` | the same page | read on 28 December 2026 without knowledge of our results; reading error 0.005 in lift, 0.0001 in drag; the angle is empty where other marks hide the circle on the lift curve |
| `../setup/naca4412.dat` | the formula of the NACA four-digit sections | the trailing edge closed to a point |

**Griffin and others: the stall correction.** arXiv 2610.33268, 2026, <https://arxiv.org/abs/2610.33268>. Only its constant is used here.
