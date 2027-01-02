# Sources

**Somers, D. M.: Design and Experimental Results for the S805 Airfoil. NREL/SR-440-6917, January 1997.** Free at <https://www.osti.gov/biblio/437670>.

| File | From | How |
|---|---|---|
| `lift.csv`, `largest.csv` | figure 15(c), smooth surface; the points at 2.07 and 3.09 degrees with `drag.csv` | read from the page image on 27 and 28 December 2026; reading error 0.005 in lift, 0.05 degree. The report's text says approximately 1.18 |
| `drag.csv` | figure 15(c), above a lift of 1.0 figure 17(c) | read on 28 December 2026 without knowledge of our results; reading error 0.004 in lift, 0.00007 in drag. The last point lies 0.010 below the lift curve |
| `transition.csv` | figure 13(c) | read on 28 December 2026; the report gives the angle, the lift was taken from figure 15(c) at the same setting; reading error 0.005 in lift, 0.002 of the chord |
| `../setup/s805.dat` | the report's table of coordinates | joined by a smooth curve through all points, trailing edge closed |

The values are corrected for the tunnel walls by the report.

**Griffin and others: the stall correction.** arXiv 2610.33268, 2026, <https://arxiv.org/abs/2610.33268>. Only its constant is used here.
