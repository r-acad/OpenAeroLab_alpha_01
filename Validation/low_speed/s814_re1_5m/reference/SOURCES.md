# Sources

**Somers, D. M.: Design and Experimental Results for the S814 Airfoil. NREL/SR-440-6919, January 1997.** Free at <https://www.osti.gov/biblio/437669>.

| File | From | How |
|---|---|---|
| `lift.csv`, `largest.csv` | figure 13(c), smooth surface | read from the page image on 27 December 2026; reading error 0.005 in lift, 0.05 degree. The report's text gives a largest lift of 1.32 |
| `drag.csv` | figure 12(c) | read on 28 December 2026 without knowledge of our results, checked in figure 13(c); reading error 0.003 in lift, 0.00004 in drag |
| `transition.csv` | figure 10(c) | read on 28 December 2026; reading error 0.003 in lift, 0.001 of the chord |
| `../setup/s814.dat` | the report's table of coordinates | joined by a smooth curve through all points, trailing edge closed |

The values are corrected for the tunnel walls by the report.

**Griffin and others: the stall correction.** arXiv 2610.33268, 2026, <https://arxiv.org/abs/2610.33268>. Only its constant is used here.
