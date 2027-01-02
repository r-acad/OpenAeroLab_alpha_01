# Sources

**Somers, D. M.: Design and Experimental Results for a Natural-Laminar-Flow Airfoil for General Aviation Applications. NASA Technical Paper 1861, June 1981.** A report of the United States government, free at <https://ntrs.nasa.gov/citations/19810015487>.

| File | From | How |
|---|---|---|
| `lift.csv`, `largest.csv` | figure 11(d), smooth surface | read from the page image on 27 December 2026 (300 points an inch). One point was removed on 28 December: it was the mark in the figure's legend |
| `drag.csv` | figure 11(d) | read on 28 December 2026 without knowledge of our results; reading error 0.005 in lift, 0.00005 in drag. A second run in the report's figure 19(b) differs by up to 0.0002, near the stall by 0.0007. The report leaves out a correction for the tubes of the wake rake that would raise the drag by up to 2 % |
| `transition.csv` | figure 9(d) and table II | last hole with laminar and first with turbulent flow, read on 28 December 2026 |
| `../setup/nlf0416.dat` | table I | the printed coordinates, joined by a smooth curve |

**Griffin and others: the stall correction.** arXiv 2610.33268, 2026, <https://arxiv.org/abs/2610.33268>. Only its constant is used here.
