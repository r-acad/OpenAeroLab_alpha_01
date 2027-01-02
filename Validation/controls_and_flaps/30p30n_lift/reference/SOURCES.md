# Sources

**Klausmeyer, S. M. and Lin, J. C.: Comparative Results From a CFD Challenge Over a 2D Three-Element High-Lift Airfoil. NASA Technical Memorandum 112858, May 1997.** A report of the United States government, free at <https://ntrs.nasa.gov/citations/19970027380>.

**Zhang, S., Li, H. and Zhang, Y.: Aerodynamic Prediction of a CRM High-lift Configuration using a modified three equation turbulence model. arXiv 2402.17332, 2024**, <https://arxiv.org/abs/2402.17332>.

| File | From | How |
|---|---|---|
| `lift.csv`, test `first` | NASA TM-112858, figure 2 (page 22 of the PDF) | read by eye from the page image on 29 December 2026; reading error 0.03 |
| `lift.csv`, test `second` | arXiv 2402.17332, figure 9(a), the black measured points | the same; reading error 0.03 |
| `drag.csv` | NASA TM-112858, figure 2, drag against lift, thick line | the corners of the line, measured in the pixels of the page image on 1 January 2027, mean of parts (a) and (b), which differ by less than 0.001; reading error 0.0005 in drag, 0.03 in lift. The report gives the tunnel's uncertainty as 0.001 |
| `moment.csv` | the same figure, moment about the quarter chord against lift, thick line | the same way; the angle comes from the lift curve of the figure. Reading error 0.004 to 10 degrees, 0.006 at 15 and 18, 0.01 at 21 and 23 |
| `largest.csv` | the highest point of each test in `lift.csv` | no curve was drawn through the points |
| `pressure_21deg.csv` | NASA TM-112858, figures 15, 16 and 17 (pages 35 to 37 of the PDF), circles, 21.29 degrees | read from the page image on 1 January 2027; reading error 0.05 (slat), 0.04 (main element) and 0.02 (flap) in the coefficient, 0.001 of the chord along it; the figures of slat and flap are turned a little on the page and were straightened |
| `../setup/outlines.csv` | UIUC airfoil database, file `30p-30n.dat`, <https://m-selig.ae.illinois.edu/ads/coord_database.html> | the published outline with slat and flap already turned out; the changes we made are listed in the report |

The tests were made in Langley's low-turbulence pressure tunnel with suction at the side walls and free transition; the lift comes from the pressures, the drag from the wake. The second paper does not name the report its measured points come from; the lift differs from the first test by 0.1 to 0.2.
Both documents are not in the public folder; get them at the addresses above.
