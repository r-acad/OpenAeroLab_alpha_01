# Sources

**Spearman, M. L.: Wind-Tunnel Investigation of an NACA 0009 Airfoil With 0.25- and 0.50-Airfoil-Chord Plain Flaps Tested Independently and in Combination. NACA Technical Note 1517, 1948.** Free at <https://ntrs.nasa.gov/citations/19930082201>.

| File | From | How |
|---|---|---|
| `lift.csv`, `largest.csv`, `change.csv` | figure 3 (page 16 of the PDF), gap sealed | read by eye: only the lift at 0 degrees and the highest point of each curve; reading error 0.02 in lift, 1 degree; nothing changed |
| `../setup/naca0009.dat` | the formula of the NACA four-digit sections, trailing edge closed | computed |
| `../setup/naca0009_flap*.dat` | the same, its last quarter turned about a hinge halfway up the section at 0.75 | computed |

Tests: model of 2 feet chord in a 4 by 6 foot tunnel, Re 1.34 million, turbulence factor 1.93, points every 2 degrees.
Second witness, quoted in the text only: Abbott, I. H., von Doenhoff, A. E. and Stivers, L. S., Jr.: Summary of Airfoil Data. NACA Report 824, 1945, page 132.
The reports are not in the public folder; get them at the addresses above.
