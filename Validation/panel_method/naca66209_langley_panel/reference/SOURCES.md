# Sources

**Abbott, I. H., von Doenhoff, A. E., Stivers, L. S.: Summary of Airfoil Data. NACA Advance Confidential Report L5C05, March 1945.** A report of the United States government, free at <https://ntrs.nasa.gov/citations/19930092747>; a copy is kept by the Internet Archive. The later printing, NACA Report 824, lacks this section in the scans we have.

| File | From | How |
|---|---|---|
| `drag.csv` | page with "NACA 66-209", tunnel test 810, drag against lift (PDF page 472) | read by eye from the enlarged page on 1 January 2027, three pixels either way: about 0.01 in lift and 0.0001 in drag; the slight tilt of the page is taken out |
| `../setup/ordinates.csv` | table of ordinates, page S77 (PDF page 301) | printed numbers. `../setup/naca66209.dat` is a cubic spline through them over the square root of the distance from the nose |

- The report's standard roughness: carborundum grains of 0.011 inch spread thinly over a surface length of 8 % of the chord from the nose on both sides, for models of 24 inch chord. The report calls it much more severe than ordinary wear.
- The report does not give the Mach number of this test on the page.
