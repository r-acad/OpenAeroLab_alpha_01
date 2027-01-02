# Sources

**Gregory, N. and O'Reilly, C. L.: Low-Speed Aerodynamic Characteristics of NACA 0012 Aerofoil Section, including the Effects of Upper-Surface Roughness Simulating Hoar Frost. Aeronautical Research Council, Reports and Memoranda No. 3726, January 1970 (Her Majesty's Stationery Office, London, 1973).** Free to read at <https://reports.aerade.cranfield.ac.uk/handle/1826.2/3003>.

| File | From | How |
|---|---|---|
| `lift.csv` | figure 6, clean surface | the data file of NASA's Turbulence Modeling Resource (`CL_Gregory_expdata.dat`, <https://tmbwg.github.io/turbmodels/naca0012_val.html>), which says: digitizing only approximate |
| `drag.csv` | figure 8, clean surface, drag against lift | read from the page image in December 2026; reading error 0.0002 in drag |
| `transition.csv` | figure 3, page 20 | circles read from the page image on 8 December 2026; china clay, about 10 % of the value; the figure gives the geometric angle. Lower side: the circles at negative angles |
| `../setup/naca0012.dat` | the formula of the section as NASA's page gives it, with a closed trailing edge | |
