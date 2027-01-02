# Sources

**Smith, H. A. and Schaefer, R. F.: Aerodynamic characteristics at Reynolds numbers of 3.0 x 10^6 and 6.0 x 10^6 of three airfoil sections formed by cutting off various amounts from the rear portion of the NACA 0012 airfoil section. NACA Technical Note 2074, 1950.** Free at <https://ntrs.nasa.gov/citations/19930082748>.

| File | From | How |
|---|---|---|
| `drag.csv` | figure 6, drag at zero lift, Re 6 million, square symbols (smooth) and square symbols with a flag (rough) | positions of the symbols read from the scanned page; reading error 0.0001; nothing changed |
| `increase.csv` | `drag.csv` | differences from the thinnest cut |
| `../setup/naca0012_*.dat` | formula of the NACA 0012, cut at 98.5, 96.0 and 87.5 % and stretched to chord 1 | computed; edges 0.68, 1.40 and 4.01 % thick, as the report prints them |

Tests: model of 24 inches chord in the Langley two-dimensional low-turbulence pressure tunnel, Mach number not above 0.15. Coefficients are for the chord that remains.
The report is not in the public folder; get it at the address above.
