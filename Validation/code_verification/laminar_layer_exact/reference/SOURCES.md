# Sources

The exact values come from the boundary-layer equations, solved by [the script of this case](../setup/run_laminar_layer.jl). One published value checks that solution.

| File | How |
|---|---|
| `separation.csv`, rows 1 to 3 | our solution, 401 points across the layer (801 for the speed *s*^*m*) |
| `separation.csv`, row 4 | published: 0.1199 of the distance at which the speed would be zero |
| `grids.csv` | our solution on three grids |
| `plate.csv`, `plate_layer.csv` | the similar layer of the flat plate, 801 points; the growth of the waves is the program's law, added up along it in steps of 50 in the Reynolds number |
| `relations.csv` | similar layers under the speed *s*^*m*, 401 points |

**The published separation point.** F. Stern, lecture notes *Momentum Integral Methods*, chapter 7.4, course 058:0160, University of Iowa, autumn 2025, page 11: "exact solution = 0.1199" for a speed that falls in a straight line. https://stern.lab.uiowa.edu/sites/stern.lab.uiowa.edu/files/2025-11/Chapter-7.4-Momentum-Integral-Methods.pdf . The notes do not name their source. A classical computation of this flow is D. R. Hartree, *A solution of the laminar boundary-layer equation for retarded flow*, Aeronautical Research Council, Reports and Memoranda 2426 (1939); we have not read that report.

**The program's relations.** M. Drela and M. B. Giles, *Viscous-inviscid analysis of transonic and low Reynolds number airfoils*, AIAA Journal 25(10), 1347-1355, 1987, https://doi.org/10.2514/3.9789 . Named as the origin in the solver's source file; the article itself was not at hand.
