# Sources

Nothing here comes from outside. The reference is our own low-speed solver on its normal mesh, run on 29 December 2026.

| File | How |
|---|---|
| `loads.csv` | lift, drag and moment printed by the runs |
| `wall.csv` | pressure and friction along the wall, read at fixed places on straight lines between the centres of the wall faces |
| `../setup/naca0012_sharp.dat` | the formula of the four-digit sections with the last coefficient 0.1036, which closes the trailing edge; 401 points |
| `../setup/outline_thick_edge.csv` | the formula of the NACA four-digit sections, trailing edge 0.25 % of the chord thick as the formula gives it |
