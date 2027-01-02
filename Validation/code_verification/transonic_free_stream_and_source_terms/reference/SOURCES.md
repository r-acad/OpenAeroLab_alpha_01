# Sources

| Check | Exact answer |
|---|---|
| Uniform stream | by construction: what flows into a cell of any shape flows out again, so the imbalance is zero up to the rounding of the computer |
| Linear field | by construction: a second-order scheme must carry a linear field without error |
| Smooth field | theory: the error of a second-order scheme falls by four when the cells are halved (`slope.csv`, only for the figure) |
| Source terms | the formulas of the standard Spalart-Allmaras model with the wall-vorticity modification 1(c), as given by NASA's Turbulence Modeling Resource, <https://tmbwg.github.io/turbmodels/spalart.html#sa>, written out again in `setup/run.jl`; the compressibility term is C5 (working variable)^2 (velocity gradients)^2 / (speed of sound)^2 with C5 = 3.5, called SA-comp on the same site (Spalart, AIAA Paper 2000-2306) |
| `../setup/rae2822.dat` | table 6.1 of AGARD AR-138, by way of <https://www.grc.nasa.gov/www/wind/valid/raetaf/geom.txt> |
