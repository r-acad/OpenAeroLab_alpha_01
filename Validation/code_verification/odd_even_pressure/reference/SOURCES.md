# Sources

**The cure:** Rhie, C. M., and Chow, W. L.: Numerical Study of the Turbulent Flow Past an Airfoil with Trailing Edge Separation. AIAA Journal, volume 21, number 11, 1983, pages 1525 to 1532, <https://doi.org/10.2514/3.8284>. The solver forms the speed on each face in this way.

**The reference** is the exact pressure of the made-up flow ([its case](../../mms_closed_box/README.md)), put through the same measure. The measure sums up the second derivatives of the pressure twice: from cell to cell, which sees a zigzag, and over two cells, which is blind to it. It is the root of the mean square of the difference, over that of the first. A pure zigzag gives 1; for a smooth pressure the measure falls with the square of the cell size.

| File | What |
|---|---|
| `exact_pressure.csv` | the measure of the exact pressure |
| `for_the_figure.csv` | the same with logarithms |
