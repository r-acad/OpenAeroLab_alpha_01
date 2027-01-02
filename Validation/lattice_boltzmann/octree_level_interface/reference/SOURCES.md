# Sources

No published data. The references are exact or come from the same solver with one cell size.

| Check | Reference |
|---|---|
| uniform stream | stays uniform; exact |
| mass in a closed box | stays the same; exact |
| channel | parabola of the laminar flow between two plates driven by a uniform force; exact |
| shear wave | the mean of the decay on fine cells everywhere and on coarse cells everywhere, each measured against the exact decay |
| carried vortex | the same vortex on fine cells everywhere (`vortex_cut.csv`) |

`exact.csv` therefore holds zeros: the results are differences.
