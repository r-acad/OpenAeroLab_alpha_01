# Sources

No published data. Each check has an exact answer or is compared with the same program on fine cells everywhere.

| Check | Reference |
|---|---|
| uniform oblique stream | stays uniform; exact |
| shear wave between two slip walls | a cosine over the height, decays as exp(-viscosity (pi/height)² time); exact |
| vortex of 6 coarse cells' radius in a stream | the same on cells half as large everywhere (`vortex_cut.csv`); the error is the root mean square of the upward speed's difference over that of the reference |
| patch that begins at the edge of another patch | a stream that quickens along the box; after one step the patch's outer columns must hold the speed of their place |
| laminar channel | the parabola; exact |

`exact.csv` holds zeros: the results are differences.
