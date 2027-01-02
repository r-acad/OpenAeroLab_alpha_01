# Sources

The references are our own calculations: this case checks a solver against itself.

| File | From | How |
|---|---|---|
| `finest.csv` | the finest of the three meshes, 896 x 256 cells, 11 December 2026 | taken by a program from the stored flow |
| `fresh_mesh.csv` | a later design of the same family at six conditions, each on a mesh built anew around the final shape, 18 December 2026 | taken by a program from the log |
| `../setup/section.dat` | the NACA 66 (MOD) thickness form with the a = 0.8 camber line (Brockett, T.: DTMB Report 1780, 1966, <https://dome.mit.edu/handle/1721.3/49032>), 10 % thick and 2 % cambered, redrawn as one smooth curve | points on our curve |

The order of convergence follows from the differences between neighbouring meshes, with the unequal refinement ratios (1.5 and 1.33) allowed for; the value at cell size zero follows from that order.
