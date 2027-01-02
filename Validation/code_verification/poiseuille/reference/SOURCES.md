# Sources

The exact solution is in every textbook of fluid mechanics (Poiseuille flow): between two resting walls, a force of 0.08 on each unit of volume and a viscosity of 0.01 give `u = 4 y (1 - y)`, `v = 0`, and a uniform pressure.

The scheme's own exact answer can be worked out by hand as well. In square cells of size `h` the diffusion between cell centres is exact for a parabola; only the half cell at each wall is not, and it adds the constant `h^2` to the speed everywhere.

| File | What |
|---|---|
| `parabola.csv` | the exact solution |
| `designed_order.csv` | 2, the order that the scheme is designed for |
