# Sources

The exact solution is made up (the method of manufactured solutions) and belongs to this case: no outside source is needed.

- `u = 0.3 + 0.5 sin X cos Y`, `v = 0.2 - 0.5 cos X sin Y`, `p = 0.25 cos(2 pi x) cos(2 pi y)`, with `X = 2 pi (x - 0.1)` and `Y = 2 pi (y + 0.05)`, density 1, viscosity 0.01.
- The source is worked out by hand in `solvers/pbcav_s1030/src/pbcav` (`MMSTrig`). Its mean over the mesh is taken out, because a box without walls has nothing that could hold a net force.

| File | What |
|---|---|
| `designed_order.csv` | 2, the order that the scheme is designed for |
| `slope.csv` | a line that falls as second order, for the figure |
