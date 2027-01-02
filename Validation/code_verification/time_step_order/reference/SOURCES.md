# Sources

The reference is theory: an implicit scheme that looks one step back (backward Euler) has an error in proportion to the time step. Halving the step must halve the difference between two runs.

The flow is the made-up one of [the periodic box](../../mms_periodic_box/README.md), its strength swinging with time as `1 + 0.5 sin(2 pi t)`, with the source that it needs (`MMSTrig` in `solvers/pbcav_s1030/src/pbcav`).

| File | What |
|---|---|
| `designed_order.csv` | 1 |
| `slope.csv` | a line that falls as first order, for the figure |
