# Sources

No paper is needed: every reference is an exact solution or follows from one.

| File | From | How |
|---|---|---|
| `ends.csv`, `channel.csv` | plane sound wave at a fixed pressure (comes back with the opposite sign) and at an open end (does not come back) | |
| `waves.csv` | a simple wave of finite strength that runs one way, worked out along its characteristics and averaged over each cell | errors are measured against this solution; zero is perfect |
| `spot.csv` | a spot carried along unchanged | |
| `source_order.csv` | for the plain law a closed formula; for the solver's own law a Runge-Kutta solution in 64 bit with 2048 steps, whose pressure is found by bisection | halving its step changed it by less than 2e-15 |
| `shock_tubes.csv` | exact solutions of 48 shock tubes | only the number that met every limit is given here |
| `wave_order.csv` | the order of the method as written | |
