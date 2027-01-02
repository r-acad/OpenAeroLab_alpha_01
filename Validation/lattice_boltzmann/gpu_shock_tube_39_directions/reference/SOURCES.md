# Sources

The starting states are those of **Sod, G. A.: A survey of several finite difference methods for systems of nonlinear hyperbolic conservation laws. Journal of Computational Physics 27 (1978), pages 1-31**, <https://doi.org/10.1016/0021-9991(78)90023-2>: density 1 and pressure 1 on the left, 0.125 and 0.1 on the right, both at rest, ratio of the specific heats 1.4. We know them from later papers that use them, not from the original pages.

| File | Content |
|---|---|
| `profiles.csv` | the exact solution after 24 steps, computed by `setup/shock_tube.jl` |
| `errors.csv` | zeros |

Uncertainty: none of the exact solution. One assumption goes into the comparison: one step of the program is sqrt(2/3)/48 = 0.0170 of the tube's unit of time, because the square of this lattice's own speed of sound (constant temperature) is 2/3 and there are 48 cells in the unit of length. It was fixed before the run. The program works in groups of 8 steps, and the file it names step 20 holds the state after 24; the times are taken from the true steps.
