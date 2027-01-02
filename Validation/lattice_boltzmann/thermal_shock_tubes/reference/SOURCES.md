# Sources

The reference is the exact solution of the flow between two gases at rest or in motion (Riemann problem), solved by our own program to machine accuracy: pressure between the waves by bisection, then the known formulas for shock and expansion. The function `sample` in `setup/thermal_flows.jl` does it.

| Tube | Left: density, speed, pressure | Right | Read at time | From |
|---|---|---|---|---|
| Sod | 1, 0, 1 | 0.125, 0, 0.1 | 0.2 | Sod, G. A.: A survey of several finite difference methods for systems of nonlinear hyperbolic conservation laws. Journal of Computational Physics 27 (1978), pages 1-31, <https://doi.org/10.1016/0021-9991(78)90023-2> |
| Lax | 0.445, 0.698, 3.528 | 0.5, 0, 0.571 | 0.13 | Lax, P. D.: Weak solutions of nonlinear hyperbolic equations and their numerical computation. Communications on Pure and Applied Mathematics 7 (1954), pages 159-193 |

Ratio of the specific heats 1.4, tube of length 1, the gases meet at 0.5. We know the two starting states from later papers that use them, not from the original pages. `Sod.csv` and `Lax.csv` hold 57 places of the exact solution; `exact.csv` holds zero errors and the exact places of the shocks (0.8504 and 0.8223).
