# Sources

**John, V.: Higher order finite element methods and multigrid solvers in a benchmark problem for the 3D Navier-Stokes equations. International Journal for Numerical Methods in Fluids 40 (2002), pages 775-798.** Read at <https://www.wias-berlin.de/people/john/ELECTRONIC_PAPERS/Joh02.IJNMF.pdf>: table III, finest mesh: drag 6.1853267, lift 0.0094012, pressure difference 0.17078.

The flow is the steady three-dimensional benchmark of Schaefer and Turek: a square channel 0.41 m wide and 2.5 m long, a cylinder of 0.1 m from side wall to side wall with its middle at (0.5, 0.2), a parabolic inflow in both directions with a mean speed of 0.2 m/s, viscosity 0.001. The participants of 1996 agreed on 6.05 to 6.25 for the drag, 0.008 to 0.010 for the lift and 0.165 to 0.175 for the pressure difference, as quoted in the paper above.

| File | How |
|---|---|
| `steady.csv` | copied; the pressure difference divided by the square of the mean speed |
| `line.csv` | the drag over the time axis of the figure |

Uncertainty: between the two finest meshes of the paper the drag changes by 0.0015 %, the lift by 0.04 % and the pressure difference by 0.2 %.
