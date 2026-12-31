# Shared by several solvers

- `curves/`: the one description of a section used everywhere: a B-spline of degree 4. `spline_core.jl` holds the mathematics, `spline_multilevel.jl` and `spline_define.jl` turn a section given by points or by a formula into such a curve, smoothed within a tolerance (1e-5 chord unless given), and write it for the Airfoil Lab, the mesh generator and the design tools. `qp_ipm.jl` solves the quadratic programmes they need.
- `transition/`: where a laminar layer turns turbulent, read from a computed pressure distribution by the growth of small waves (the e^N method, with XFOIL's growth rates). `en_low.jl` applies the low-speed solver's own rule; use it for reading a flow, not for derivatives.
