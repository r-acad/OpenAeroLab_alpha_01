# Sources

No measured or published numbers are used. The references are our own solver in a region of 120 chords, one theorem and formulas.

| File | How |
|---|---|
| `largest_region.csv` | our solver, region of 120 chords, 1 January 2027 |
| `turbulent_120.csv` | our solver, region of 120 chords, 28 October 2026 |
| `circulation.csv` | theorem of Kutta and Joukowski: circulation = half the lift coefficient, for chord and stream equal to 1 |
| `exact.csv` | the formula of a point vortex; its circulation; the force of a pressure with a constant slope, which is the slope times the area of the section on the mesh; a uniform stream |

The vortex on the far boundary follows Thomas and Salas, *Far-field boundary conditions for transonic lifting solutions to the Euler equations*, AIAA Journal 24(7), 1074-1080, 1986, in its form for incompressible flow, as the head of the solver's file `freeair.jl` says.
