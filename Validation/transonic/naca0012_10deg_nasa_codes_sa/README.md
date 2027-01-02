# NACA 0012 at 10 degrees against NASA's programs, Spalart-Allmaras model

**In one sentence:** with the Spalart-Allmaras model the transonic solver gives the lift of NASA's CFL3D within 0.4 %, the drag within 1.4 % and wall pressure and friction inside their limits, but part of the good drag comes from a constant that was chosen on this very flow.

## What is tested
Whether the equations are solved rightly at Mach 0.15, which is slow for a solver made for transonic flow. All programs use the same model, turbulent everywhere, so a difference comes from the numerics. This says nothing about how well the model describes a wind tunnel.

## The reference
CFL3D on a mesh of 897 x 257 points, from NASA's Turbulence Modeling Resource. Six other programs of the same page, and CFL3D's own finest mesh, are added for information. The seven programs differ by 1 % in lift and 1.6 % in drag. See [the sources](reference/SOURCES.md).

## Our calculation
| | |
|---|---|
| Solver | transonic solver, implicit method, Spalart-Allmaras (standard model), Airfoil Lab's face flux |
| Stream | Mach 0.15, Re 6 million, 10 degrees |
| Mesh | 196,608 cells, outer boundary 30 chords away with a vortex correction |
| Run | settled; 4,267 s with 8 processor threads |

## Result
"Reference" is CFL3D on 897 x 257 points unless the line says otherwise.

<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| 10 degrees: lift | 1.09 | 1.09 | -0.344 % | 1.00 % | agrees |
| 10 degrees: drag | 0.0123 | 0.0125 | +1.39 % | 2.00 % | agrees |
| 10 degrees: pressure coefficient, around the section | see figure | see figure | 0.0129 (mean of 511 of 513 points) | 0.0200 | agrees |
| 10 degrees: friction coefficient, upper side, 0.02 to 0.98 chord | see figure | see figure | 2.07 % (mean of 171 points) | 3.00 % | agrees |
| 10 degrees: lift against the mean of the seven programs | 1.09 | 1.09 | -0.580 % | for information |  |
| 10 degrees: drag against the mean of the seven programs | 0.0124 | 0.0125 | +1.02 % | for information |  |
| 10 degrees: lift against CFL3D's finest mesh, 14.7 million cells | 1.09 | 1.09 | -0.344 % | for information |  |
| 10 degrees: drag against CFL3D's finest mesh, 14.7 million cells | 0.0122 | 0.0125 | +2.21 % | for information |  |
| 10 degrees, mesh check: drag on 196,608 cells against 49,152 | 0.0133 | 0.0125 | -6.31 % | for information |  |
<!-- end of results -->

Limits: the common ones for a comparison with another program ([list](../../README.md)), written down before the run.

![Wall pressure and friction](results/wall.png)

## What to keep in mind
- **This is not independent evidence for the drag.** One constant of the face flux (0.15) was chosen in November 2026 on this section, at this Mach and Reynolds number, by comparing with the same site at 0, 10 and 15 degrees.
- **The mesh is not fine enough to be sure.** With the last refinement the drag still fell by 6 %; whether it would fall further, this case does not show. Against CFL3D's finest mesh ours is 2.2 % too high.
- With the [SST model](../naca0012_re6m_nasa_codes/README.md) the excess of drag at the same angle is larger, 3.5 %, and grows towards the largest lift. This model was run at 10 degrees only.
- CFL3D's outer boundary is almost 500 chords away, ours 30; both apply a vortex correction there.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables and compared a sample of the reference values with their source. The corrections asked for were made the same day and have not been reviewed again.

## Repeat it
From the repository's folder, about 70 minutes with 8 processor threads:

```
bash Validation/transonic/naca0012_10deg_nasa_codes_sa/setup/run.sh my_results 8 10
```
