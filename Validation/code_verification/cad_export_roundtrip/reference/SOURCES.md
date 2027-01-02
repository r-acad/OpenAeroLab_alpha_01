# Sources

The reference is the section's own curve, a B-spline that the program keeps with its control points and knots: `../setup/naca4412.nurbs.json` and `../setup/naca652415.nurbs.json`. No values of others are used.

| File | From | How |
|---|---|---|
| `section_curve.csv` | `../setup/naca4412.nurbs.json` | 51 points of the curve, evaluated by de Boor's rule, in mm at a chord of 1000 mm |

The files were read with OpenCascade, the open-source CAD library (<https://www.opencascade.com>), through Gmsh 4.15.2 (<https://gmsh.info>; Geuzaine, C. and Remacle, J.-F.: Gmsh: a three-dimensional finite element mesh generator with built-in pre- and post-processing facilities. International Journal for Numerical Methods in Engineering 79, 2009, pages 1309 to 1331).
