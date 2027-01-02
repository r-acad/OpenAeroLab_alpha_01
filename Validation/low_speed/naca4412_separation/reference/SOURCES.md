# Sources

**Coles, D. and Wadcock, A. J.: Flying-Hot-Wire Study of Flow Past an NACA 4412 Airfoil at Maximum Lift. AIAA Journal 17(4), April 1979, pages 321 to 329**, <https://doi.org/10.2514/3.61127>. The data are described in Wadcock, A. J.: Structure of the Turbulent Separated Flow Around a Stalled Airfoil, NASA-CR-152263, February 1979, free at <https://ntrs.nasa.gov/citations/19790012839>.

**NASA Langley Research Center, Turbulence Modeling Resource: 2D NACA 4412 Airfoil Trailing Edge Separation.** <https://tmbwg.github.io/turbmodels/naca4412sep_val.html>. All numbers were taken from its data files, not from the papers.

| File | From | How |
|---|---|---|
| `pressure.csv` | `naca4412.cp.expt.dat` | taken over; cut into upper and lower side at the nose |
| `loads.csv` | the same file | lift: the pressures summed round the section; separation: the first of the six lines with backward flow in the velocity file |
| `layer.csv` | `exp.profiles.new.dat`, velocities on six lines across the layer | displacement and momentum thickness worked out from the velocities, with one rule for the tunnel, CFL3D and ours |
| CFL3D in `../results/` | `n4412_cfl3d_cp_sst.dat`, `n4412_cfl3d_cfupper_sst.dat`, the page's velocity file, and lift and drag printed on the page | taken over |
| `../setup/naca4412.dat` | the formula of the NACA four-digit sections | the trailing edge closed to a point |

**Griffin and others: the stall correction.** arXiv 2610.33268, 2026, <https://arxiv.org/abs/2610.33268>. Only its constant is used here.
