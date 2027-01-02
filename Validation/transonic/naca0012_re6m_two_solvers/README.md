# NACA 0012, Re 6 million: the transonic against the low-speed solver

**In one sentence:** two programs of this repository that share the turbulence model but neither equations, mesh nor method give the same lift within 1 % up to the largest lift, which speaks for both; in drag they differ by 7 %, and there the transonic solver is the higher one.

## What is tested
Whether the numbers come from the flow model or from the program. The low-speed solver treats the fluid as incompressible and solves for pressure and velocity; the transonic solver treats it as a gas and follows density, momentum and energy. At Mach 0.15 both should give nearly the same flow.

## The reference
This repository's low-speed solver (`solvers/pbcav_s1030`) with the SST model. See [the sources](reference/SOURCES.md).

## The two calculations
| | Transonic solver | Low-speed solver |
|---|---|---|
| Fluid | gas, Mach 0.15 | incompressible |
| Turbulence | SST, turbulent from the nose | SST, turbulent from the nose |
| Mesh | 196,608 cells | 73,728 cells (Airfoil Lab's Standard mesh) |
| Runs | 10 degrees settled; then the angle raised slowly to 19.5 degrees | seven angles, 10 and 15 to 20 degrees, all settled; 20 degrees started from the flow at 19, the others from nothing |
| Time | 4,598 s and about 3 hours on 4 processor threads | 51 to 92 s an angle (10 to 18 degrees) on one RTX 3080 |

## Result
"Reference" is the low-speed solver, "ours" the transonic one.

<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Lift at the same angle, 10 to 17 degrees | see figure | see figure | 0.359 % (mean of 4 points) | 1.00 % | agrees |
| Lift at 18 and 19 degrees, past the largest lift | see figure | see figure | +2.38 % (largest of 2 points) | for information |  |
| Largest lift | 1.61 | 1.62 | +0.924 % | 2.00 % | agrees |
| Angle of the largest lift | 18.0 degrees | 17.9 degrees | -0.140 degrees | 0.500 degrees | agrees |
| Drag at 10 degrees | 0.0120 | 0.0128 | +6.91 % | 2.00 % | **does not agree** |
| of it, drag from the pressure | 0.00597 | 0.00656 | +9.99 % | for information |  |
| of it, drag from the friction | 0.00600 | 0.00623 | +3.85 % | for information |  |
| Pitching moment at 10 degrees | 0.00668 | 0.00912 | +0.00244 | 0.00200 | **does not agree** |
| Pressure coefficient at 10 degrees, around the section | see figure | see figure | 0.0200 (mean of 384 points) | 0.0200 | agrees |
<!-- end of results -->

Limits: none was written before the runs, so the common limits for a comparison with another program apply ([list](../../README.md)).

![Lift, wall pressure and friction](results/lift_and_pressure.png)

## What to keep in mind
- **The drag differs by 7 % at 10 degrees,** more in the part from the pressure (10 %) than in the friction (4 %). NASA's turbulence site gives 0.01236 for this flow ([that comparison](../naca0012_re6m_nasa_codes/README.md)): the transonic solver lies above it, the low-speed solver below. Neither is right within 2 %.
- Mach 0.15 by itself raises the lift by about 1 % against an incompressible flow. So part of the small lift difference is real, and the two programs could be up to 1 % apart in the other direction.
- The lift of the transonic solver is read while the angle rises. That reads 0.4 to 0.7 % too high near the largest lift.
- Past the largest lift, at 19 degrees, the two part by 2.4 %. At 20 degrees the low-speed solver's lift has fallen to 1.247; our rising angle ended at 19.5, so there is nothing to compare it with.
- The section is the same in both, the NACA 0012 with closed trailing edge in NASA's scaled form (11.9 % thick); only the points that describe it differ.
- The two solvers share the turbulence model and its constants. An error of that model is not seen here. For that, see [the comparison with the wind tunnel](../naca0012_re6m_largest_lift/README.md).
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables and worked out derived figures again. The corrections asked for were made the same day and have not been reviewed again.

## Repeat it
The transonic runs: `setup/run.sh` of [the case with the wind tunnel](../naca0012_re6m_largest_lift/README.md), the same runs. The low-speed runs, on an NVIDIA card, from the repository's folder:

```
julia --project=third_party/JXfoil Validation/tools/run_low_speed.jl transonic/naca0012_re6m_two_solvers my_results
```
