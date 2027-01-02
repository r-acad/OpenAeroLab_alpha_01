# Decaying vortices

**In one sentence:** on 128 cells a side the vortices lose their energy at the exact rate within 0.02 %; on coarse meshes the scheme adds friction of its own, 23 % on 16 cells.

## What is tested
Four vortices in a box turn and die away by friction alone. The flow changes in time, so this tests the march in time together with convection, friction and pressure. A scheme that adds friction of its own makes the vortices die too fast.

## The reference
Taylor and Green's exact solution ([sources](reference/SOURCES.md)).

## Our calculation
| | |
|---|---|
| Equations | unsteady, laminar, incompressible; viscosity 0.01, density 1 |
| Box | 1 x 1, periodic both ways, cells distorted by a tenth of the box in a smooth wave |
| Scheme | the solver's default: second-order upwind convection, first-order time steps, pressure and velocity solved together |
| Runs | 16, 32, 64, 128 cells a side to time 0.5; the time step falls with the square of the cell size, 0.0025 on 32 cells |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Rate of decay of the energy, 128 cells a side | 1.58 | 1.58 | +0.0194 % | 1.00 % | agrees |
| Order of its error, 64 to 128 cells a side: short of 2 by | 0 | 0 | 0 | 0.200 | agrees |
| Rate of decay, 64 cells a side | 1.58 | 1.58 | +0.245 % | for information |  |
<!-- end of results -->

Limits: written before the runs of October 2026: 1 % for the rate on 128 cells a side, and an order of at least 1.8 from 64 to 128. More than 2 is allowed, so the table shows by how much the order falls short.

| cells a side | time step | error of the rate, today | October |
|---|---|---|---|
| 16 | 0.01 | +23.3880 % | +23.3880 % |
| 32 | 0.0025 | +2.6455 % | +2.6455 % |
| 64 | 0.000625 | +0.2446 % | +0.2446 % |
| 128 | 0.000156 | +0.0194 % | +0.0194 % |

The order from 64 to 128 cells is 3.66. That is more than the designed 2: the friction that an upwind scheme of this kind adds falls, in theory, with the third power of the cell size, faster than its other errors.

![Energy in time, and the error of its rate](results/decay.png)

## What to keep in mind
- Errors of space and time can cancel in one number. October's runs with a time step four times shorter gave +0.2633 % on 64 and +0.0240 % on 128 cells. So on the finest mesh the cells make about +0.026 % and the time step about -0.006 %: they cancel in part, but the error stays far inside its limit either way.
- Use a fine mesh for free vortices: on 16 cells across four vortices the energy falls a quarter too fast.
- In October a first run on 128 cells stopped early: in a box without an outlet, rounding errors of the mass balance piled up. A setting for such boxes was added (the script uses it), and the set was run again. Those are the values shown.
- The plan, the limits and the runs of October were reviewed independently.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables, compared a sample of the reference values with their source, traced a sample of our numbers to the raw files, worked out derived figures again and read the set-up.

## Repeat it
Ten to fifteen minutes, from the repository's folder:

```
julia --startup-file=no --threads=4 --project=solvers/pbcav_s1030/src/pbcav Validation/code_verification/taylor_green/setup/run.jl my_results
```
