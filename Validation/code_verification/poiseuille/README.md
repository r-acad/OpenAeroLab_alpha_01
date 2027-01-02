# Flow through a channel, driven by a constant force

**In one sentence:** the computed speed lies above the exact parabola by the square of the cell size, 0.000244 on 64 cells, which is the error that theory gives for this scheme, to 1e-11.

## What is tested
A constant force drives a flow between two walls. In the steady state the friction on the walls balances the force. This tests the friction term and the treatment of walls, and nothing else: convection drops out.

## The reference
The exact parabola, and the answer that the scheme itself should give on square cells, worked out by hand ([sources](reference/SOURCES.md)).

## Our calculation
| | |
|---|---|
| Equations | steady, laminar, incompressible; viscosity 0.01, density 1, force 0.08 |
| Box | 1 x 1, square cells, periodic along the channel |
| Scheme | the solver's default: second-order upwind convection, pressure and velocity solved together |
| Runs | 8, 16, 32, 64 cells a side, from rest until nothing changes; all settled |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Order of u, 32 to 64 cells a side, worst cell | 2.00 | 2.00 | 0 | 0.200 | agrees |
| Largest distance of u from the scheme's own exact answer, all meshes | 0 | 9.77e-12 | +9.77e-12 | 1.00e-09 | agrees |
| Largest speed across the channel (exact: none) | 0 | 2.33e-15 | +2.33e-15 | 1.00e-09 | agrees |
| Largest difference of pressure (exact: none) | 0 | 1.23e-14 | +1.23e-14 | 1.00e-09 | agrees |
| Largest error of u on 64 cells a side, today against October's solver | 0.000244 | 0.000244 | 0 % | for information |  |
<!-- end of results -->

Limits: written before the runs of October 2026: order at least 1.8, and 1e-9 for the other three rows.

![Speed across the channel, and the error](results/channel.png)

## What to keep in mind
- The first wording of the rule in October asked for the exact parabola. The scheme cannot give that, and the rule was replaced by the two used here before the runs that count.
- Laminar and without convection: a narrow test.
- The plan, the limits and the runs of October were reviewed independently.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables, traced a sample of our numbers to the raw files, read the set-up and repeated a part of the calculation with the same result.

## Repeat it
Three to ten minutes, from the repository's folder:

```
julia --startup-file=no --threads=4 --project=solvers/pbcav_s1030/src/pbcav Validation/code_verification/poiseuille/setup/run.jl my_results
```
