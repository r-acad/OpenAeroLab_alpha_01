# Hydrofoil solver: how fast the error falls on finer meshes

**In one sentence:** the flow without friction and the forming of vapour are second order on every mesh, as designed; the turbulence quantities, the walls, the outer boundaries and the wake line are not, unless optional switches are turned on. The walls, and with friction the seam of the strip of mesh behind the edge, are not even then. Laminar friction and condensing vapour miss the limit as well, partly through the test itself.

## What is tested
Whether the solver solves its own equations correctly. For a made-up flow the exact answer is known in each cell. When the cells are halved, the error must fall to a quarter (order 2). A part with a lower order is less accurate than it could be.

## The reference
The made-up flows themselves. See [the sources](reference/SOURCES.md).

## Our calculation
| | |
|---|---|
| Solver | the hydrofoil solver's own equations, one part at a time. One setting differs from normal use: the limiter was made idle (its constant is 1000, normally 5). With 5 the flow without friction and the forming of vapour were run again on the curved mesh; the lowest orders are 1.95 and 1.93, nearly those of the table |
| Meshes | a square with 32, 64, 128 and 256 cells a side: even, stretched, and curved with slanted cells; for the wake line and the seam a small mesh of two blocks, 80 to 640 cells along |
| Order | from the mean square error on the two finest meshes; the table gives the lowest over all quantities and meshes |
| Runs | all solved to round-off with the solver's exact matrix |
| Not tested | turbulence at a wall. The turbulence parts have a made-up wall distance and no wall; the wall part is laminar, at Reynolds number 20 |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Flow without friction | 2.00 | 1.96 | -0.0400 | 0.200 | agrees |
| Vapour forming | 2.00 | 1.93 | -0.0700 | 0.200 | agrees |
| Laminar friction (see the first remark) | 2.00 | 1.35 | -0.650 | 0.200 | **does not agree** |
| Vapour condensing (see the first remark) | 2.00 | 1.51 | -0.490 | 0.200 | **does not agree** |
| With the Spalart-Allmaras turbulence model | 2.00 | -0.0700 | -2.07 | 0.200 | **does not agree** |
| With the SST turbulence model | 2.00 | 0.110 | -1.89 | 0.200 | **does not agree** |
| At a wall | 2.00 | 1.57 | -0.430 | 0.200 | **does not agree** |
| At the outlet | 2.00 | 1.52 | -0.480 | 0.200 | **does not agree** |
| At the far field | 2.00 | 1.42 | -0.580 | 0.200 | **does not agree** |
| At a frictionless outer wall | 2.00 | 1.44 | -0.560 | 0.200 | **does not agree** |
| Across the wake line, without friction | 2.00 | 1.55 | -0.450 | 0.200 | **does not agree** |
| Across the wake line, with friction | 2.00 | 1.01 | -0.990 | 0.200 | **does not agree** |
| Across the seam of the strip behind the edge, without friction | 2.00 | 1.90 | -0.100 | 0.200 | agrees |
| Across the seam of the strip behind the edge, with friction | 2.00 | 1.75 | -0.250 | 0.200 | **does not agree** |
| Eddy viscosity variable itself, optional switches on | 2.00 | 1.95 | -0.0500 | for information |  |
| k and omega themselves, optional switches on | 2.00 | 1.91 | -0.0900 | for information |  |
| At a wall, switches on | 2.00 | 1.62 | -0.380 | for information |  |
| At the outlet, switches on | 2.00 | 1.95 | -0.0500 | for information |  |
| At the far field, switches on | 2.00 | 2.03 | +0.0300 | for information |  |
| Across the wake line with friction, switches on | 2.00 | 1.96 | -0.0400 | for information |  |
<!-- end of results -->

Limits: written before the runs: order between 1.8 and 2.2 for every quantity. The table shows the lowest order of each part. Four orders are too high and miss the limit as well, all with the switches on: 2.26 for the speed along y and 2.23 for omega with the SST model, 2.21 for the speed along y with Spalart-Allmaras (all on the square mesh), and 2.30 for the speed along y at the frictionless wall. The density at the far field lies on the limit, 2.20.

![Error against mesh](results/errors.png)

## What to keep in mind
- **Laminar friction and condensing vapour fail partly through the test itself.** All four sides were held, so at low speed the mean pressure is hardly fixed, and a tiny offset in density remains. Without this offset the laminar orders are 1.78 to 2.03. For condensing vapour 1.54 to 1.65 remain; a closer look attributes them to the same effect.
- **The turbulence quantities are carried along with first-order accuracy, and their diffusion is wrong on slanted cells.** On the curved mesh the error hardly falls at all (order 0.05 and 0.13) and spoils the speeds too. Two switches repair it: order 1.95 for the eddy viscosity variable and 1.91 for k and omega. The density then still shows the effect of the first remark (1.39). These orders were made with a form of the first switch that is meant for such tests only (`tconv=2`), because in a real flow it can make k negative. The form for real flows (`tconv=1`) was run on the curved mesh only: 1.98 for the eddy viscosity variable, 1.92 for k, 2.07 for omega.
- **The switches are off as delivered** (`tconv`, `tdiff`, `cutfix`, `bface`, `wallp`, `wallv`, `wallt` in the solver's list). With all seven on (and `tconv=1`) the lift of a finished design rose by 0.07 % and the drag did not change. On the Clark-Y the loads moved by more: at 4 degrees the lift rose by 0.4 % and the drag fell by 0.6 %; at 8 degrees with vapour the lift rose by 0.3 % and the drag by 1.15 %.
- **At the walls the density stays at about 1.6 even with the switches.** In the inner three quarters of the mesh this is an offset of the mean density: without it the order there is 1.91 to 1.96. Where the offset comes from is open.
- At the outlet, the far field and the frictionless wall the inner three quarters of the mesh are second order (1.94 to 2.05); only the rows near the boundary are not. At a wall the speeds are (1.90 to 2.12), the density is not (1.62 to 1.66). Across the wake line with friction the speed along x is not either (1.44).
- **The seam** joins the strip of mesh behind the edge to the rest. It was tested with the other parts on 11 December 2026 and was missing on this page until 2 January 2027. Without friction it is second order (1.90 to 1.94), with friction the density falls with 1.75 only. The cause is open; the switch for the wake line does not change it.
- A part that misses its limit guards nothing any more. A viscosity 1 % too large lowers the order of the laminar part further (the second reviewer tried it), but its row would read "does not agree" as it does now.
- The order in time is tested [in its own case](../hydrofoil_time_step_order/README.md). The switches were reviewed independently, the study itself was not at that time.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables and read the set-up. On 2 January 2027 a second one worked out the sources of the made-up flows and the lowest orders again. The corrections asked for were made the same day and have not been reviewed again.

## Repeat it
For one part, from the repository's folder (the 256-cell mesh takes some minutes):

```
julia --startup-file=no --threads=4 --project=src Validation/code_verification/hydrofoil_made_up_flow/setup/made_up_flow.jl mine case=c_sa mesh=curved levels=32,64,128 switches=tconv=2,tdiff=1
```

Tried with the public version on 1 January 2027, each with `mesh=curved levels=32,64` and about 2 minutes long: the flow without friction (`case=a_euler`), and the Spalart-Allmaras flow with the two switches as above. Both give the same errors as our table.
