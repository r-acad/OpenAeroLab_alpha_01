# Hydrofoil solver: order of the time scheme

**In one sentence:** the default scheme is first order and the optional one second order, also in a moving flow with vapour, as designed; without its correction step the second-order scheme falls back to first order in lift, drag, density and composition. The order of the lift cannot be read: its error stops falling at 3e-7.

## What is tested
How the error of an unsteady calculation falls with the time step. One moving cavity flow is marched over the same short time with 4, 8 and 16 steps and compared with a march of 64 steps. The mesh is the same in all of them, so the error of the cells drops out. All marches come from the same program, so a wrong factor in the time term, a clock that runs too fast or too slow, would not show: the orders would stay the same. A partial answer comes from the same test: what the solver counts as stored in a cell agrees with the matrix of its time term to 3.6e-13 of the largest entry.

## The reference
The order each scheme is designed for ([sources](reference/SOURCES.md)).

## Our calculation
| | |
|---|---|
| Flow | a NACA 66(mod)-312 section with a vapour sheet whose lift is falling; stand-in liquid (100 times denser than its vapour); cavitation number 0.842 at the outlet |
| Mesh | 384 x 64 cells in a tunnel |
| Time | 0.04 chord times in steps of 0.01, 0.005 and 0.0025 |
| Schemes | one step back (the default), two steps back, each with and without one correction a step |
| Version | private version of 25 November 2026; the test is now public with the solver |

## Result
The order between the two shortest steps:

<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| First-order scheme (the default): lift | 1.00 | 0.990 | -0.0100 | 0.200 | agrees |
| First-order scheme (the default): drag | 1.00 | 1.01 | +0.0100 | 0.200 | agrees |
| First-order scheme (the default): vapour volume | 1.00 | 1.01 | +0.0100 | 0.200 | agrees |
| First-order scheme (the default): density | 1.00 | 0.970 | -0.0300 | 0.200 | agrees |
| First-order scheme (the default): composition | 1.00 | 0.980 | -0.0200 | 0.200 | agrees |
| Second-order scheme: drag | 2.00 | 1.81 | -0.190 | 0.200 | agrees |
| Second-order scheme: vapour volume | 2.00 | 2.07 | +0.0700 | 0.200 | agrees |
| Second-order scheme: density | 2.00 | 2.04 | +0.0400 | 0.200 | agrees |
| Second-order scheme: composition | 2.00 | 2.08 | +0.0800 | 0.200 | agrees |
| Second-order scheme: lift (see the remark) | 2.00 | 0.130 | -1.87 | 0.200 | **does not agree** |
| Second-order scheme without its correction: lift | 1.00 | 0.930 | -0.0700 | for information |  |
| Second-order scheme without its correction: drag | 1.00 | 0.790 | -0.210 | for information |  |
| Second-order scheme without its correction: vapour volume | 1.00 | 1.95 | +0.950 | for information |  |
<!-- end of results -->

Limits: written before the test: first order between 0.8 and 1.2; second order above 1.6 in two of the three loads. By that limit the two shorter steps pass; between the two longer ones the drag of the first-order scheme has 0.78 and misses it. A third expectation, that the second-order scheme without its correction stays below 1.4, holds for lift and drag and fails for the vapour volume (1.95). The table uses the tighter common limit of 0.2; by it the lift of the second-order scheme fails, so the verdict is "partly". All orders, also of the coarser pair, stand in [results/orders.csv](results/orders.csv).

![Error against the time step](results/order.png)

## What to keep in mind
- **The lift error of the second-order scheme stops falling** at 3e-7: 2.3e-5, 3.4e-7 and 3.1e-7 at the three steps. It may change its sign there; the test prints sizes only, so this is a guess. An order cannot be read from that. The limit asked for two of the three loads for this reason.
- **The correction matters.** Each step solves a linearised equation once. What that leaves out is a first-order error, and one correction removes it. Use the second-order scheme with it (`tscheme=bdf2 tcorr=1`).
- At the step 0.01 the second-order scheme is already more accurate in lift and drag than the first-order one at 0.0025, but not in the volume of vapour.
- The march that serves as reference has only four times the steps of the finest run. Against it a perfect second-order scheme would read 2.07, not 2.00, between the two shortest steps. The vapour volume reads just that.
- The case says nothing about the error of the cells; [the made-up flows](../hydrofoil_made_up_flow/README.md) do.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables and read the set-up. On 2 January 2027 a second one worked out the orders again and read the printout of the test. The corrections asked for were made the same day and have not been reviewed again.

## Repeat it
About an hour; see [setup/run.md](setup/run.md). The starting flow of November is not in the repository, so the numbers will differ, the orders should not.
