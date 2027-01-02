# Order of the time scheme

**In one sentence:** each halving of the time step halves the error in time: the orders are 0.995, 0.995, 0.986 for the two velocities and the pressure; 1 is the design.

## What is tested
How the error of an unsteady calculation falls with the time step. The same flow is marched to the same time with five time steps on one mesh. The error of the cells is the same in all five, so it drops out of the differences.

## The reference
Theory: first order ([sources](reference/SOURCES.md)).

## Our calculation
| | |
|---|---|
| Equations | unsteady, laminar, incompressible; viscosity 0.01, density 1 |
| Flow | a made-up flow in a periodic box whose strength swings with time; 32 x 32 distorted cells |
| Runs | to time 0.5 (half a period) with time steps 0.02, 0.01, 0.005, 0.0025 and 0.00125; the last one twice, the second time with goals ten times tighter |
| Scheme | the solver's default: implicit, one step back, pressure and velocity solved together |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Order of u, time steps 0.005, 0.0025 and 0.00125 | 1.00 | 0.995 | -0.00542 | 0.100 | agrees |
| Order of v, time steps 0.005, 0.0025 and 0.00125 | 1.00 | 0.995 | -0.00541 | 0.100 | agrees |
| Order of the pressure, time steps 0.005, 0.0025 and 0.00125 | 1.00 | 0.986 | -0.0137 | 0.100 | agrees |
| What the iterations leave, share of the smallest difference | 0 | 2.86e-08 | +2.86e-08 | 0.0100 | agrees |
<!-- end of results -->

Limits: written before the runs of October 2026: order between 0.9 and 1.1 at the shortest steps, and iterations that leave at most 1 % of the smallest difference.

![Difference between runs against the time step](results/order.png)

## What to keep in mind
- **First order is modest.** It is right for a march to a steady flow. For a flow that truly swings, take short steps and check them by halving.
- The case says nothing about the error of the cells; [the periodic box](../mms_periodic_box/README.md) does.
- October's runs gave the same orders, 0.995, 0.995 and 0.986.
- The plan, the limits and the runs of October were reviewed independently.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables, traced a sample of our numbers to the raw files, worked out derived figures again and read the set-up.

## Repeat it
About four minutes, from the repository's folder:

```
julia --startup-file=no --threads=4 --project=solvers/pbcav_s1030/src/pbcav Validation/code_verification/time_step_order/setup/run.jl my_results
```
