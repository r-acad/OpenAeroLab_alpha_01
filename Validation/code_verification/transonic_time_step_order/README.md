# Order of the time scheme of the transonic solver

**In one sentence:** when the flow changes smoothly, halving the time step divides the error in time by four, as designed (orders 2.00 to 2.02); right after a sudden jump it does not, probably because the steps do not follow the sound that the jump sends out.

## What is tested
How the error of an unsteady calculation falls with the time step. The same flow is followed to the same time with five time steps on one mesh; the distance between neighbouring runs shows the order. Two exact properties are checked as well: a step of infinite length must be a step of the steady method, and a run that is stopped, written to a file and continued must give the same numbers as one in a single piece. All this compares the program with itself. A wrong factor in the time term, a clock that runs too fast or too slow, would not show: the order would still be 2, and the two exact checks would not see it either.

## The reference
Theory: second order, and exact equality ([sources](reference/SOURCES.md)).

## Our calculation
| | |
|---|---|
| Flow | NACA 0012, Mach 0.3, Re 100,000, SST model; the settled flow at 4 degrees is turned to 6 degrees at one blow |
| Mesh | a small one around the section; its error is the same in all runs and drops out |
| Time steps | 0.1, 0.05, 0.025, 0.0125 and 0.00625 chord times, over one chord time; each step is solved until 1e-8 of its imbalance is left |
| Right after the blow | the runs start with the blow |
| Smooth change | the runs start two chord times after the blow, all from one state |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Smooth change: order in lift, three shortest steps | 2.00 | 2.01 | +0.0139 | 0.200 | agrees |
| Smooth change: order in drag, three shortest steps | 2.00 | 2.00 | -0.00160 | 0.200 | agrees |
| Smooth change: order in velocity in all cells, three shortest steps | 2.00 | 2.02 | +0.0168 | 0.200 | agrees |
| Smooth change: order in eddy viscosity in all cells, three shortest steps | 2.00 | 2.01 | +0.0124 | 0.200 | agrees |
| Right after the blow: order in lift, three shortest steps | 2.00 | -0.108 | -2.11 | 0.200 | **does not agree** |
| Right after the blow: order in drag, three shortest steps | 2.00 | -0.0772 | -2.08 | 0.200 | **does not agree** |
| Right after the blow: order in velocity in all cells, three shortest steps | 2.00 | 2.05 | +0.0496 | 0.200 | agrees |
| Right after the blow: order in eddy viscosity in all cells, three shortest steps | 2.00 | 1.52 | -0.478 | 0.200 | **does not agree** |
| A step of infinite length against a step of the steady method, largest relative difference | 0 | 0 | 0 | 1.00e-09 | agrees |
| Run cut in two and continued from a file: values that differ | 0 | 0 | 0 | 0 | agrees |
<!-- end of results -->

Limits: written before the runs.

![Difference between runs against the time step](results/order.png)

## What to keep in mind
- **The first plan of this test failed, and we show it.** It had only the runs right after the blow. Within the first 0.02 chord times the lift jumps from 0.84 to 0.97 and then swings while it falls. Theory promises second order only if the flow changes smoothly within a step. The second part was added after that, with the same limit, and written down before it was run.
- So after a sudden jump, shorter steps did not bring the lift closer. Steps short enough to follow the sound probably would; no run shows it. A flow that changes slowly, such as a swinging shock, should not be touched by this; it is not tested here.
- The distance in lift is 0.0002 already at steps of 0.1 chord times when the change is smooth.
- One mesh and one flow; no moving mesh.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables and read the set-up. On 2 January 2027 a second one worked out the orders again and asked for the remark on the clock. The corrections were made the same day and have not been reviewed again.

## Repeat it
About five minutes with two processor threads, from the repository's folder:

```
julia --startup-file=no --threads=2 --project=src Validation/code_verification/transonic_time_step_order/setup/run.jl my_results
```
