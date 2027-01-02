# Zigzag pressures

**In one sentence:** inside the flow the computed pressure is as free of zigzag as the exact one, within 0.02 %; near walls and at the singular corners of the box with a sliding lid it is not, so the first rule written for this test was missed.

## What is tested
Solvers that keep velocity and pressure at the same points can let a pressure through that jumps up and down from cell to cell. The velocity does not feel it. The low-speed solver has a well-known cure. This case looks for what is left.

## The reference
The exact pressure of a made-up flow, put through the same measure ([sources](reference/SOURCES.md)). Its value must fall with order 2.

## Our calculation
| | |
|---|---|
| Flows | the settled flows of [the closed box](../mms_closed_box/README.md), [the periodic box](../mms_periodic_box/README.md) and [the box with a sliding lid](../cavity_re100/README.md) |
| Measure | the second derivatives of the pressure summed up twice, from cell to cell (sees a zigzag) and over two cells (blind to it): the difference over the first; a pure zigzag gives 1, a smooth pressure almost 0 |
| Counter-test | the closed box again with the cure switched off |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| First rule: order of the zigzag measure, closed box from the third cell on, 64 to 128 cells | 2.00 | -0.323 | -2.32 | 0.200 | **does not agree** |
| First rule: the same, box with a sliding lid, 129 to 257 cells | 2.00 | -0.228 | -2.23 | 0.200 | **does not agree** |
| Second rule: the same, closed box, inner square, 128 to 256 cells | 2.00 | 1.99 | -0.00618 | 0.200 | agrees |
| Zigzag measure on the inner square against the exact pressure's own, 256 cells | 0.000329 | 0.000329 | +0.0191 % | for information |  |
<!-- end of results -->

Limits: an order of at least 1.8, written before the runs of October 2026. After the first rule was missed, a second one was written, for the inner part of the closed box only, before its own runs.

![Zigzag measure against the mesh](results/zigzag.png)

## What to keep in mind
- **Near walls** the measure of the closed box stays between 0.05 and 0.09 from 32 cells on; from 64 cells on it rises. It comes from the cells next to the walls (the line of all cells in the figure leaves out only the first two cells at each wall). The errors of velocity and pressure still fall as they should ([the closed box](../mms_closed_box/README.md)).
- **With the sliding lid** the measure is 1.0, 2.1 and 2.4 on 65, 129 and 257 cells a side: it grows. The two upper corners, where the exact pressure has no limit, rule it. In October the same flows without small squares at these corners gave 0.087, 0.030 and 0.012, which falls, but with order 1.4 only.
- In the periodic box, which has no walls, the measure falls with order 1.99 and lies on that of the exact pressure.
- **The counter-test is not settled.** With the cure off the measure should be a hundred times larger. In October the box with the lid gave 1.0 with and without the cure, so the corners hide the difference. In the closed box the solver refuses to go on without the cure: on 128 cells at time 0, today as in October. On 64 cells it came to time 14.8 in October; that last flow had a measure of 0.90, 165 times the one with the cure, but it had not settled and does not count.
- The plan and October's runs were reviewed independently.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables, traced a sample of our numbers to the raw files and read the set-up.

## Repeat it
The runs of the three flows write `odd_even.csv`; the closed box with 256 cells takes about an hour. The counter-test takes some minutes:

```
julia --startup-file=no --threads=4 --project=solvers/pbcav_s1030/src/pbcav Validation/code_verification/odd_even_pressure/setup/closed_box.jl my_results 64 128 256
```
```
julia --startup-file=no --threads=4 --project=solvers/pbcav_s1030/src/pbcav Validation/code_verification/odd_even_pressure/setup/run.jl my_results 128
```
