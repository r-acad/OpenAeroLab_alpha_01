# One answer, several ways to it

**In one sentence:** the solver's two procedures give the same flow, to 5e-09 of its error, and neither the time step nor the steady mode moves the answer by more than one part in ten million.

## What is tested
A settled flow is the solution of one set of equations. It must not depend on how the program gets there. Three checks: velocity and pressure solved together (the default) against one after the other; very small against very large time steps; the steady mode that Airfoil Lab uses against the patient march in time.

## The reference
The program itself by its other procedure ([files](reference/SOURCES.md)). That shows that the procedures agree, not that the answer is right; the other cases of this area do that.

## Our calculation
| | |
|---|---|
| Two procedures | the closed and the periodic box with a made-up exact flow ([one](../mms_closed_box/README.md), [two](../mms_periodic_box/README.md)), 16 to 64 cells a side |
| Time steps | a box with a sliding lid at Reynolds number 100, 16 x 16 distorted cells, steps of 0.01 and 100, two relaxation factors, two ways to weigh the gradients |
| Steady mode | NACA 0012, Re 6 million, 14 degrees, turbulent, 73,728 and 127,232 cells, runs of 23 December 2026 on a graphics card |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Two procedures: errors of 6 box flows, largest relative difference | 0 | 5.18e-09 | +5.18e-09 | 0.00100 | agrees |
| Two procedures: box flows out of 6 that only one of them settles | 0 | 0 | 0 | for information |  |
| Time steps 0.01 and 100, two relaxations: largest difference of a flow rate | 0 | 5.46e-12 | +5.46e-12 | 1.00e-08 | agrees |
| Steady mode against march in time, NACA 0012, 73,728 cells: lift | 1.43 | 1.43 | +4.19e-07 % | for information |  |
| The same: drag | 0.0183 | 0.0183 | +5.74e-06 % | for information |  |
| The same on 127,232 cells: lift | 1.42 | 1.42 | +7.04e-08 % | for information |  |
| The same on 127,232 cells: drag | 0.0192 | 0.0192 | -6.79e-07 % | for information |  |
<!-- end of results -->

Limits: 1e-3 of the error between the two procedures and 1e-8 between the time steps, written before the runs of October 2026. The steady mode had no limit beforehand.

| box | cells a side | largest relative difference of the mean errors | largest difference of a velocity | one after the other |
|---|---|---|---|---|
| closed | 16 | 2.0e-12 | 3.0e-13 | settled |
| closed | 32 | 4.6e-12 | 2.4e-13 | settled |
| closed | 64 | 5.2e-09 | 3.8e-11 | settled |
| periodic | 16 | 1.5e-11 | 9.8e-13 | settled |
| periodic | 32 | 2.3e-11 | 6.7e-13 | settled |
| periodic | 64 | 4.9e-09 | 3.0e-11 | settled |

![Errors by both procedures](results/two_procedures.png)

## What to keep in mind
- The steady mode needed 47 s where the march in time needed 1674 s on 73,728 cells, and 121 s against 3909 s on 127,232.
- The airfoil's runs are of development versions of 23 December 2026; today's solver was run in the steady mode only, on a processor: lift 1.43330758 and drag 0.01828357 on 73,728 cells, against 1.43330758 and 0.01828357 by the march in time of December.
- One angle of one airfoil. Near the largest lift a flow can have more than one settled state; then two procedures may find two answers.
- Every box flow settled by both procedures.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables, traced a sample of our numbers to the raw files and read the set-up.

## Repeat it
About half an hour:

```
julia --startup-file=no --threads=4 --project=solvers/pbcav_s1030/src/pbcav Validation/code_verification/one_answer_several_ways/setup/run.jl my_results
```

The airfoil: the same page in Airfoil Lab (NACA 0012, Re 6 million, 14 degrees, turbulent), once with the setting `PB_MARCH=steady` and once without it, on a graphics card.
