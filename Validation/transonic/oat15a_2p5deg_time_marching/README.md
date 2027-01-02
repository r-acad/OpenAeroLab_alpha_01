# ONERA OAT15A at 2.5 degrees with the explicit method

**In one sentence:** the explicit method puts the shock 5 % of the chord too far back on two fine meshes, and its equations had not settled after 750,000 steps; the [implicit method](../oat15a_mean_pressures/README.md) gives nearly the same pressures and does settle.

## What is tested
The wall pressure of a modern transonic wing section with a blunt trailing edge, half a degree below the angle at which the shock begins to swing.

## The reference
Mean wall pressures measured by ONERA in the S3Ch tunnel, Mach 0.73, Re 3 million. No forces were measured. See [the sources](reference/SOURCES.md), which also state ONERA's conditions for passing the data on.

## Our calculation
| | |
|---|---|
| Solver | transonic solver, explicit steady method ("Standard explicit" in Airfoil Lab), SST, plain face flux |
| Flow | Mach 0.73, 2.5 degrees, Re 3 million, transition fixed at 7 % of the chord, 271 K |
| Meshes | 504,576 and 1,338,528 cells, refined at the shock |
| Runs | 750,000 steps each, 28 and 67 minutes on one RTX 3080 |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Pressure coefficient, all taps | see figure | see figure | 0.0343 (mean of 66 of 67 points) | 0.0500 | agrees |
| Shock position, upper side | 0.567 chord | 0.616 chord | +0.0491 chord | 0.0300 chord | **does not agree** |
| Coarser mesh: shock position | 0.567 chord | 0.614 chord | +0.0465 chord | for information |  |
<!-- end of results -->

Limits: the common ones ([list](../../README.md)), set after these runs.

![Wall pressure](results/pressures.png)

## What to keep in mind
- **Not settled.** 0.8 and 1.0 % of the mass flow was still missing at the end; on the coarser mesh the lift was still moving by 1.4 %. The program did not accept either run.
- The finer mesh moves the shock further back, away from the measurement. So the mesh is not the reason for the miss.
- Everywhere but between 0.5 and 0.65 of the chord the curves lie on the taps.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables and compared a sample of the reference values with their source.

## Repeat it
In Airfoil Lab: load `setup/onera_oat15a.dat`; Compressible CFD, steady pseudo-time, "Standard explicit", fine mesh, Mach 0.73, 2.5 degrees, Re 3 million, 271 K, transition at 0.07 on both sides, 750,000 steps. It needs an NVIDIA card.
