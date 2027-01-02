# RAE 2822, Case 9, with the explicit method

**In one sentence:** the older explicit method of Airfoil Lab gives lift, drag and shock close to the wind tunnel, but its equations had not settled after 500,000 to 750,000 steps, so these numbers prove nothing; use the implicit method, which settles in minutes.

## What is tested
The same flow as in [Case 9 with the implicit method](../rae2822_case9/README.md): a supercritical section with a strong shock. Here the flow is driven to rest by many small explicit steps on the graphics card.

## The reference
Cook, McDonald and Firmin, AGARD AR-138 (1979). See [the sources](reference/SOURCES.md).

## Our calculation
| | |
|---|---|
| Solver | transonic solver, explicit steady method ("Standard explicit" in Airfoil Lab), SST, plain face flux |
| Flow | Mach 0.734, 2.79 degrees, Re 6.5 million, transition fixed at 3 % of the chord |
| Meshes | 331,776 and 822,528 cells, the finer one refined at the shock |
| Runs | 697,800 steps in 20 minutes; 750,000 in 43; 500,000 in 40 (later version), on one RTX 3080 |

## Result
The run on the finer mesh with the later version of the program.

<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Normal force | 0.803 | 0.799 | -0.447 % | 5.00 % | agrees |
| Drag | 0.0168 | 0.0175 | +4.19 % | 10.0 % | agrees |
| Pitching moment about the quarter chord | -0.0990 | -0.0901 | +0.00891 | 0.0100 | agrees |
| Shock position, upper side | 0.597 chord | 0.585 chord | -0.0119 chord | 0.0300 chord | agrees |
| Pressure coefficient, all taps | see figure | see figure | 0.0340 (mean of 102 points) | 0.0500 | agrees |
| Normal force, against the tunnel's value corrected for its walls | 0.786 | 0.799 | +1.69 % | for information |  |
| Pitching moment, against the tunnel's value corrected for its walls | -0.0948 | -0.0901 | +0.00471 | for information |  |
| Coarser mesh: normal force | 0.803 | 0.800 | -0.327 % | for information |  |
| Coarser mesh: drag | 0.0168 | 0.0175 | +4.35 % | for information |  |
| Coarser mesh: shock position | 0.597 chord | 0.585 chord | -0.0122 chord | for information |  |
<!-- end of results -->

Limits: the common ones ([list](../../README.md)), set after these runs.

![Wall pressure](results/pressures.png)

## What to keep in mind
- **Not settled.** Lift and drag had stopped moving, but the imbalance of the mass equation had fallen only to between a tenth and a twentieth of its value when the damping was switched on, and 0.6 to 0.7 % of the mass flow was still missing. The program itself did not accept any of the three runs.
- The numbers agree well with the tunnel, and with the settled flow of the implicit method within 1.3 % in lift and 1.9 % in drag. This is a hint, not a proof.
- The explicit runs use the plain face flux, the implicit ones the corrected flux. At this Mach number that matters little.
- The moment is inside its limit here and just outside in the settled calculation. Both are compared with the measured values as printed, which hold no correction for the tunnel walls although our angle does. Like against like, with the report's own correction (constants printed for Mach 0.725), our lift is 1.7 % too high and the moment 0.0047 off; we saw this only after the results were known ([more on it](../rae2822_case9/README.md)).
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables and compared a sample of the reference values with their source. The corrections asked for were made the same day and have not been reviewed again.

## Repeat it
In Airfoil Lab: load `setup/rae2822.dat`; Compressible CFD, steady pseudo-time, "Standard explicit", fine mesh, constant viscosity, Mach 0.734, 2.79 degrees, Re 6.5 million, transition at 0.03 on both sides, 750,000 steps. It needs an NVIDIA card.
