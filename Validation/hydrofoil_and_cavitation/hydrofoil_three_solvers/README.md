# A hydrofoil section in three of our solvers

**In one sentence:** at the required lift the hydrofoil solver and the low-speed solver give the lowest pressure on the section within 0.006 at five of six conditions and within 0.04 at the sixth; at the same angle their drag differs by 1.6 % on average and 2.2 % at worst, but the hydrofoil solver gives 3.5 to 5 % more lift.

## What is tested
Vapour forms where the pressure is lowest, so a hydrofoil is designed by its lowest pressure. Two flow solvers of this project, written separately, and our panel method compute the same section. Where they differ, at least one is wrong. Where they agree, both may still be wrong: no measurement of this section exists.

## The reference
The low-speed solver on its Fine mesh, which has been compared with wind tunnels in [other cases](../../README.md). JXfoil, the panel method, stands beside it. See [the sources](reference/SOURCES.md).

## Our calculation
| | |
|---|---|
| Solver | hydrofoil solver, steady, no vapour, SA turbulence model, turbulent from the nose |
| Section | 10 % thick, designed with this solver for six conditions, with a plain flap set between -4 and +2 degrees |
| Stream | nearly incompressible water (Mach 0.02); lift 0.50, 0.26, 0.19, 0.37, 0.18, 0.13 at Re 3.5, 5, 6, 4, 6, 8 million |
| Mesh | 448 x 128 cells, outer boundary 30 chords away |
| Runs | all settled; 29 runs of the low-speed solver, all settled |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Lift at the same angle, six conditions | see figure | see figure | 4.02 % (mean of 6 points) | 1.00 % | **does not agree** |
| Drag at the same angle | see figure | see figure | 1.57 % (mean of 6 points) | 2.00 % | agrees |
| Lowest pressure coefficient at the required lift | see figure | see figure | 0.00865 (mean of 6 points) | 0.0200 | agrees |
| Lowest pressure coefficient, worst condition (the first, lift 0.50) | see figure | see figure | +0.0374 (largest of 6 points) | for information |  |
| Lift at the same angle, worst condition (the sixth) | see figure | see figure | +4.84 % (largest of 6 points) | for information |  |
| Angle for the required lift, degrees | see figure | see figure | 0.0967 (mean of 6 points) | for information |  |
| A later section, lowest pressure coefficient at the required lift | see figure | see figure | 0.00315 (mean of 6 points) | for information |  |
| Lowest pressure coefficient against JXfoil | see figure | see figure | 0.0504 (mean of 6 points) | for information |  |
| Angle for the required lift against JXfoil, degrees, worst condition | see figure | see figure | -1.07 (largest of 6 points) | for information |  |
<!-- end of results -->

Limits: the common ones of this folder ([list](../../README.md)). Before the runs only expectations had been written down; the low-speed solver was expected to give 2 to 10 % less lift, and it did.

![Three solvers](results/pressure.png)

![Flow at condition 1, low-speed solver](results/flow.png)

## What to keep in mind
- **Which lift is right is open.** On a similar section in a water tunnel the hydrofoil solver's lift was [5.5 % too high](../naca66mod_9pc_wetted/README.md), so the lower value is the better guess.
- **The consequence for design.** In the hydrofoil solver this section misses its pressure limit by 0.02 at condition 1 and by less than 0.003 at conditions 2 to 5. In the low-speed solver it misses by 0.059 and by 0.002 to 0.008. A later section was therefore designed to hold its limits in both solvers; there they agree within 0.006 at all six conditions.
- **JXfoil stands apart at condition 1** in the table above: it needs 1.1 degrees more for the same lift than the hydrofoil solver, and its lowest pressure is -0.78 against -0.54 and -0.58. The cause was found on 2 January 2027. This section ends in a closed edge, and the method JXfoil takes from XFOIL loses lift with friction there. With the repair it gives -0.59 to -0.60 at condition 1 and 1.26 degrees, against -0.58 and 1.21 in the low-speed solver; at the other five conditions the lowest pressures agree within 0.001. The repair is not in the published version yet, so the table still shows the old values.
- The two flow solvers do not use the same turbulence model (SA and SST), and the low-speed one is turbulent from 0.01 of the chord, not from the nose. Both change the lift by about 1 % or less here, but the sum of the differences has not been split.
- Conditions 2 to 6 of the low-speed solver come from one run each at a lift 0.003 lower, carried on with the slopes of the Standard mesh. At condition 1 this shortcut gives the same angle as a run at the lift itself.
- The comparison says nothing about when vapour really forms.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables and compared the lifts and Reynolds numbers of the six conditions with the published table. The raw files of the runs were not opened. The corrections asked for were made the same day and have not been reviewed again.

## Repeat it
The six outlines are in [`setup/`](setup), the scripts of the low-speed solver in `studies/ac75_third_opinion`. [`setup/run.sh`](setup/run.sh) holds commands for the hydrofoil solver. Our own runs went through a longer series of steps, down to Mach 0.02. The commands were run at condition 1 on 1 January 2027: they settle and give lift 0.507 instead of the 0.500 of the table. Their Mach number of 0.15 explains 1.1 % of it by the rule of Prandtl and Glauert.

The angles in `run.sh` are not those of the tables. The tables count from the section with its flap at zero, `run.sh` from the nose-to-tail line of the outline, which turns with the flap: by +0.45, -0.58, -0.63, -0.14, -0.75 and -1.00 degrees at conditions 1 to 6.
