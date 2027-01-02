# Our hydrofoil section C97 in two of our solvers, six conditions

**In one sentence:** both solvers leave room at all six conditions before water boils, also with the angle 0.25° off, but the second solver reads the lowest pressure 0.007 to 0.009 lower and the drag 2.0 to 3.4 % higher, and its least room (0.0017) is smaller than that difference.

## What is tested
[C97](../../../designs/hydrofoil_C97/README.md) is a hydrofoil section we designed for the published conditions of an AC75 racing yacht. Water must not boil on it at six conditions, also with the angle 0.25° off. It was designed with the low-speed solver. Does a second solver, with other equations and another turbulence model, see the same room?

## The reference
Our own low-speed solver. This is a comparison of two programs, not a test against nature: nothing here was measured ([sources](reference/SOURCES.md)).

## Our calculation
| | |
|---|---|
| Second solver | hydrofoil solver of 31 December 2026 (conditions 3 and 5) and 1 January 2027 (the others); SA model, turbulent from the nose |
| First solver | low-speed solver, k-omega SST model, Fine mesh, turbulent from 0.01 chord |
| Fluid | water without vapour, nearly incompressible (Mach 0.05); the cavitation number is set high, the pressure is then compared with the limit |
| Mesh of the second solver | 448 x 128 cells, 256 of them along the section, outer edge 30 chords away |
| Run | three angles a condition, 0.25° apart; residual below 2 billionths of the start |
| Conditions | chord 0.5 m, depth 0.3 m, 37.8 to 48.2 knots |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Lowest pressure coefficient at the required lift | see figure | see figure | -0.00940 (largest of 6 points) | 0.0100 | agrees |
| Drag at the required lift | see figure | see figure | +3.42 % (largest of 6 points) | 2.00 % | **does not agree** |
| Lowest pressure coefficient, condition 1 (room 0.0157 and 0.0063) | -0.504 | -0.514 | -0.00940 | for information |  |
| Lowest pressure coefficient, condition 2 (room 0.0128 and 0.0050) | -0.367 | -0.375 | -0.00780 | for information |  |
| Angle for the required lift, degrees | see figure | see figure | -0.230 (largest of 6 points) | for information |  |
<!-- end of results -->

The limit for the pressure, 0.010, was written before the run. The limit for the drag is the common one for a comparison of programs.

**Room**: how far the lowest pressure coefficient stays above the value at which water boils.

<!-- room -->
| Condition | Lift | Reynolds number, million | Lowest allowed pressure coefficient | Room at the lift, first / second solver | Room, angle 0.25° more, first / second solver |
|---|---|---|---|---|---|
| 1 | 0.50 | 8.18 | -0.52 | 0.0157 / 0.0063 | 0.0114 / 0.0017 |
| 2 | 0.26 | 9.57 | -0.38 | 0.0128 / 0.0050 | 0.0097 / 0.0017 |
| 3 | 0.19 | 10.27 | -0.33 | 0.0129 / 0.0063 | 0.0098 / 0.0032 |
| 4 | 0.37 | 8.89 | -0.44 | 0.0176 / 0.0088 | 0.0144 / 0.0054 |
| 5 | 0.18 | 10.27 | -0.33 | 0.0132 / 0.0065 | 0.0100 / 0.0034 |
| 6 | 0.13 | 10.43 | -0.32 | 0.0396 / 0.0330 | 0.0196 / 0.0240 |
<!-- end of room -->

![Room at six conditions, and the pressure at condition 3](results/c97.png)

## What to keep in mind
- **The second solver's least room, 0.0017 at conditions 1 and 2, is smaller than the difference between the solvers** (up to 0.009, at condition 1). Which of the two is right, no test tells.
- The second solver needs up to 0.23° less for the same lift. Turned round: at the same angle it gives more lift, at condition 1 about 5 %. Which lift is right is as open as the pressure.
- That room is used up by 0.06 knots more speed or 3.3 cm less depth at condition 1, and by 0.10 knots or 4.5 cm at condition 2.
- It is also no larger than what a finer mesh can change: on the thicker section before this one, at condition 3, it moved the lowest pressure by 0.0004 to 0.0017, towards more room. C97 itself was not run on a finer mesh in the second solver. In the first solver it was, at conditions 1, 2, 3 and 5: the finer mesh moves the lowest pressure by 0.0008 or less.
- **The first solver's Fine mesh does not pass Airfoil Lab's own mesh check** on this section: neighbouring cells about 0.10 chord off the nose grow by 1.202 to 1.205, where 1.2 is allowed. The app refuses the mesh for that reason; these runs were made with a script that does not ask. An improved mesh that passes is being tested.
- At condition 6 with 0.25° more, the second solver leaves more room than the first (0.0240 and 0.0196).
- Our panel method, JXfoil, leaves room at conditions 2 to 6 at the required lift, but not at condition 1, where it sees too low a pressure at the nose. It gives too little lift on such sections.
- Two dimensions only: no tips, strut, water surface, waves or roughness. The sections are drawn with a smooth bend instead of a hinge.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables, compared the lifts and limits of the six conditions with the published table and worked out the room, the drag differences and the speed and depth again with a method of their own, at all six conditions. The corrections asked for were made the same day and have not been reviewed again.

## Repeat it
[`setup/run.sh`](setup/run.sh), second solver, about 1.5 hours a condition on three processor cores. The first solver: Airfoil Lab, Fine mesh, turbulent from 0.01 chord, with the same outlines.
