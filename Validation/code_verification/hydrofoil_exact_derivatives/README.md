# Hydrofoil solver: exact derivatives for design

**In one sentence:** the derivatives of lift, drag and lowest pressure that steer a hydrofoil design agree with differences of two flows to 0.05 % or better in all 99 checks; when the transition point moves with the shape they are right to 5 % or better.

## What is tested
A design tool must know how lift, drag and lowest pressure change when a point of the outline, the angle or the flap moves. The solver works this out exactly from one extra solution of its equations (the adjoint method). If these derivatives are wrong, the design goes the wrong way.

## The reference
The same derivatives the slow way: the shape is changed a little up and a little down, both flows are settled again to round-off, and the difference is taken. Three sizes of change are used, and their middle value counts. See [the sources](reference/SOURCES.md).

## Our calculation
| | |
|---|---|
| Shapes | two hydrofoil sections 10 % thick; the second one is a finished design with a flap hinged at 0.75 chord |
| Conditions | lift coefficient near 0.5, 0.37 and 0.13 at Reynolds number 3.5, 4 and 8 million, no vapour |
| Changed | four points of the outline (three near the nose, one at 0.61 chord), the angle, and the flap |
| Model | Spalart-Allmaras, turbulent from the nose; 448 x 128 cells |
| Moving transition | NACA 0012 at 0 degrees, Re 3 million; a small bump on the upper side at 0.3 or 0.7 chord |
| Small mesh | NACA 0012 at 4 degrees, 112 x 40 cells, with the public version |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Derivatives of drag, largest distance | see figure | see figure | -0.0441 % (largest of 33 points) | 0.100 % | agrees |
| Derivatives of lift, largest distance | see figure | see figure | +0.00200 % (largest of 33 points) | 0.100 % | agrees |
| Derivatives of the lowest pressure, largest distance | see figure | see figure | +0.000929 % (largest of 33 points) | 0.100 % | agrees |
| Transition moves with the shape: drag | see figure | see figure | +0.131 % (largest of 2 points) | 2.00 % | agrees |
| Transition moves with the shape: its own place, side with the bump | see figure | see figure | -0.522 % (largest of 2 points) | 5.00 % | agrees |
| The same: lift | see figure | see figure | +0.683 % (largest of 2 points) | for information |  |
| The same: transition on the other side | see figure | see figure | +3.99 % (largest of 2 points) | for information |  |
| Drag, if transition is wrongly held in place | see figure | see figure | +103 % (largest of 2 points) | for information |  |
| Small mesh, drag, with the mesh step used until 31 December | -0.00161 | -0.00835 | -420 % | for information |  |
| Small mesh, drag, with the present mesh step | -0.00161 | -0.00161 | 0 % | for information |  |
<!-- end of results -->

Limits: written before the checks: 0.1 % for the two hydrofoils; 2 % for the drag and 5 % for the transition point of the moving transition. Each check: [results/distance.csv](results/distance.csv).

![Distance of each check](results/distance.png)

## What to keep in mind
- **One of the 99 references is itself unsure.** For one point near the nose at Re 8 million the drag hardly changes, and the three steps of the difference lie 0.04 % apart. By the rule set before, this check did not count. It is the largest distance in the table (0.044 %), and it is inside the limit as well. Without it the largest is 0.01 %.
- **All these flows are without vapour.** With a cavity the flow answers small changes in small jumps, and a derivative holds only very close by. Do not steer a cavitating design with derivatives alone.
- **A wrong setting was found on 31 December.** The solver differentiates its mesh with a small step. The value set until then was too large: on a small mesh it made the drag derivative five times too large. The public version has the smaller step. The checks on the two hydrofoils had used a small one already.
- **Transition must be allowed to move.** With the transition points held in place the drag derivative has even the wrong sign for the bump at 0.3 chord.
- The solver's matrix was checked too: along a random direction it agrees with the differentiated equations to 9e-15.
- The method and the rule of the 99 checks were reviewed independently. The moving transition and the small mesh were not.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables and read the set-up.

## Repeat it
The small mesh takes about 5 minutes; it was run with the public version on 1 January 2027 and passed. The same test runs by itself after every change of the public repository:

```
julia --startup-file=no --threads=4 --project=src tools/tests/hydrofoil_solver.jl
```

The checks on the two hydrofoils use `solvers/hydrofoil/design.jl` with the keys in [setup/settings.md](setup/settings.md).
