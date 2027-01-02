# Reading: the hydrofoil section in a third solver

25 December 2026, after `chain1` to `chain4`. Plan: [PLAN.md](PLAN.md), registered before the first run. All 29 runs settled (`results/`, table by `read.jl`).
The section is iteration 42 of the design ac75f. "Hydrofoil solver" is the cavitation port with Spalart–Allmaras; the third solver is Airfoil Lab's low-speed solver with k-omega SST.

## Result

At the required lift the section passes its pressure limit only at point 6. Third solver, Fine mesh, layer turbulent from 0.01 c on:

| Point | Lift | Limit −σ\* | Lowest pressure | Where | Margin | Hydrofoil solver | JXfoil |
|---|---:|---:|---:|---|---:|---:|---:|
| 1 | 0.50 | −0.52 | −0.5789 | nose, 0.015 c | **−0.059** | −0.5415 | −0.7812 |
| 2 | 0.26 | −0.38 | −0.3835 | 0.2 c | −0.004 | −0.3808 | −0.3919 |
| 3 | 0.19 | −0.33 | −0.3325 | 0.2 c | −0.003 | −0.3302 | −0.3393 |
| 4 | 0.37 | −0.44 | −0.4484 | 0.12 c | −0.008 | −0.4427 | −0.4721 |
| 5 | 0.18 | −0.33 | −0.3323 | 0.2 c | −0.002 | −0.3302 | −0.3379 |
| 6 | 0.13 | −0.32 | −0.3090 | 0.2 c | +0.011 | −0.3073 | −0.3126 |

Point 1 has a run at the lift itself. Points 2 to 6 have one Fine run each, 0.003 below the lift, carried to it with the Standard mesh's slopes. That shortcut reproduces point 1 to 0.0001°.

**The solvers differ in lift, much less in pressure.** At the same angle the third solver gives 3.4 % (point 1) to 4.6 % (point 6) less lift than the hydrofoil solver, and its lowest pressure is milder by 0.003 to 0.018 (`results/same_angle_2.txt`). To reach the required lift the section must be flown 0.06 to 0.17° further nose-up, and that costs the margin.

**Which lift is right is open.** The nearest measurement is the tunnel's 9 % section of this family at 4°: lift 0.633 with a rough nose and 0.597 with a smooth one, against 0.668 (k-omega SST) and 0.674 (Spalart–Allmaras). Both models lie above it, so the lower lift is the better guess and the real one may be lower still.

## By the plan's rule

Point 1 lies 0.037 from the hydrofoil solver and 0.20 from JXfoil: the case "between". So the spread is a model uncertainty, and the next design holds the limit in the lower of the two field solvers. That is ac75g (`../cav_newton_20261122/ac75g/PLAN.md`), running since 11:55.

- E1, lift 2 to 10 % below at point 1: hit (3.4 %; Standard 2.8 %).
- E2, the angle lies between the two others at every point: hit.
- E3, point 1 between −0.56 and −0.70: hit.

## How sure the numbers are (point 1)

| Change | Angle for lift 0.50 | Lowest pressure |
|---|---:|---:|
| Standard mesh | 1.1732° | −0.5717 |
| Fine mesh | 1.2053° | −0.5789 |
| Fine, 1.5 times the cells along wall and wake | 1.2023° | −0.5765 |
| Fine, rows growing by 1.10 instead of about 1.20 | 1.2031° | −0.5791 |
| Standard, turbulent from the nose | 1.1760° | −0.5642 |

- Beyond the Fine mesh the angle changes by −0.005° and the pressure by about 0.002. The Fine mesh is good enough here.
- The Standard mesh gives 0.7 % more lift at point 1 and 2.2 % more at point 6, and 3 to 4 % less drag. Neither finer grading alone brings that back, which points to its first cell at the wall (7e-6 c against 1e-6 c). A run with only that changed was not made.
- Not tested: the hydrofoil solver's own mesh error in lift; finer meshes at points 2 to 6; the distance of the far field.

## Open

- JXfoil needed 0.9 to 1.1° more angle than the two field solvers at point 1. Cause found on 2 January 2027: this section ends in a closed edge, where the method taken from XFOIL loses lift with friction. Repaired, JXfoil needs 1.26° against 1.21° in the low-speed solver, with the lowest pressure at −0.59 to −0.60 against −0.58. The repair is not in the published version yet; until it is, its pressures on this section are not used as a limit.
- This is about pressure in flow without vapour. It does not say when vapour forms, or what the loads are once it does.

Picture: `pictures/p1_it42.png` (Standard mesh, turbulent from the nose).
