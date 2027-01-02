# Compressible flow below the speed of sound, against the program XFOIL

**In one sentence:** with a Mach number up to 0.7 our panel method gives XFOIL's lift within 0.0003 and its drag to the last printed digit at all 80 points with a boundary layer that XFOIL could solve.

## What is tested
The panel method solves incompressible flow and corrects it for the Mach number with the rule of Karman and Tsien, in the outer flow and in the boundary layer. This case asks whether the correction is built in as in XFOIL.

## The reference
XFOIL 6.97 by Drela and Youngren, command MACH, run by us on the same coordinates. See [the sources](reference/SOURCES.md).

## Our calculation
| | |
|---|---|
| Solver | panel method JXfoil, the version in the repository on 1 January 2027 |
| Equations | **XFOIL's own, which are not the program's default** since 28 December 2026; asked for with `BLModelParams(equations = :xfoil)` |
| Runs | 12 settings on three sections at Mach 0.2 to 0.7 (44 points); the NACA 0012 at Mach 0, 0.3, 0.5 and 0.7 in steps of half a degree (44 points); 27 points without friction |
| Panels, stream | 160 panels, disturbance level Ncrit 9 in both programs |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| First set, 39 points: lift, worst point | see figure | see figure | -0.000220 (largest of 39 points) | 0.000300 | agrees |
| First set: drag, worst point | see figure | see figure | +5.00e-06 (largest of 39 points) | 1.00e-05 | agrees |
| First set: pitching moment, worst point | see figure | see figure | -5.00e-05 (largest of 39 points) | 0.000100 | agrees |
| First set: transition, upper side | see figure | see figure | +0.000300 chord (largest of 39 points) | 0.0200 chord | agrees |
| First set: transition, lower side | see figure | see figure | +0.00290 chord (largest of 39 points) | 0.0200 chord | agrees |
| NACA 0012 in steps of half a degree, Mach 0 to 0.7: lift, worst point | see figure | see figure | +0.000270 (largest of 41 points) | 0.000300 | agrees |
| The same: drag, worst point | see figure | see figure | -5.00e-06 (largest of 41 points) | 1.00e-05 | agrees |
| Without friction, 27 points: lift | see figure | see figure | -5.00e-05 (largest of 27 points) | 0.000300 | agrees |
| Without friction, 27 points: pitching moment | see figure | see figure | -5.00e-05 (largest of 27 points) | 0.000100 | agrees |
<!-- end of results -->

Limits: lift, drag and moment of the first set before its first runs (11 December 2026), a little more than the last digit XFOIL prints; the same limits are used for the other two sets. All of our runs were repeated on 1 January 2027; XFOIL's are of December. Half a unit of XFOIL's last digit, 0.00005 in lift and 0.000005 in drag, is its rounding. Transition has the common limit of this folder ([list](../../README.md)).

![Lift and drag at four Mach numbers](results/mach.png)

## What to keep in mind
- **At one point our program of 10 December 2026 gave another answer:** the 9 % section at Re 3 million, Mach 0.5, 2 degrees, where the lower side turns turbulent close to the trailing edge. Lift and drag were 0.5197 and 0.00394, 1 and 2 % below XFOIL's 0.5251 and 0.00401. Both answers satisfy the equations; started in other ways, that version found XFOIL's too. Today's program gives XFOIL's: 0.5251 and 0.00401.
- XFOIL did not converge at 5 points of the first set and at 3 of the second. They are left out. At one of them our program did not settle either.
- The executable of XFOIL uses a slightly different law for the viscosity of air than its text says (a constant is never set). Our program follows the executable. At Mach 0 it makes no difference.
- **This is not a statement about real compressible flow.** The correction holds as long as the flow stays below the speed of sound everywhere. At Mach 0.7 the NACA 0012 passes that limit within the first degrees. For such flow use the transonic solvers.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables, repeated a part of the calculation, which gave the same result except at one point. The corrections asked for were made the same day and have not been reviewed again.

## Repeat it
From the repository's folder, one processor core, a few minutes:

```
julia --project=third_party/JXfoil Validation/panel_method/xfoil_mach/setup/run_polars.jl my_results
```

This runs both sets with a boundary layer, with the settings in `setup/run.toml`; the points without friction come from `setup/run_without_friction.jl`, called in the same way. The commands for XFOIL are in `setup/xfoil_commands.txt`; XFOIL itself is not in the repository.
