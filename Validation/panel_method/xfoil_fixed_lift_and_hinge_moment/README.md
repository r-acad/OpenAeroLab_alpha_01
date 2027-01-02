# Calculations at a given lift, and the moment on a flap's hinge, against the program XFOIL

**In one sentence:** asked for a lift instead of an angle, our panel method finds XFOIL's angle within 0.008 degrees and its drag within 0.4 %, and the moment on a flap's hinge equals XFOIL's to all six printed decimals in 13 of 14 cases and to 0.000002 in the last.

## What is tested
Two tools for the designer. The first holds the lift and looks for the angle; the Reynolds and the Mach number can be fixed, or change with the lift as in level flight. The second adds up the air's moment about the hinge line of a flap.

## The reference
XFOIL 6.97 by Drela and Youngren, commands CL, TYPE, FNEW and FMOM, run by us on the same coordinates. See [the sources](reference/SOURCES.md).

## Our calculation
| | |
|---|---|
| Solver | panel method JXfoil, version of 7 December 2026 |
| Equations | **XFOIL's own, which are not the program's default** since 28 December 2026; asked for with `BLModelParams(equations = :xfoil)` |
| Given lift | 40 calculations on three sections: 27 at a given lift, 13 at a given angle; 11 of the 40 without friction |
| Hinge moment | 14 cases, hinge at 70, 75 or 80 % of the chord, 3 of them with the flap turned by 10 degrees |
| Panels, stream | 160 panels, disturbance level Ncrit 9 in both programs |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Angle at which the given lift is reached, worst point | see figure | see figure | -0.00800 degrees (largest of 25 points) | for information |  |
| Lift at a given angle when Re and Mach follow the lift, worst point | see figure | see figure | 0 % (largest of 11 points) | 1.00 % | agrees |
| Drag, worst point | see figure | see figure | +0.407 % (largest of 25 points) | 2.00 % | agrees |
| Pitching moment, worst point | see figure | see figure | -0.000100 (largest of 36 points) | 0.00200 | agrees |
| Transition, upper side | see figure | see figure | -0.00440 chord (largest of 25 points) | 0.0200 chord | agrees |
| Transition, lower side | see figure | see figure | +0.00780 chord (largest of 25 points) | 0.0200 chord | agrees |
| Hinge moment coefficient, worst of 14 cases | see figure | see figure | +2.00e-06 (largest of 14 points) | 0.00200 | agrees |
| The same in per cent | see figure | see figure | +0.980 % (largest of 14 points) | for information |  |
| Force on the flap along the chord | see figure | see figure | 0 (largest of 14 points) | for information |  |
| Force on the flap across the chord | see figure | see figure | +2.00e-05 (largest of 14 points) | for information |  |
<!-- end of results -->

Limits: none was written before these runs, so the common limits of this folder apply ([list](../../README.md)). The common limit of 0.002 for a moment is wide for a hinge moment, which is itself only 0.0002 to 0.011 here. In four of the 14 cases it is smaller than the limit, so a result of zero would pass there; the line in per cent says more. For the angle at a given lift the folder has no common limit, so that row is information and the verdict rests on the others. An angle of 0.008 degrees is worth about 0.001 in lift.

![Drag at a given lift and hinge moments](results/fixed_lift_and_hinge.png)

## What to keep in mind
- **Four of the 40 calculations are not compared.** XFOIL did not converge at two. At three (one of them the same) our program itself reported that it had not reached the wanted lift or a settled Reynolds number: the laminar NACA 66 section at Mach 0.57 to 0.83, where its lift jumps by 0.002 between neighbouring angles. At the two points where XFOIL did converge there, ours missed the lift by 0.0005 and 0.0003.
- Where the lift hardly changes with the angle, or falls as transition jumps forward, a given lift does not fix the angle well. That is the reason for the 0.008 degrees; at equal angles the two programs agree there.
- **XFOIL's hinge moment is not the true integral over the flap.** It counts two pieces near the hinge twice and adds the two cuts. On these cases it is 1 to 17 % larger than the integral over the flap's surface where the moment is of ordinary size, and differs by half where it is very small (orange line). Our program gives XFOIL's value by default and the true integral with `rule = :surface`.
- The sign is XFOIL's: positive when the air pushes the trailing edge up.
- **Review:** on 2 January 2027 an independent reviewer traced the numbers of this page to their source. They ran XFOIL again on every case, with the same printout. After it the number of equal hinge moments was corrected from 11 to 13 (11 is the count when both forces are equal too) and the remark on the limits was added. The changes have not been reviewed again.

## Repeat it
The package's tests hold 46 such checks at a given lift and 27 on hinge moments and run after every change:

```
julia --project=third_party/JXfoil third_party/JXfoil/test/runtests.jl
```

The scripts of this comparison are in `studies/jxfoil_parity_20261207` (names in `setup/cases.toml`). They were written when XFOIL's equations were the default; today they need `model = BLModelParams(equations = :xfoil)`, and they were not run again for this report. The scripts for XFOIL need your own copy of that program.
