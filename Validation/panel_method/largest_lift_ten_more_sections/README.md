# Largest lift and drag of twelve more sections, chosen by a reviewer

**In one sentence:** the panel method was tested on twelve sections chosen by an independent reviewer: on ten of them it gives 9 % too much largest lift on average, on all twelve 11 %, with sections 24 % thick 15 to 23 % and one 6 % thick up to 51 % too high, while its drag at a given lift is off by 5 % on average.

## What is tested
Whether the result for [twelve NACA sections](../largest_lift_twelve_sections/README.md) holds on sections that the author of the change did not pick. An independent reviewer chose them, among them the kinds missing there: sections of 24 % thickness, three thin ones, laminar sections, the GA(W)-1 and a section for wind turbines.

## The reference
NACA Report 824 for the ten NACA sections, NASA TN D-7428 for the GA(W)-1, both from tunnels at Langley, smooth models; for the DU 91-W2-250 a value of Delft University. The reviewer wrote the readings down before the first run. See [the sources](reference/SOURCES.md).

## Our calculation
| | |
|---|---|
| Solver | panel method JXfoil, main version of 1 January 2027, run by the reviewer without changes |
| Equations | **the default (XFOIL's with [three published changes](../largest_lift_twelve_sections/reference/SOURCES.md))**; the same runs with XFOIL's own as further rows |
| Panels, stream | 160 panels, disturbance level Ncrit 9, Mach 0 |
| Angles | 0 to 24 degrees, then down to -4, in steps of 1. The largest lift is the first top of the curve; an angle that did not settle is left out |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Ten sections, 21 cases: largest lift, mean error | 0 per cent | 8.92 per cent | +8.92 per cent | 4.00 per cent | **does not agree** |
| Ten sections: largest lift, mean size of the error | 0 per cent | 10.4 per cent | +10.4 per cent | 10.4 per cent | **does not agree** |
| Largest lift, lowest case (limit: not below -8) | 0 per cent | -6.78 per cent | -6.78 per cent | 8.00 per cent | agrees |
| Smallest drag, mean error | 0 per cent | -3.32 per cent | -3.32 per cent | 5.00 per cent | agrees |
| Smallest drag, mean size of the error | 0 per cent | 6.90 per cent | +6.90 per cent | 13.2 per cent | agrees |
| Lift 5 degrees and more below the stall, mean change against XFOIL's equations | 0 per cent | -1.78 per cent | -1.78 per cent | 1.50 per cent | **does not agree** |
| Angle of the largest lift, mean error (common limit) | 0 degrees | 2.10 degrees | +2.10 degrees | 1.50 degrees | **does not agree** |
| All twelve sections, 24 polars: largest lift, mean error | 0 per cent | 10.5 per cent | +10.5 per cent | 4.00 per cent | **does not agree** |
| All twelve sections: largest lift, mean size of the error | 0 per cent | 11.8 per cent | +11.8 per cent | 10.4 per cent | **does not agree** |
| All twelve sections: angle of the largest lift, mean error | 0 degrees | 2.62 degrees | +2.62 degrees | 1.50 degrees | **does not agree** |
| Largest lift, worst case | see figure | see figure | +24.6 % (largest of 21 points) | for information |  |
| Smallest drag, worst case | see figure | see figure | -37.3 % (largest of 21 points) | for information |  |
| Largest lift, four laminar NACA 6-series sections | see figure | see figure | 4.21 % (mean of 8 points) | for information |  |
| Largest lift, GA(W)-1 | see figure | see figure | 3.88 % (mean of 3 points) | for information |  |
| Largest lift, thin sections, NACA 1408 and 1410 | see figure | see figure | 14.0 % (mean of 4 points) | for information |  |
| Largest lift, sections 24 % thick, NACA 2424, 4424 and 23024 | see figure | see figure | 19.7 % (mean of 6 points) | for information |  |
| Drag at 94 measured lifts | see figure | see figure | 5.13 % (mean of 94 points) | for information |  |
| Drag at 94 measured lifts, worst point | see figure | see figure | +32.2 % (largest of 94 points) | for information |  |
| XFOIL's equations: largest lift, mean error | 0 per cent | 21.3 per cent | +21.3 per cent | for information |  |
| XFOIL's equations: angle of the largest lift, mean error | 0 degrees | 3.90 degrees | +3.90 degrees | for information |  |
| XFOIL's equations: smallest drag, mean error | 0 per cent | -15.0 per cent | -15.0 per cent | for information |  |
| XFOIL's equations: drag at the same lifts | see figure | see figure | 16.6 % (mean of 94 points) | for information |  |
| Left out of the ten: NACA 0006, largest lift | see figure | see figure | +51.3 % (largest of 2 points) | for information |  |
| Left out of the ten: NACA 0006, smallest drag | see figure | see figure | -12.6 % (largest of 2 points) | for information |  |
| Left out of the ten: DU 91-W2-250, largest lift | 1.37 | 1.41 | +2.65 % | for information |  |
| GA(W)-1 with the report's wall correction: largest lift, mean size of the error | 0 per cent | 4.72 per cent | +4.72 per cent | for information |  |
| Ten sections, with that correction: largest lift, mean error | 0 per cent | 9.24 per cent | +9.24 per cent | for information |  |
| XFOIL's equations, all twelve sections: largest lift, mean error | 0 per cent | 23.1 per cent | +23.1 per cent | for information |  |
<!-- end of results -->

Rows that name no group are for the ten sections. Limits: those of the [first twelve sections](../largest_lift_twelve_sections/README.md), unchanged. They were there before the reviewer's runs; the one for the angle is this folder's common limit. The groups, the drag at the measured lifts and all rows without a limit had none beforehand.

![Largest lift and smallest drag](results/largest_lift.png)

![Drag against lift](results/drag.png)

## What to keep in mind
- **Two sections were left out of the means after their results were known,** so the rows for all twelve stand beside them. With all 24 polars the mean error is 10.5 % instead of 8.9 %, its mean size 11.8 instead of 10.4 %, and the top comes 2.6 degrees late instead of 2.1. The reasons: for the NACA 0006 neither set of equations gives a usable largest lift at 6 million (measured 0.86, computed 1.30 at the last angle before the solution is lost; XFOIL's equations 1.48). The lift computed for the DU 91-W2-250 creeps upward to 24 degrees, the end of the run, so the small error in the table means nothing, and sections of this family had a part in choosing the equations.
- **Four of the seven limits for the ten are missed, and all three for the twelve.** The mean error of the largest lift is 8.9 % where 4 % was asked for. Its mean size, 10.44 %, misses 10.43 by a hair; that limit was half the error of XFOIL's equations on the twelve sections, and half of their error on these ten would be 10.66. The top comes 2.1 degrees late.
- **Weak: sections 24 % thick,** 15 to 23 % too much largest lift. They also cause most of the missed limit for the lift well below the stall: the default equations lower it by 3 to 4 % there, by less than 2.5 % on the others.
- **Weak: thin sections.** NACA 1408: 14 % too high at 3 million, 25 % at 6 million.
- **The GA(W)-1 values are as printed, not corrected for the tunnel walls.** The report shows its correction in figure 8 but did not apply it: 2.2 % less lift, and an angle 0.2 degrees higher at the top ([our reading of it](../../low_speed/gaw1_re2m/reference/SOURCES.md), made for the low-speed solver's case on the same section). With it our largest lift is off by +6.3, +3.2 and -4.7 % at 1.9, 3.9 and 5.7 million, instead of +3.9, +1.0 and -6.8 %. The mean size for this section grows from 3.9 to 4.7 %, the mean error of the ten sections from 8.9 to 9.2 %, that of all twelve from 10.5 to 10.8 %. The mean size of the drag error at the 94 lifts goes from 5.1 to 5.2 %, its worst point, GA(W)-1 at lift 1.70, from +32 to +19 %. No verdict changes.
- **Better with the default equations in 19 of 21 cases.** The exceptions: NACA 64(1)-212 at 3 million (6.0 % too low, XFOIL's 3.8 % too high) and GA(W)-1 at 5.7 million (6.8 % too low, XFOIL's 4.1 % too high).
- **The drag just below the stall can be too high:** GA(W)-1 at lift 1.70 by 32 %, NACA 65(2)-415 at lift 1.29 by 21 %. The 94 points include eight of the NACA 0006; none was read for the DU 91-W2-250.
- The large error in the smallest drag is the GA(W)-1: its measured value rises with the Reynolds number, against the rule. Without it the mean size is 3.7 %.
- All measurements come from one laboratory. The GA(W)-1 was measured at Mach 0.15, we computed at Mach 0. Two charts (four cases) were read a second time for this page and agree within 0.02 in lift.
- The reviewer's figures were computed a second time from the stored polars, with the same result. The reviewer's verdict on the equations as a whole: accepted with changes.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables, worked out derived figures again and repeated a part of the calculation with the same result. The corrections asked for were made the same day and have not been reviewed again.

## Repeat it
From the repository's folder, one processor core, one to ten minutes for each section:

```
julia --project=third_party/JXfoil Validation/panel_method/largest_lift_ten_more_sections/setup/run_polars.jl my_results "GA(W)-1"
```

Without a name all sections run, except the DU 91-W2-250, whose coordinates are not in this folder. Settings: [`setup/run.toml`](setup/run.toml).
