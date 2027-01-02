# Largest lift and smallest drag of twelve NACA sections

**In one sentence:** on twelve sections that had no part in choosing its equations, the panel method finds the smallest drag within 4 % on average, but gives 9 % too much largest lift on average, between 5 % too little and 25 % too much.

## What is tested
On 28 December 2026 the boundary layer of our panel method got [three published changes](reference/SOURCES.md). They were chosen with seven sections. This test asks whether the gain holds on twelve others.

## The reference
NACA Report 824, the best-known collection of section measurements, smooth models at Reynolds numbers of about 3 and 6 million. The values were read off the charts before anything was computed. See [the sources](reference/SOURCES.md).

## Our calculation
| | |
|---|---|
| Solver | panel method JXfoil, version of 28 December 2026 |
| Equations | **the default (XFOIL's with these three changes)**; the same runs with XFOIL's own as further rows |
| Panels, stream | 160 panels, disturbance level Ncrit 9, Mach 0 |
| Angles | -4 to 24 degrees in steps of 1. The largest lift is the first top of the curve; an angle that did not settle is left out |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Largest lift, mean error of 24 cases | 0 per cent | 9.35 per cent | +9.35 per cent | 4.00 per cent | **does not agree** |
| Largest lift, mean size of the error (limit: half that of XFOIL's equations) | 0 per cent | 10.0 per cent | +10.0 per cent | 10.4 per cent | agrees |
| Largest lift, lowest case (limit: not below -8) | 0 per cent | -5.09 per cent | -5.09 per cent | 8.00 per cent | agrees |
| Smallest drag, mean error | 0 per cent | -2.23 per cent | -2.23 per cent | 5.00 per cent | agrees |
| Smallest drag, mean size of the error (limit: that of XFOIL's equations) | 0 per cent | 3.89 per cent | +3.89 per cent | 13.2 per cent | agrees |
| Lift 5 degrees and more below the stall, mean change against XFOIL's equations | 0 per cent | -0.834 per cent | -0.834 per cent | 1.50 per cent | agrees |
| Angle of the largest lift, mean error (common limit) | 0 degrees | 1.74 degrees | +1.74 degrees | 1.50 degrees | **does not agree** |
| Largest lift, worst case | see figure | see figure | +24.7 % (largest of 24 points) | for information |  |
| Smallest drag, worst case | see figure | see figure | -9.72 % (largest of 24 points) | for information |  |
| XFOIL's equations: largest lift, mean error | 0 per cent | 20.9 per cent | +20.9 per cent | for information |  |
| XFOIL's equations: angle of the largest lift, mean error | 0 degrees | 3.82 degrees | +3.82 degrees | for information |  |
| XFOIL's equations: smallest drag, mean error | 0 per cent | -13.2 per cent | -13.2 per cent | for information |  |
| Seven sections that chose the equations: largest lift | see figure | see figure | 2.08 % (mean of 7 points) | for information |  |
| The same seven with XFOIL's equations | see figure | see figure | 8.22 % (mean of 7 points) | for information |  |
| Drag with strips, five of the seven sections | see figure | see figure | 7.73 % (mean of 47 points) | for information |  |
| The same with XFOIL's equations | see figure | see figure | 13.9 % (mean of 49 points) | for information |  |
<!-- end of results -->

Limits: written before the runs, except that for the angle, which is this folder's common limit.

![Largest lift and smallest drag](results/largest_lift.png)

## What to keep in mind
- **The main limit is missed.** A mean error of 4 % in the largest lift was asked for; it is 9.4 %. Thirteen of the 24 cases lie within 10 % (with XFOIL's equations 4). The thin NACA 0009 (up to 25 % too high) and the 21 % thick 23021 and 4421 (23 and 18 %) are the worst.
- **Do not use the program as a judge of the stall.** The top comes 1.7 degrees late on average.
- **The last four rows confirm nothing.** With these seven sections the equations were chosen, so a small error there had to come out. The drag with strips is right on average (0.0 %), but not case by case: NACA 4412 25 % too low, because its rough grains have a drag of their own that no strip in a calculation has; S805 10 % too high, NLF(1)-0416 5 % too high.
- All runs have 160 panels. The reviewer varied them from 120 to 260 on the NACA 0009, 4415 and 4421 at 3 million: the largest lift moves by at most 0.015, the drag at 4 degrees by at most 1 %.
- The charts of 1945 can be read to about 0.02 in lift, 1 to 2 %. Tunnels differ by more than that near the stall: for the NACA 4412 two of them by a tenth.
- **One wrong answer was called converged.** For the NACA 0009 at 6 million the program gave a lift of 2.03 at 19 degrees, two degrees after the top of 1.62, 56 % above the measured value. **Answers of this kind near the stall are still possible in the main version.** A first cure let one through for the E387 at 203 000, a second one for the NACA 0009 at 6.45 million; a third is under test (2 January 2027). The polars stored here are of the main version. The means above do not change, because they use the first top of the curve. There is a second one at a [low Reynolds number](../low_reynolds_three_sections/README.md). Of the 689 angles of this comparison 686 give the same numbers with the first cure; the other three are the wrong one and the two behind it.
- **Independent review, 1 January 2027: accepted with changes.** The reviewer recomputed all figures from the stored polars and got the same, and read 14 of the 24 measured values again, all within 0.02 in lift and 0.0001 in drag. The changes asked for concern the wrong answer above, the source of the equations, and the limits of what was shown. The reviewer's own sections: [twelve more](../largest_lift_ten_more_sections/README.md) at 2 to 6 million, [three](../low_reynolds_three_sections/README.md) at 100 000 to 300 000.
- All 24 cases come from one tunnel and from two families of sections.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables, compared a sample of the reference values with their source and worked out derived figures again. The corrections asked for were made the same day and have not been reviewed again.

## Repeat it
From the repository's folder, one processor core, a few minutes for each section:

```
julia --project=third_party/JXfoil Validation/panel_method/largest_lift_twelve_sections/setup/run_polars.jl my_results "NACA 2412"
```

Without a name all twelve sections run, with both sets of equations. The Reynolds numbers are read from `reference/tr824.csv`, all other settings from `setup/sections.toml`.
