# Strips that force transition, against the program XFOIL

**In one sentence:** with strips that make the boundary layer turbulent at a chosen place, our panel method gives XFOIL's lift within 0.0002 and its drag within 0.00001 at all 36 points compared.

## What is tested
Wind-tunnel models often carry strips of grains that force the flow to turn turbulent at a known place. The program can do the same on each side. This case asks whether it does so exactly as XFOIL does.

## The reference
XFOIL 6.97 by Drela and Youngren, command XTR, run by us on the same coordinates. See [the sources](reference/SOURCES.md).

## Our calculation
| | |
|---|---|
| Solver | panel method JXfoil, version of 10 December 2026 |
| Equations | **XFOIL's own, which are not the program's default** since 28 December 2026; asked for with `BLModelParams(equations = :xfoil)` |
| Runs | 11 settings on three sections, 2 to 5 angles each: strips at 0.5 to 92 % of the chord, the same or different on the two sides, or on one side only |
| Panels, stream | 160 panels, Mach 0, disturbance level Ncrit 9 in both programs |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Lift, worst point | see figure | see figure | +0.000200 (largest of 36 points) | 0.000300 | agrees |
| Drag, worst point | see figure | see figure | -1.00e-05 (largest of 36 points) | 2.00e-05 | agrees |
| Pitching moment, worst point | see figure | see figure | -0.000100 (largest of 36 points) | 0.000200 | agrees |
| Lift in per cent, worst point with a lift above 0.1 | see figure | see figure | +0.0391 % (largest of 32 points) | for information |  |
| Drag in per cent, worst point | see figure | see figure | -0.169 % (largest of 36 points) | for information |  |
| Transition, upper side | see figure | see figure | +0.000800 chord (largest of 36 points) | 0.0200 chord | agrees |
| Transition, lower side | see figure | see figure | -0.000100 chord (largest of 36 points) | 0.0200 chord | agrees |
<!-- end of results -->

Limits: lift, drag and moment before the runs (a little more than the last digit XFOIL prints); transition has the common limit of this folder ([list](../../README.md)).

![Drag and lift with strips](results/strips.png)

## What to keep in mind
- **One difference is wanted.** When a strip lies between the stagnation point and the first station of the boundary layer, XFOIL overlooks it. On the NACA 0012 at 6 million with strips at 0.5 % it leaves the lower side laminar at 4 degrees and fails at 4.5. Our program applies the strip. These angles are not in the table.
- **When the stagnation point moves behind the strip, that side is laminar again**, in both programs. A strip very near the nose therefore does not make the flow "fully turbulent" at high angles; 5 % of the chord is a better choice.
- The runs of this table were made with the version of 10 December 2026. The same kind of strips was run again with today's program for [the comparison of polars](../xfoil_polars/README.md), and agrees as well.
- With the program's default equations the same strips give more drag, about 5 % on the NACA 0012 at 6 million.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables, repeated the calculation with nearly the same result (lift within 0.0001, drag within 0.1 %).

## Repeat it
From the repository's folder, one processor core:

```
julia --project=third_party/JXfoil Validation/panel_method/xfoil_forced_transition/setup/run_polars.jl my_results
```

The settings are in `setup/run.toml` (the original runs used a shorter script with the same settings). The commands for XFOIL are in `setup/xfoil_commands.txt`; XFOIL itself is not in the repository.
