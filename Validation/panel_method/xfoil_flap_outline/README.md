# The outline of a plain flap, against the program XFOIL

**In one sentence:** our tool turns a flap down with an outline that differs from XFOIL's by up to 0.0018 of the chord; with strips that changes lift and drag by half a per cent, but with free transition it moves the transition by up to 0.07 of the chord, the lift by up to 0.012 and the drag by 3 % on average.

## What is tested
To calculate a plain flap, the section must be cut at the hinge, the flap turned, and the gap on one side closed by an arc while the other side is cut where the surfaces cross. Two programs can do this a little differently. This case measures the difference and what it does to the flow.

## The reference
XFOIL 6.97 by Drela and Youngren, command FLAP, run by us on the same coordinates, and its flow on its own outline. See [the sources](reference/SOURCES.md).

## Our calculation
| | |
|---|---|
| Solver | panel method JXfoil with today's flap tool (default since 29 December 2026) |
| Equations | **XFOIL's own, which are not the program's default** since 28 December 2026; asked for with `BLModelParams(equations = :xfoil)` |
| Flaps without friction | 180: five sets of coordinates of four sections, hinge at 70, 75 and 80 % of the chord, 3 to 30 degrees up and down |
| Polars | NACA 65(2)-415, 25 % flap down 5 degrees, Re 2.2 million, Mach 0.15, 160 panels, Ncrit 9, with strips at 5 % and with free transition |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Outline on the side that closes, near the hinge: worst of 180 flaps | see figure | see figure | +0.000123 chord (largest of 180 points) | 5.00e-05 chord | **does not agree** |
| Outline anywhere: worst of 180 flaps | see figure | see figure | +0.00179 chord (largest of 180 points) | 5.00e-05 chord | **does not agree** |
| Lift without friction: worst of 180 flaps | see figure | see figure | +0.00250 (largest of 180 points) | 0.000500 | **does not agree** |
| The same in per cent, lift above 0.1 | see figure | see figure | -0.512 % (largest of 172 points) | for information |  |
| Polar with strips, -10 to 10 degrees: lift, worst point (lift above 0.1) | see figure | see figure | -0.712 % (largest of 19 points) | 1.00 % | agrees |
| Polar with strips: lift, largest distance | see figure | see figure | +0.00410 (largest of 21 points) | for information |  |
| Polar with strips: drag, mean | see figure | see figure | 0.521 % (mean of 21 points) | 2.00 % | agrees |
| Polar with strips: pitching moment | see figure | see figure | +0.000820 (largest of 21 points) | 0.00200 | agrees |
| Polar with strips: transition, upper side | see figure | see figure | +0.000600 chord (largest of 21 points) | 0.0200 chord | agrees |
| Polar with strips: transition, lower side | see figure | see figure | -0.0203 chord (largest of 21 points) | 0.0200 chord | **does not agree** |
| Polar with free transition, -10 to 10 degrees: lift, worst point (lift above 0.1) | see figure | see figure | -8.75 % (largest of 18 points) | 1.00 % | **does not agree** |
| Polar with free transition: lift, largest distance | see figure | see figure | -0.0118 (largest of 20 points) | for information |  |
| Polar with free transition: drag, mean | see figure | see figure | 2.84 % (mean of 20 points) | 2.00 % | **does not agree** |
| Polar with free transition: pitching moment | see figure | see figure | +0.00288 (largest of 20 points) | 0.00200 | **does not agree** |
| Polar with free transition: transition, upper side | see figure | see figure | -0.0669 chord (largest of 20 points) | 0.0200 chord | **does not agree** |
| Polar with free transition: transition, lower side | see figure | see figure | -0.0722 chord (largest of 20 points) | 0.0200 chord | **does not agree** |
| Both programs on XFOIL's outline, free transition, 0 degrees: lift | 0.707 | 0.707 | +0.00424 % | for information |  |
| Both programs on our outline, free transition, 0 degrees: lift | 0.706 | 0.706 | 0 % | for information |  |
| Both programs on XFOIL's outline, strips, 0 degrees: lift | 0.605 | 0.605 | -0.00661 % | for information |  |
| Both programs on our outline, strips, 0 degrees: lift | 0.606 | 0.606 | -0.00660 % | for information |  |
<!-- end of results -->

Limits: those for the outline (0.00005 of the chord) and the lift without friction (0.0005) were written on 11 December 2026, before the first comparison of flap outlines. The polars have the common limits of this folder ([list](../../README.md)).

![Lift, drag and transition with a flap](results/flap_polars.png)

## What to keep in mind
- **The solver is not the cause.** On the same outline the two programs give the same lift and drag (last four lines of the table, 0 degrees).
- **The side that opens makes the difference.** XFOIL starts its arc at the foot of the normal from the hinge, our tool at the surface point straight above it. The places where the curvature changes differ, and a laminar boundary layer feels that. Neither outline is "right": a real flap has a gap or a seal there.
- With strips one limit is missed by a hair: at -4 degrees the lower side, still laminar up to its strip or turning just before it, differs by 0.0203 of the chord.
- So a flap's effect with free transition should be read with an uncertainty of about 0.01 in lift, whichever program is used.
- On the side that closes, the two agree to 0.00012 of the chord at worst, near the hinge of the thick NACA 65(2)-415. An older cut of ours could fold the outline there and give a wrong lift (by 0.29 in one case). It was replaced, and results made with it are not used here.
- The tool also offers two other noses for the flap. They are not compared here, because XFOIL has no counterpart.
- The new cut was reviewed independently on 11 December 2026, with XFOIL on three other sections.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables, repeated a part of the calculation with the same result.

## Repeat it
The polars, from the repository's folder, one processor core:

```
julia --project=third_party/JXfoil Validation/panel_method/xfoil_flap_outline/setup/run_polars.jl my_results
```

The 180 flaps were compared with `studies/jxfoil_flapfix_20261211/xfoil_compare.jl`, which needs your own copy of XFOIL.
