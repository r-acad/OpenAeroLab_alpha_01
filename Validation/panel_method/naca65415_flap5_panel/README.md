# NACA 65(2)-415 with a plain flap of 5 degrees, panel method

**In one sentence:** with a smooth surface the panel method meets the limits written for this case, among them the lift gained by 5 degrees of flap (0.345, measured 0.316), but its drag, 14.6 % off in the root mean square, passes only because the limit here is 15 %; the common limit of this folder is 10 %. With a rough nose its drag is 14 to 17 % too low, and the gain by the flap, 0.268 against 0.244, still grows when more panels are used.

## What is tested
A small flap deflection on a laminar section: lift, angle of zero lift, drag, and the lift that the flap adds.

## The reference
NACA Technical Note 2149, tests at Langley at a Reynolds number of 2.2 million, with a smooth nose and with a rough one. Read off the figures before any calculation with this section. See [the sources](reference/SOURCES.md).

## Our calculation
| | |
|---|---|
| Solver | panel method JXfoil, the version in the repository on 1 January 2027 |
| Equations | **the default (XFOIL's with [three published changes](../largest_lift_twelve_sections/reference/SOURCES.md))**; the last rows with XFOIL's own |
| Flap | a quarter of the chord, hinge at half the thickness, cut as the program does it since 29 December 2026 |
| Surface | rough: transition forced at 5 % of the chord on both sides; smooth: free, disturbance level Ncrit 9 |
| Panels, Mach | 160, 0.15 |
| When | 1 January 2027. The same runs of 11 December 2026 used XFOIL's equations, then the default, and the older cut; the limits are those written for them |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Smooth: lift from -6 to 8 degrees, root mean square | 0 | 0.0280 | +0.0280 | 0.0400 | agrees |
| Smooth: lift from -6 to 8 degrees, worst | 0 | -0.0495 | -0.0495 | 0.0700 | agrees |
| Smooth: angle of zero lift | -6.32 degrees | -6.40 degrees | -0.0822 degrees | 0.500 degrees | agrees |
| Smooth: slope of the lift | 0.0890 | 0.0855 | -3.92 % | 7.00 % | agrees |
| Smooth: drag, root mean square | 0 per cent | 14.6 per cent | +14.6 per cent | 15.0 per cent | agrees |
| Smooth: drag, worst | 0 per cent | 23.2 per cent | +23.2 per cent | 25.0 per cent | agrees |
| Smooth: lift gained by 5 degrees of flap at 0 degrees | 0.316 | 0.345 | +0.0291 | 0.0450 | agrees |
| Rough: lift from -6 to 8 degrees, root mean square | 0 | 0.0441 | +0.0441 | 0.0400 | **does not agree** |
| Rough: lift from -6 to 8 degrees, worst | 0 | 0.0664 | +0.0664 | 0.0700 | agrees |
| Rough: angle of zero lift | -5.40 degrees | -5.65 degrees | -0.254 degrees | 0.500 degrees | agrees |
| Rough: slope of the lift | 0.100 | 0.107 | +6.71 % | 7.00 % | agrees |
| Rough: drag, root mean square | 0 per cent | 17.5 per cent | +17.5 per cent | 10.0 per cent | **does not agree** |
| Rough: drag, worst | 0 per cent | -22.4 per cent | -22.4 per cent | 20.0 per cent | **does not agree** |
| Rough: lift gained by 5 degrees of flap at 0 degrees | 0.244 | 0.268 | +0.0240 | 0.0400 | agrees |
| Rough: the same gain with 320 panels | 0.244 | 0.285 | +0.0412 | for information |  |
| Smooth, flap 0: largest lift | 1.41 | 1.36 | -3.47 % | for information |  |
| Smooth, flap 5: largest lift | 1.46 | 1.47 | +0.944 % | for information |  |
| Rough, flap 0: largest lift | 1.24 | 1.35 | +9.27 % | for information |  |
| XFOIL's equations, smooth: lift, worst | 0 | 0.0548 | +0.0548 | for information |  |
| XFOIL's equations, smooth: drag, root mean square | 0 per cent | 11.5 per cent | +11.5 per cent | for information |  |
| XFOIL's equations, rough: lift, worst | 0 | 0.119 | +0.119 | for information |  |
| XFOIL's equations, rough: drag, root mean square | 0 per cent | 23.3 per cent | +23.3 per cent | for information |  |
| XFOIL's equations, rough: lift gained by the flap | 0.244 | 0.292 | +0.0483 | for information |  |
<!-- end of results -->

Limits: written on 11 December 2026 before the first runs and kept for the repeated ones. Each row shows the worse of flap 0 and flap 5.

![Smooth surface](results/smooth.png)
![Rough surface](results/rough.png)

## What to keep in mind
- **The gain by the flap on the rough section depends on the number of panels:** 0.254 with 120, 0.268 with 160 (the default), 0.278 with 240, 0.285 with 320. With 320 it lies just outside the limit. So this limit is met by the default, not by the method. On the smooth section the gain does not change (0.344 to 0.345).
- **Rough is not the same in both.** The tunnel's model had grains of 0.28 mm over the first 8 % of the chord. They have a drag of their own and thicken the flow near the wall; our strip only fixes the place of transition. Too little drag was to be expected, and too much lift near the stall: the largest lift with the rough nose comes out 9 % too high with flap 0.
- **The smooth drag passes narrowly** (14.6 % for a limit of 15 %, worst point 23 % for 25 %), on three points for each flap angle. It would miss the folder's [common limit](../../README.md), 10 % for the mean size of the error: with flap 0 that is 12 %. The low-drag range of this section ends suddenly, and the points beside its edges decide the error.
- The smooth gain rests on two points read off a figure, 0.670 on the lift curve and 0.643 on the drag curve for the same lift. With the second the gain would be 0.29, and our value would miss.
- Small details of the flap's outline change this section's drag by up to 17 % at single angles when transition is free ([comparison of two outlines](../xfoil_flap_outline/README.md)).
- At 18 and 20 degrees with 5 degrees of flap the smooth case did not settle. These angles are marked in the table and not used.
- The December comparison of the gain was recomputed by an independent reviewer.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables, compared a sample of the reference values with their source and repeated a part of the calculation with the same result. The corrections asked for were made the same day and have not been reviewed again.

## Repeat it
From the repository's folder, one processor core, about eleven minutes:

```
julia --project=third_party/JXfoil Validation/panel_method/naca65415_flap5_panel/setup/run_polars.jl my_results
```

The settings are in `setup/run.toml`.
