# Where the flow turns turbulent: four sections, panel method against tunnels

**In one sentence:** with its usual setting the panel method puts the change from laminar to turbulent flow 0.04 to 0.05 of the chord too far back on average on both sides of the NLF(1)-0416 and on the upper side of the NACA 0012, and 0.13 too far back on the lower side of the NACA 0012 (three points); the trend with lift and Reynolds number is right, but single points are up to 0.34 too far back, and on a further section up to 0.52 too far forward.

## What is tested
On a smooth surface the flow starts laminar, with little friction, and turns turbulent further back. Where this happens decides much of the drag. The program finds the place from the growth of small waves; it assumes that the flow turns when they have grown by the factor e to the power Ncrit.

## The reference
Places measured in tunnels with microphones, china clay and infrared pictures, by others. See [the sources](reference/SOURCES.md).

## Our calculation
| | |
|---|---|
| Solver | panel method JXfoil, the version in the repository on 1 January 2027 |
| Equations | the default (XFOIL's with [three published changes](../largest_lift_twelve_sections/reference/SOURCES.md)); one row with XFOIL's own. The place of transition is nearly the same with both |
| Disturbance level | Ncrit 9, the usual value for a quiet stream and the program's default |
| Panels, Mach | 160, 0 |
| When | 1 January 2027. The same comparison of 24 December 2026 was made with XFOIL's equations |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| NLF(1)-0416, upper side, mean distance | see figure | see figure | 0.0466 chord (mean of 26 points) | 0.0500 chord | agrees |
| NLF(1)-0416, lower side, mean distance | see figure | see figure | 0.0419 chord (mean of 27 points) | 0.0500 chord | agrees |
| NACA 0012, upper side, mean distance | see figure | see figure | 0.0407 chord (mean of 11 points) | 0.0500 chord | agrees |
| NACA 0012, lower side, mean distance | see figure | see figure | 0.127 chord (mean of 3 points) | 0.0500 chord | **does not agree** |
| NLF(1)-0416, upper side, worst point | see figure | see figure | +0.0991 chord (largest of 26 points) | for information |  |
| NLF(1)-0416, lower side, worst point | see figure | see figure | +0.197 chord (largest of 27 points) | for information |  |
| NACA 0012, upper side, worst point | see figure | see figure | +0.106 chord (largest of 11 points) | for information |  |
| XFOIL's equations: NLF(1)-0416, upper side, mean distance | see figure | see figure | 0.0479 chord (mean of 26 points) | for information |  |
| Ncrit 6: NLF(1)-0416, upper side, mean distance | see figure | see figure | 0.0152 chord (mean of 26 points) | for information |  |
| Ncrit 6: NACA 0012, upper side, mean distance | see figure | see figure | 0.0110 chord (mean of 11 points) | for information |  |
| Ncrit 5: NLF(1)-0416, upper side, mean distance | see figure | see figure | 0.00923 chord (mean of 26 points) | for information |  |
| Ncrit 5: NACA 0012, upper side, mean distance | see figure | see figure | 0.0279 chord (mean of 11 points) | for information |  |
| Single points, NLF(1)-0416, upper side, mean distance | see figure | see figure | 0.126 chord (mean of 15 points) | for information |  |
| Single points, NLF(1)-0416, upper side, worst point | see figure | see figure | +0.338 chord (largest of 15 points) | for information |  |
| Single points, NLF(1)-0416, lower side, mean distance | see figure | see figure | 0.0350 chord (mean of 13 points) | for information |  |
| Single points, S814, upper side, mean distance | see figure | see figure | 0.0281 chord (mean of 16 points) | for information |  |
| Single points, S814, lower side, mean distance | see figure | see figure | 0.00166 chord (mean of 8 points) | for information |  |
| Single points, S805, upper side, mean distance | see figure | see figure | 0.0260 chord (mean of 23 points) | for information |  |
| Single points, S805, lower side, mean distance | see figure | see figure | 0.0868 chord (mean of 23 points) | for information |  |
| Single points, S805, lower side, worst point | see figure | see figure | -0.519 chord (largest of 23 points) | for information |  |
<!-- end of results -->

Limits: none was written before the runs, so this folder's common limit applies, here to the mean distance.

![Place of transition](results/transition.png)

## What to keep in mind
- **The error has one direction.** On the NLF(1)-0416 and the NACA 0012 the computed place is too far back at nearly every point. So the laminar part is too long and the drag of a smooth section comes out somewhat too low.
- **The mean hides large single errors:** in the judged rows up to 0.1 on the upper sides, 0.2 on the lower side of the NLF(1)-0416 and 0.22 on that of the NACA 0012. Where the place runs along the chord within one or two degrees, a small error in lift is a large one in place.
- The lower side of the NACA 0012 misses the limit by far, with three points only.
- **Ncrit 5 and 6 fit much better, but that confirms nothing:** these values were picked with these very measurements. They say that the tunnels were not as quiet as Ncrit 9 supposes, or that the method lets the waves grow too slowly. We cannot tell which.
- **Single points, NLF(1)-0416, upper side:** the large mean error comes from negative lift, where the computed place lies up to 0.34 of the chord too far back. The curves of the first rows begin at zero lift and do not show this.
- **Single points, S805, lower side:** between a lift of -0.07 and 0.15 the measured place runs from 0.08 to 0.82 of the chord. Ours makes the same move at a lift 0.05 to 0.09 higher, so at 0.035 it lies 0.52 too far forward.
- On the S814 and S805 a laminar bubble forms. The tunnel gives the place where the flow lies down again behind it, the program the place where it turns turbulent, which comes a little earlier. Away from the quick changes the two agree within about 0.01.
- Left out: points past the largest lift and on the flat top of the lift curve, where the lift does not fix the angle.
- The number of panels was not varied.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables, compared a sample of the reference values with their source and repeated a part of the calculation with the same result. The corrections asked for were made the same day and have not been reviewed again.

## Repeat it
From the repository's folder, one processor core, about ten minutes:

```
julia --project=third_party/JXfoil Validation/panel_method/transition_position_panel/setup/run_polars.jl my_results
```

The settings are in `setup/run.toml`. The coordinates of the last two sections are read from their own cases, the [S814](../../low_speed/s814_re1_5m/README.md) and the [S805](../../low_speed/s805_re1m/README.md).
