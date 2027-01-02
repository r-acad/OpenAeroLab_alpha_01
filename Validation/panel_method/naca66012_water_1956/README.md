# NACA 66(1)-012 in a water tunnel at Re 1.2 to 1.65 million, without vapour, panel method

**In one sentence:** the panel method does not agree with this tunnel: its lift is 17 to 20 % higher and its drag mostly lower; the report itself finds the tunnel's lift 20 % below that of a wind tunnel at a higher Reynolds number.

## What is tested
Lift and drag of a symmetric section of the 66 series in water before any vapour appears, as on the [NACA 4412](../naca4412_water_1956/README.md) in the same tunnel.

## The reference
Tests of 1956 in the High Speed Water Tunnel of the California Institute of Technology: a smooth steel model of 3.3 inches chord and 2.9 inches width between two walls, on a force balance. See [the sources](reference/SOURCES.md).

## Our calculation
| | |
|---|---|
| Solver | panel method JXfoil with its default equations, the version in the repository on 1 January 2027 |
| Transition | predicted; disturbance level Ncrit 9 (a quiet stream), and for information 3 (a turbulent one), because the tunnel's level is not known to us |
| Panels, stream | 160 panels, Mach 0, no tunnel walls |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Lift at the same angle, Re 1.185 million | see figure | see figure | 18.6 % (mean of 7 points) | 5.00 % | **does not agree** |
| Drag at the same lift, Re 1.185 million | see figure | see figure | 13.4 % (mean of 10 points) | 10.0 % | **does not agree** |
| Lift at the same angle, Re 1.425 million | see figure | see figure | 16.6 % (mean of 7 points) | 5.00 % | **does not agree** |
| Drag at the same lift, Re 1.425 million | see figure | see figure | 15.0 % (mean of 10 points) | 10.0 % | **does not agree** |
| Lift at the same angle, Re 1.65 million | see figure | see figure | 19.8 % (mean of 5 points) | 5.00 % | **does not agree** |
| Drag at the same lift, Re 1.65 million | see figure | see figure | 25.6 % (mean of 6 points) | 10.0 % | **does not agree** |
| Lift at the same angle, Re 1.185 million, turbulent stream (Ncrit 3) | see figure | see figure | 16.9 % (mean of 7 points) | for information |  |
| Drag at the same lift, Re 1.185 million, turbulent stream (Ncrit 3) | see figure | see figure | 15.5 % (mean of 10 points) | for information |  |
| Lift at the same angle, Re 1.425 million, turbulent stream (Ncrit 3) | see figure | see figure | 13.8 % (mean of 7 points) | for information |  |
| Drag at the same lift, Re 1.425 million, turbulent stream (Ncrit 3) | see figure | see figure | 14.4 % (mean of 10 points) | for information |  |
| Lift at the same angle, Re 1.65 million, turbulent stream (Ncrit 3) | see figure | see figure | 14.0 % (mean of 5 points) | for information |  |
| Drag at the same lift, Re 1.65 million, turbulent stream (Ncrit 3) | see figure | see figure | 18.4 % (mean of 6 points) | for information |  |
<!-- end of results -->

Limits: the common ones of this folder ([list](../../README.md)).

![Lift and drag at Re 1.425 million](results/loads.png)

## What to keep in mind
- **Lift.** The report gives a slope of 0.084 per degree at Re 1.18 million and 0.105 for the Langley wind tunnel at 3 million. Its author puts the difference down to the Reynolds number, after a similar section (0.099 at 1 million, 0.110 at 3 million). That explains half of it at most. The rest may be the side walls, less than one chord apart.
- The measured lift has a kink: from 2 to 3 degrees it rises only two thirds as much as from 1 to 2, at all three speeds, and the drag jumps there. Ours with a quiet stream shows both at the same place: it is where the long laminar flow on the upper side ends. So the shape of the curves is right; the level of the lift is not.
- **Drag.** The report finds a slight rise with the Reynolds number and reads it as transition moving forward. Two points at 5 degrees and Re 1.185 million differ by 25 %.
- With a turbulent stream (Ncrit 3) the end of the laminar flow moves to a smaller angle than measured; the lift error stays.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables, compared a sample of the reference values with their source and repeated the calculation with the same result. The corrections asked for were made the same day and have not been reviewed again.

## Repeat it
From the repository's folder, one processor core, about four minutes:

```
julia --project=third_party/JXfoil Validation/panel_method/naca66012_water_1956/setup/run_polars.jl my_results
```

The settings are in `setup/run.toml`.
