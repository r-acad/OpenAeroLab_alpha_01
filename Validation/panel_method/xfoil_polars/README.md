# Polars against the program XFOIL, free and fixed transition

**In one sentence:** when our panel method is told to use XFOIL's own equations, its lift and drag agree with XFOIL's to half a per cent or better at all 319 points where XFOIL gives an answer, and it also answers at 28 points where XFOIL stops.

## What is tested
JXfoil is this project's own version of the panel method with a boundary layer that XFOIL made known. This case asks whether the same equations are solved rightly, not whether they describe nature: that is the subject of the wind-tunnel cases in this area.

## The reference
XFOIL 6.97 by Drela and Youngren, run by us on the same coordinates. See [the sources](reference/SOURCES.md).

## Our calculation
| | |
|---|---|
| Solver | panel method JXfoil |
| Equations | **XFOIL's own, which are not the program's default.** Since 28 December 2026 the default has three published changes in its boundary layer. They are asked off with `BLModelParams(equations = :xfoil)` |
| Scan | NACA 0012, 2412, 4412, 6412; Re 1, 3 and 6 million (the last two sections: 1 and 3); -6 to 12 degrees; free transition; 190 points; 25 December 2026 |
| Tunnel cases | NACA 0012 at Re 2 to 9 million and NACA 65(2)-415 at 2.2 million, with strips at 5 % of the chord and without, -12 to 20 degrees, so through the stall; 157 points; 1 January 2027 with today's program |
| Panels, stream | 160 panels, disturbance level Ncrit 9 in both programs |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Scan: lift, worst point (lift above 0.1) | see figure | see figure | +0.116 % (largest of 169 points) | 1.00 % | agrees |
| Scan: drag, worst point | see figure | see figure | -0.448 % (largest of 183 points) | 2.00 % | agrees |
| Scan: transition, upper side | see figure | see figure | -0.00740 chord (largest of 183 points) | 0.0200 chord | agrees |
| Scan: transition, lower side | see figure | see figure | +0.00610 chord (largest of 183 points) | 0.0200 chord | agrees |
| Tunnel cases: lift, worst point (lift above 0.1) | see figure | see figure | +0.100 % (largest of 120 points) | 1.00 % | agrees |
| Tunnel cases: drag, worst point | see figure | see figure | -0.302 % (largest of 136 points) | 2.00 % | agrees |
| Tunnel cases: pitching moment | see figure | see figure | -0.000200 (largest of 136 points) | 0.00200 | agrees |
<!-- end of results -->

Limits: none was written before these runs, so the common limits of this folder apply ([list](../../README.md)).

![Lift and drag of both programs](results/polars.png)

## What to keep in mind
- **The default program gives other numbers, on purpose.** On the NACA 0012 with strips at 6 million it has 5 % more drag and 0.2 % less lift than XFOIL's equations up to 10 degrees, and a lower largest lift. Which set is nearer to measurements is shown in [the case of twelve sections](../largest_lift_twelve_sections/README.md).
- XFOIL did not converge at 7 points of the scan and at 21 of the tunnel cases. These are left out of the table. Near the stall with strips our program goes on where XFOIL stops (right picture); there is nothing to compare with there.
- This comparison has found a fault before: on 25 December 2026 one point (NACA 2412, Re 3 million, -2 degrees) had a third of the right drag, 0.0019 instead of 0.0057. The scan shown here was made after the repair.
- The scan was made two days before the new default equations came in. The tunnel cases were run with the program as it is today and agree equally well.
- XFOIL prints four decimals of the lift and five of the drag; most of the differences are of that size.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables, repeated a part of the calculation with nearly the same result (lift within 0.002, drag within 0.5 %).

## Repeat it
From the repository's folder, one processor core:

```
julia --project=third_party/JXfoil Validation/panel_method/xfoil_polars/setup/run_polars.jl my_results
```

This runs the scan with the settings in `setup/run.toml` (the original scan used a shorter script of the same kind, point by point). The commands for XFOIL are in `setup/xfoil_commands.txt`; XFOIL itself is not in the repository. The tunnel cases are run from [their](../naca0012_ladson_panel/README.md) [own folders](../naca65415_flap5_panel/README.md). The package's tests hold many more XFOIL numbers and run after every change.
