# Clark-Y 11.7 %: a vapour cavity that breathes

**In one sentence:** marched in time, the computed cavity grows and collapses about as often as in the tunnel, if the paper's frequency is converted to the speed at the inlet (as printed, ours is 29 to 58 % higher); but it reaches only 0.44 to 0.76 of the measured largest length, and at 8 degrees the mesh decides whether it breathes at all.

## What is tested
At large angles a vapour cavity does not stand still: it grows, breaks up and grows again. We test how long it gets and how often this happens.

## The reference
A water-tunnel benchmark of 2025 from the Silesian University of Technology: largest length from high-speed pictures, main frequency from a pressure tap behind the cavity. See [the sources](reference/SOURCES.md).

## Our calculation
| | |
|---|---|
| Solver | hydrofoil solver: water and vapour as one mixture, marched in time (second order), SST turbulence model, turbulent from the nose |
| Water | a stand-in liquid, 100 times as dense as its vapour |
| Stream | 4, 8, 10 and 12 degrees at the tunnel's own cavitation numbers (1.11, 1.68, 1.98, 2.25 at the inlet; ours ended within 0.011 of them) |
| Mesh | 384 x 64 cells between two smooth walls 2.7 chords apart; at 8 degrees also 608 x 64 |
| Time | 100 steps for each chord time (chord over inlet speed); 13 to 39 chord times |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Largest length, 4 degrees | 0.650 chord | 0.496 chord | -0.154 chord | 0.100 chord | **does not agree** |
| Largest length, 8 degrees, finer mesh, still growing | 0.590 chord | 0.416 chord | -0.174 chord | 0.100 chord | **does not agree** |
| Largest length, 10 degrees | 0.640 chord | 0.385 chord | -0.255 chord | 0.100 chord | **does not agree** |
| Largest length, 12 degrees | 0.670 chord | 0.298 chord | -0.372 chord | 0.100 chord | **does not agree** |
| Frequency times chord over inlet speed, 8 degrees, finer mesh | 0.116 | 0.114 | -2.07 % | for information |  |
| Frequency times chord over inlet speed, 10 degrees | 0.123 | 0.112 | -8.93 % | for information |  |
| Frequency times chord over inlet speed, 12 degrees | 0.124 | 0.128 | +3.49 % | for information |  |
| 8 degrees, against the frequency number as printed (formed with 10.5 m/s) | 0.0880 | 0.114 | +29.4 % | for information |  |
| 10 degrees, against the frequency number as printed | 0.0860 | 0.112 | +30.7 % | for information |  |
| 12 degrees, against the frequency number as printed | 0.0810 | 0.128 | +58.3 % | for information |  |
<!-- end of results -->

Limits: the common ones of this folder ([list](../../README.md)). Before the runs, ratios of 0.27 to 0.90 had been expected, angle by angle; only 4 and 8 degrees fell inside them. The frequencies were compared for the first time on 1 January 2027, so they are for information.

![Length against time](results/length.png)

![One cycle](results/flow.png)

## What to keep in mind
- **8 degrees has not settled.** On the standard mesh the flow is steady, with a sheet of 0.35 chord. With twice the cells along the section it breathes, and after 39 chord times the swing was still growing by about 30 % a cycle. So neither value is final.
- 10 degrees: two cycles computed, 0.36 and 0.39 chord. Between them the vapour vanishes altogether. 12 degrees: three cycles, equal to the last digit. 4 degrees: no whole cycle; the length swings slowly between 0.42 and 0.50.
- **The frequency depends on a conversion.** The paper forms its number with a fixed speed of 10.5 m/s, although the speed at the inlet was lower. We convert with the inlet speed that follows from the cavitation number. Against the numbers as printed ours are 29, 31 and 58 % higher at 8, 10 and 12 degrees; converted, they lie within 9 %. So the agreement rests on a conversion of ours, made after the runs. It carries an error of 3 %, and at 12 degrees it gives 6.87 m/s, a little below the 7 to 10.2 m/s the paper states.
- In the pictures the computed cavity lifts off and thins out. It does not shed clouds as the tunnel's does above 0.75 chord. Clouds are three-dimensional, and our calculation has two dimensions.
- At 12 degrees the march stopped several times when single cells at the nose lost all their mass. It was continued each time from just before the stop, first by hand, then with a lower bound on the density and extra damping in the time step, which cure it. The third cycle was computed with both and equals the first two.
- The same shortness shows in the [steady sheets](../clarky_cavity_length/README.md). In another, narrower tunnel the computed cavity was [too long](../naca66mod312_sheet/README.md).
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables, compared the frequencies and the formula behind them with the paper and worked out the comparison again. The corrections asked for were made the same day and have not been reviewed again.

## Repeat it
[`setup/run.sh`](setup/run.sh) holds the commands for the public solver. Each run takes half a day to a day on four processor cores. Our runs were made before the solver was published.
