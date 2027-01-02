# NACA 66(mod)-312 in a narrow water tunnel: the vapour sheet at 6 degrees

**In one sentence:** the tunnel shows a sheet of 0.30 chord whose end only trembles; ours swings between 0.30 and 0.48 chord, 0.40 on average, and it lowers the lift where the tunnel's raises it, so the agreement in mean lift is chance.

## What is tested
A sheet of vapour on the upper side of a thin hydrofoil: its length, whether it stays in place, and what it does to lift and drag. This section is the best known one for that purpose.

## The reference
Tests in the cavitation tunnel of the French Naval Academy (2004): pressure at ten stations, lift and drag from a balance. Sheets up to half a chord are called "stable" in the paper, although they are unsteady: their end pulsed, 23 times a second for the sheet of 0.30 chord. Longer ones grew, broke up and shed clouds. The angle was set to 6 degrees, but the authors checked it by means of the lift and found an effective angle of 6.5 degrees for the pressure tests, from which the length comes. See [the sources](reference/SOURCES.md).

## Our calculation
| | |
|---|---|
| Solver | hydrofoil solver: water and vapour as one mixture, SST turbulence model, turbulent from the nose |
| Water | a stand-in liquid, 100 times as dense as its vapour |
| Stream | 6 degrees, Re 0.8 million, cavitation number 1.42 at the inlet (tunnel: 1.41) |
| Mesh | 384 x 64 cells between two smooth walls 1.28 chords apart |
| Run | steady down to cavitation number 1.70; below that the steady calculation does not settle, so the flow was marched in time: 100 steps for each chord time (chord over inlet speed), 20 chord times at the tunnel's point |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Length of the sheet, mean in time | 0.300 chord | 0.403 chord | +0.103 chord | 0.100 chord | **does not agree** |
| Length of the sheet, largest | 0.300 chord | 0.478 chord | +0.178 chord | 0.100 chord | **does not agree** |
| Lift, mean in time | 0.864 | 0.878 | +1.61 % | 5.00 % | agrees |
| Drag, mean in time | 0.0410 | 0.0314 | -23.5 % | 10.0 % | **does not agree** |
| What the sheet adds to the lift | 0.0730 | -0.0791 | -0.152 | for information |  |
<!-- end of results -->

Limits: the common ones of this folder ([list](../../README.md)). Before the run a length of 0.75 to 1.0 times the measured one had been expected; the largest length came out at 1.6 times.

![Length and lift](results/length.png)

![Longest and shortest sheet](results/flow.png)

## What to keep in mind
- **The angle.** We computed 6 degrees. At the tunnel's effective 6.5 degrees our sheet, already too long, would be longer still.
- **The kind of flow is wrong.** Our sheet grows and shrinks once every 10 chord times. In the tunnel that happens only at a lower cavitation number (1.25), and there with the same rhythm: 9.8 chord times. Our section behaves as if the cavitation number were lower than it is.
- **A likely cause lies in the flow without vapour.** There our suction is already too strong and our lift 21 % too high ([that case](../naca66mod312_wetted/README.md)). Stronger suction makes a longer sheet. This has not been proven.
- The mean lift agrees only because two errors cancel: too much lift without vapour, and a sheet that takes lift away (-0.08) instead of adding some (+0.07).
- The mean length misses its limit by a hair: 0.403 chord over the last 11.7 chord times, the same stretch as for lift and drag. Over the last whole cycle (9.9 chord times) it is 0.391, just inside. In the cycle before, the sheet shrank to 0.27 chord.
- In another tunnel, 2.7 chords high, the computed sheets were [too short](../clarky_cavity_length/README.md). So the error in length has no fixed sign.
- The drag is 24 % too low. The tunnel's drag is high already without vapour.
- An earlier set of runs was made at a wrong angle and is void. One steady run at cavitation number 1.62 at the outlet never settled; its row stands without values in [`results/sheet.csv`](results/sheet.csv). The tunnel's two longer stable sheets (0.4 and 0.5 chord, at 1.34 and 1.30) have not been computed.
- No mesh check.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables, compared the tunnel's values with the paper's table 2 and figures 6 and 7, traced a sample of our numbers to the raw files and worked out the mean length again. The corrections asked for were made the same day and have not been reviewed again.

## Repeat it
[`setup/run.sh`](setup/run.sh) holds the commands for the public solver; the coordinates lie beside it. The march in time takes one to two days on four processor cores. Our runs were made before the solver was published.
