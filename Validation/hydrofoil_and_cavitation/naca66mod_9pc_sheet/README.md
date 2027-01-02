# NACA 66(MOD) 9 % with a vapour sheet over a fifth of the chord

**In one sentence:** the end of the computed vapour sheet and the pressure along the section agree with the tunnel, the lift lies 4 % below it, and the drag is 29 % too low.

## What is tested
A short, steady sheet of vapour that starts at the nose. The calculation must find its length and thickness by itself, from the cavitation number and the shape alone.

## The reference
Tests of 1987 in the High Speed Water Tunnel of the California Institute of Technology, on a 6-inch model with a roughened nose: pressures at twelve taps, lift and drag for a falling cavitation number at 4 degrees. We use the pressures of the run at 0.994, where vapour covered about a quarter of the chord. See [the sources](reference/SOURCES.md).

## Our calculation
| | |
|---|---|
| Solver | hydrofoil solver: water and vapour as one mixture, steady, SST turbulence model, turbulent from the nose |
| Water | a stand-in liquid, 100 times as dense as its vapour (real water: about 50,000 times) |
| Stream | 4 degrees, Re 2.05 million, cavitation number 1.014 at the tunnel's inlet, 5 chords ahead |
| Mesh | 384 x 64 cells between two smooth walls 5 chords apart |
| Run | settled to 5e-9 of the starting imbalance |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| End of the sheet (taps: between 0.16 and 0.26 of the chord) | 0.210 chord | 0.217 chord | +0.00740 chord | 0.100 chord | agrees |
| Pressure coefficient, upper side | see figure | see figure | 0.0342 (mean of 12 points) | 0.0500 | agrees |
| Lift at the same cavitation number | 0.661 | 0.637 | -3.58 % | 5.00 % | agrees |
| Drag at the same cavitation number | 0.0162 | 0.0116 | -28.7 % | 10.0 % | **does not agree** |
| Pressure coefficient, worst tap | see figure | see figure | +0.0829 (largest of 12 points) | for information |  |
| Change of lift from no vapour to this sheet | 0.0310 | -0.0301 | -0.0611 | for information |  |
| Change of drag from no vapour to this sheet | 0.00170 | 0.00102 | -0.000676 | for information |  |
<!-- end of results -->

Limits: the common ones of this folder ([list](../../README.md)); none was written before this run.

![Pressure and loads](results/pressure.png)

![Computed vapour and pressure](results/flow.png)

## What to keep in mind
- **The agreement in lift is partly luck.** In the tunnel the lift rises by 0.031 from the first vapour to this sheet. In our calculation it falls by 0.030. Without vapour our lift is 5.5 % too high, with the sheet it is 4 % too low.
- **Drag is too low with and without vapour** (29 % and 28 %), so the vapour is not the cause. The tunnel's model had grains on its nose, and our solvers leave their drag out. Judged by a wind tunnel, that is enough for between half and all of the gap up to 4 degrees: see [the case without vapour](../naca66mod_9pc_wetted/README.md).
- The taps near the end of the sheet are 0.10 of the chord apart (0.16 and 0.26). The tunnel's length is therefore known only to about 0.05.
- At the last tap of the plateau the computed pressure follows the cavitation number. That is so by construction and no success of the model. The pressure rise behind the sheet is the real test: there ours is 0.006 too high at 0.26 of the chord and 0.06 too low at 0.33. The worst tap lies further back, at 0.90 of the chord, where our pressure is too high by as much as without vapour.
- Only this one sheet was computed. The tunnel also gives longer ones, at 0.91, 0.84 and 0.77; there its lift reaches 0.71 and its drag doubles. They have not been tried on this section. On the Clark-Y section our long cavities are [too short](../clarky_cavity_length/README.md).
- The report does not say where its reference pressure was taken. Ours is taken at the inlet.
- No mesh check with vapour.
- Earlier runs of ours, of November 2026, used a 12 % thick section by mistake. They are void and are not shown.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables, worked out the pressure distances again with a program of their own and traced a sample of our numbers to the raw files. The tunnel's numbers were compared with our transcription of the report, not with the report. The corrections asked for were made the same day and have not been reviewed again.

## Repeat it
[`setup/run.sh`](setup/run.sh) holds the commands for the public solver; the coordinates lie beside it. Our run was made before the solver was published. With the public version of 1 January 2027 we went on from the stored flow: lift and drag stay the same to the fifth digit ([table](results/public_version.csv)).
