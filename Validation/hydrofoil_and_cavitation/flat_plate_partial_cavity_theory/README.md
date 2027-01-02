# A vapour sheet on a thin plate against Acosta's theory

**In one sentence:** on a section 4 % thick the computed sheet grows with falling cavitation number as the theory says, but it is 15 to 46 % too short (21 to 55 % when its length is read from the pressure), and it raises the lift by 3 % where the theory asks for 15 %.

## What is tested
For a thin flat plate there is a formula for the length of a vapour sheet and for the lift it adds. It contains no measured number and no tunnel walls. So it tests our vapour model without the doubts of a water tunnel.

## The reference
The linear theory of Acosta (1955): a plate without thickness, no friction. See [the sources](reference/SOURCES.md). It is itself an approximation: here the extra speed it gives along the sheet is 15 to 26 % above the exact one. This does not excuse our short sheets: with the exact speed the theory's sheets come out longer still, 0.16 to 0.56 chord instead of 0.10 to 0.40 (our estimate).

## Our calculation
| | |
|---|---|
| Solver | hydrofoil solver: water and vapour as one mixture, steady, Spalart-Allmaras turbulence model, turbulent from the nose |
| Section | NACA 0004, because a plate without thickness cannot be meshed here |
| Water | a stand-in liquid, 100 times as dense as its vapour |
| Vapour | formed and destroyed **ten times faster than in our other cases**; at the usual rate no state settled, see below |
| Stream | 3 degrees, Re 6 million, open water, cavitation number 1.33 down to 0.67 |
| Mesh | 448 x 128 cells, outer edge 30 chords away |
| Run | six steady states, all settled below 4e-7 of the starting imbalance |
| Length of the sheet | the stretch of the upper side above which some cell holds more than a tenth of vapour. Second reading, for information: the stretch of the wall where the pressure lies above the vapour pressure by no more than a tenth of the difference between stream and vapour pressure |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Cavitation number for the same length of sheet, sheets above 0.10 chord, worst one | see figure | see figure | -17.7 % (largest of 5 of 6 points) | 20.0 % | agrees |
| The same, length read from the pressure instead of the vapour | see figure | see figure | -24.7 % (largest of 5 of 6 points) | for information |  |
| The same, length read from the vapour, one wall cell shorter | see figure | see figure | -21.5 % (largest of 5 of 6 points) | for information |  |
| Length of the sheet, eight cavitation numbers (ours is steady at six) | see figure | see figure | 0.0561 chord (mean of 6 of 8 points) | for information |  |
| Length of the sheet, as a share of the theory's length | see figure | see figure | 27.8 % (mean of 6 of 8 points) | for information |  |
| The same, length read from the pressure | see figure | see figure | 35.3 % (mean of 6 of 8 points) | for information |  |
| Lift with the sheet over lift without, longest sheet | 1.15 | 1.03 | -10.6 % | 5.00 % | **does not agree** |
| The same, mean | see figure | see figure | 8.09 % (mean of 6 of 8 points) | 5.00 % | **does not agree** |
<!-- end of results -->

Limits: the first was written before the runs, for sheets above 0.10 chord: the cavitation number at which our sheet has a given length should lie within 20 % of the theory's. By the written measure that holds for all five (7 to 18 % below), but the shortest of them, 0.10 chord, is at the edge. Read one wall cell shorter it is 21.5 % off. Read from the pressure it is 24.7 % off; it is then 0.085 chord long and would not be judged, and the next one, 0.13 chord by the pressure, lies on the limit (20.0 %). The sheet of 0.05 chord is 26 % off. This limit is wide: for short sheets the length goes about with the square of the cavitation number, so a sheet 36 % too short still passes. In chords the lengths are for information: the list of this folder has a limit for measured lengths only, 0.10 chord, and that would not tell right from wrong here, because at cavitation number 1.33 the theory's whole sheet is 0.099 chord long. The lift is judged by the common limit ([list](../../README.md)). Before the runs half to one and a half times the theory's gain had been asked; that was missed at all three sheets long enough to judge.

![Length, lift, pressure](results/cavity.png)

![Pressure and vapour at cavitation number 0.77](results/flow.png)

## What to keep in mind
- **The length agrees only by way of the cavitation number.** In shares of the theory's length our sheet is 15 % too short at 0.34 chord and 46 % too short at 0.05 chord; by the pressure 21 and 55 %.
- **The lift is not explained.** Ours first falls below the lift without vapour and passes it only at the longest sheet. Tests on a sharp-edged section at 3 degrees, drawn in figure 4 of the same report, do not excuse this. They gain about 8 % at cavitation number 0.8 and 12 % at 0.7, close to the theory's 9 and 13 %, and fall behind it only at 0.6 (about 14 against 22 %). Ours loses 1.5 % at 0.84 and gains 2.6 % at 0.67. Friction, thickness and the round nose are missing in the theory; which of them counts we do not know.
- **Four of the ten points that were planned are missing.** At cavitation numbers 0.61 and 0.57, where the theory gives 0.50 and 0.60 chord, our calculation did not settle; their rows stand empty in [`results/cavity.csv`](results/cavity.csv). 0.548 and 0.525 were never started.
- The first choice was a section 2 % thick. It was given up before any run with vapour, because its nose was too sharp for the calculation.
- **The table shows runs with the tenfold vapour rate, so the solver as it is normally used is not tested here.** With the usual rate and the usual lower bound on the density no state settled. With that bound lowered to less than a hundredth five did, down to 0.77; there the pressure at the nose sank to a seventh of the vapour pressure, while with the tenfold rate it stayed at 0.6 of it. Their lengths were the same as those in the table within one wall cell.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables, solved the theory's equations again with a program of their own after comparing them with the report, and traced all six of our states to the raw files. The corrections asked for were made the same day and have not been reviewed again. Another reviewer had checked the set-up and the formulas before the runs, on 12 December 2026. On 2 January 2027 a third one read the corrected page and asked for the second reading of the length and for the remarks on the theory's speed and the tests. These corrections were made the same day and have not been reviewed again.

## Repeat it
[`setup/run.sh`](setup/run.sh) holds the commands for the public solver; the coordinates lie beside it. Each vapour step takes about a day on four processor cores. The part without vapour was run as written on 2 January 2027, from nothing: it gave the stored lift 0.33937, in 35 minutes. The cavities were not run again. Our runs were made before the solver was published.
