# NACA 66(MOD), 9 % thick, in a water tunnel: the older cavitation solver

**In one sentence:** without vapour the drag is 29 % too low once the nose is resolved; with vapour the middle one of three sheets comes out about right, the shorter one is too long and keeps growing, and the longest collapses.

## What is tested
The older of our two cavitation solvers marches in time on the graphics card. These were its main runs against a water tunnel, from September to November 2026. They are the reason why the newer solver was written ([its page on the same model](../naca66mod_9pc_sheet/README.md)). Failures are kept here in full.

**These results cannot be repeated from raw files.** All raw runs but those of November are deleted; the numbers come from our dated notes.

## The reference
Tests of the California Institute of Technology, 1987, model with a rough nose ([sources](reference/SOURCES.md)). The report gives pressures at taps, so a sheet ends between two taps; our length must fall between them.

## Our calculation
| | |
|---|---|
| Solver | the older cavitation solver, versions of September to November 2026; 32 bit, the relation between density and pressure in 64 bit |
| Fluid | water and vapour in a stand-in liquid: density ratio 100 instead of about 43,000, liquid Mach 0.2 |
| Cavitation number | taken at the outlet |
| Tunnel | frictionless walls 5 chords apart, as in the test |
| Turbulence | SST model, turbulent from the nose |
| Mesh | 256 cells around the section, 96 to 108 away from it; cells at the wall 50 millionths of a chord in November; main settings in [`setup/settings.toml`](setup/settings.toml) |
| Run | with vapour, October and November: 12 to 24 passages of the stream |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Lift without vapour, 3 degrees, short cells at the nose | 0.531 | 0.558 | +5.09 % | 5.00 % | **does not agree** |
| Drag without vapour, 3 degrees, short cells at the nose | 0.0135 | 0.00961 | -28.8 % | 15.0 % | **does not agree** |
| Lift, cavitation number 0.994 (not settled) | 0.664 | 0.693 | +4.43 % | for information |  |
| Drag, 0.994 (not settled) | 0.0164 | 0.0142 | -13.5 % | for information |  |
| Length of the sheet in chords, 0.994 (not settled) | 0.210 | 0.286 | +0.0760 | for information |  |
| Lift, 0.842, mean of one slow swing | 0.713 | 0.696 | -2.38 % | 5.00 % | agrees |
| Drag, 0.842, mean of one slow swing | 0.0198 | 0.0171 | -13.6 % | 15.0 % | agrees |
| Length, 0.842, mean of one slow swing | 0.565 | 0.541 | -0.0240 | 0.115 | agrees |
| Lift, 0.765 (the sheet collapses) | 0.712 | 0.611 | -14.2 % | 5.00 % | **does not agree** |
| Length, 0.765 (the sheet collapses) | 0.685 | 0.500 | -0.185 | 0.125 | **does not agree** |
| Lift without vapour, six points, long cells at the nose | see figure | see figure | +10.1 % (largest of 6 points) | for information |  |
| Drag without vapour, six points, long cells at the nose | see figure | see figure | 10.5 % (mean of 6 points) | for information |  |
| Lift, 3 degrees, trailing edge 0.6 % thick | 0.531 | 0.585 | +10.2 % | for information |  |
| Drag, 3 degrees, trailing edge 0.6 % thick | 0.0135 | 0.00991 | -26.6 % | for information |  |
| Lift, 0.842, eddy viscosity reduced (tuned on this case) | 0.713 | 0.733 | +2.79 % | for information |  |
| Drag, 0.842, eddy viscosity reduced (tuned on this case) | 0.0198 | 0.0234 | +18.2 % | for information |  |
<!-- end of results -->

Limits written before the runs: lift 5 %, drag 15 %, length between the two taps (here: its distance from their middle). At 0.765 the force along the stream falls from 0.066 to 0.009 while the sheet collapses; its mean (+1.6 %) means nothing and is not judged.

![Drag, length of the sheet, lift in time](results/loads.png)

*Left: at 3 degrees the tunnel has two values, 0.0135 at Reynolds number 1.5 million and 0.0095 at 3.1 million. Our points with short cells belong to the upper one; that they lie on the lower one is chance.*

![A cloud of vapour leaves the section](results/cloud.png)

*Share of vapour (red: vapour, dark: water) in the run with reduced eddy viscosity, cavitation number 0.842. Two clouds have just left the trailing edge. There is no picture of the tunnel's flow to compare with.*

## What to keep in mind
- **The good drag of September was an accident.** With long cells at the nose, lift came within 2.6 % from 2 to 6 degrees and the drag within 11 % at five of six points (35 % too high at the sixth, where the tunnel's own value is out of line). With cells fine enough for the nose the drag at 3 degrees fell from -0.7 to -28.8 %. Only 3 degrees was repeated. The slope of the lift was 0.0945 per degree against 0.110 measured, a miss.
- The true, slightly blunt trailing edge does not help: lift 10 % too high, drag 27 % too low.
- **0.994 is not settled**: vapour was still growing at the end. Its lift and drag may not stay where they are, so its three rows are for information: lift and drag would meet their limits, the length would not.
- **0.842 swings slowly**, once in 10.4 passages. Moving the outlet further away did not stop it (11.35 passages). Read only at the largest sheet, the lift is 0.751 and the sheet 0.63 chord long; an early note called that a match.
- **The sheets do not break up by themselves.** With a known correction, which lowers the eddy viscosity in the mixture, the cavity breathes and sheds clouds. Its strength (exponent 5) was chosen on this very case: exponent 10 overshot, 3 as well. The two cases set aside to test the choice were never run. So its lift (+2.8 %) proves nothing.
- Earlier runs of 15 to 19 September were thrown out because of an error in the set-up. They are not shown.
- No run with vapour was repeated on a finer mesh. Independent reviews had checked the numbers of September and October when they were new.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables and compared the tunnel's numbers with our transcription of the report, not with the report. The raw files are deleted, so our numbers rest on dated notes. The corrections asked for were made the same day and have not been reviewed again.

## Repeat it
Not possible from the files here. The settings of the November run are in [`setup/settings.toml`](setup/settings.toml); a run took 9 to 13 hours on an NVIDIA card. For this model use the newer solver.
