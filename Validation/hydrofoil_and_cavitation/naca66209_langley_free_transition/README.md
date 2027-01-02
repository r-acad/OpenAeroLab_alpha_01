# NACA 66-209 in the Langley wind tunnel: drag with predicted transition

**In one sentence:** at 4 degrees the hydrofoil solver gives 11 % more drag than the tunnel at the same lift, just outside the limit of 10 %, and 10 % more lift at the same angle, twice the limit; at 5 degrees its place of transition jumps to and fro and there is no result.

## What is tested
Drag and lift of a thin smooth section whose flow stays smooth over a good part of the chord, as on many hydrofoils. Near 4 degrees a peak of low pressure grows at the nose. The smooth flow separates there and turns turbulent within a short bubble. The solver has to find that place itself.

## The reference
The low-turbulence pressure tunnel at Langley, printed in 1945. Read from the printed curves, to about 0.0001 in drag and 0.01 in lift. The report does not give the Mach number. See [the sources](reference/SOURCES.md).

## Our calculation
| | |
|---|---|
| Solver | hydrofoil solver without vapour, Spalart-Allmaras turbulence model |
| Flow | Re 3 million, Mach 0.15, open stream |
| Transition | once turbulent from the nose; once predicted from the solver's own wall pressure: where small waves have grown by e^9, or where the smooth flow would separate, whichever comes first (here always the separation). Transition is moved half way there, and so on. From there the turbulence grows to its full strength over 0.06 chord, a setting of ours; the solver's own default is 0.02 |
| Mesh | 448 x 128 cells, outer edge 30 chords away |
| Runs | every flow settled below 2e-9 of the starting imbalance; about five hours in all with 4 threads, and 1.6 hours more for the shorter growth length |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Drag at the same lift, 4 degrees, transition predicted | 0.00797 | 0.00886 | +11.1 % | 10.0 % | **does not agree** |
| Lift at the same angle, 4 degrees, transition predicted | 0.550 | 0.603 | +9.66 % | 5.00 % | **does not agree** |
| Drag at the same lift, 4 degrees, transition predicted, turbulence growing over 0.02 chord | 0.00802 | 0.00776 | -3.23 % | for information |  |
| Lift at the same angle, 4 degrees, transition predicted, turbulence growing over 0.02 chord | 0.550 | 0.610 | +10.9 % | for information |  |
| Lift at 0 degrees, turbulent from the nose | 0.120 | 0.165 | +0.0448 | for information |  |
| Lift at 2 degrees, turbulent from the nose | 0.350 | 0.389 | +11.2 % | for information |  |
| Lift at 5 degrees, turbulent from the nose | 0.620 | 0.720 | +16.2 % | for information |  |
| Drag at the same lift, 4 degrees, turbulent from the nose | 0.00802 | 0.00958 | +19.5 % | for information |  |
| Drag at the same lift, 5 degrees, turbulent from the nose | 0.00904 | 0.0102 | +12.4 % | for information |  |
| Drag at the same lift, 2 degrees, turbulent from the nose | 0.00549 | 0.00884 | +61.0 % | for information |  |
<!-- end of results -->

Limits: the common ones ([list](../../README.md)). Before the runs we expected 6 % in drag; the lift was compared only after a reviewer asked for it. The reading error of the tunnel's points is worth about 1.5 % in drag and 2 % in lift, so the miss in drag is within it, the one in lift is not.

![Drag, and the place of transition at 5 degrees](results/drag.png)

Left: the violet point is the 4-degree flow with turbulence growing over 0.02 chord behind transition instead of 0.06; the orange points are the passes at 5 degrees, which never come to rest.

## What to keep in mind
- **5 degrees has no result.** The flow separates 0.003 chord behind the nose. Given transition there, and turbulence that grows over the next 0.06 chord, the bubble does not close in time; the pressure changes, and the rule now reads 0.06 to 0.09. Given a place further back it reads 0.003 again. In 14 passes the drag went to and fro between 0.0147 and 0.0172; the tunnel has 0.0087.
- **The 4-degree result holds such a bubble too.** The flow along the wall runs backwards from 0.006 to 0.049 chord. The tunnel's bubble is short; how long ours is follows from the 0.06 chord we set. So the drag at 4 degrees depends on that setting.
- **That setting decides at 4 degrees.** With the solver's own 0.02 chord instead of our 0.06 the place of transition comes to rest in two passes, the flow runs backwards only from 0.010 to 0.015 chord, and the drag is 3 % below the tunnel's at the same lift instead of 11 % above it. The lift stays 11 % too high at the same angle. We had expected the drag to move by less than 5 %; it moved by 12 %. The verdict stays with the setting that was fixed before the runs.
- At 5 degrees the shorter length does not help: in 14 passes the place still goes to and fro between 0.003 and 0.08 chord, and the drag between 0.0108 and 0.0165.
- **The lift is too high at every angle:** by 0.04 at 0 and 2 degrees, 10 % at 4 and, turbulent from the nose, 16 % at 5. At the tunnel's own angle of 4 degrees our drag is 15 % too high, not 11 %. Comparing at equal lift is the usual way, and the kinder one here.
- Turbulent from the nose the drag at equal lift is 12 to 20 % too high at 4 and 5 degrees, 60 % at 2 degrees, and at 0 degrees more than twice the tunnel's. Most of that is the smooth part left out; what share the turbulence model has was not tested.
- At 0 and 2 degrees transition was not predicted in this solver.
- No mesh check.
- The panel method on the same section, with more Reynolds numbers and a rough nose: [its page](../../panel_method/naca66209_langley_panel/README.md).
- **Review:** on 2 January 2027 an independent reviewer read this page, compared the tunnel's points and the section's ordinates with the printed report and worked out the percentages again. The lift, the setting of 0.06 chord and the bubble at 4 degrees were added at the reviewer's request; the new wording has not been reviewed again.

## Repeat it
From the repository's folder, about six and a half hours with 4 threads:

```
bash Validation/hydrofoil_and_cavitation/naca66209_langley_free_transition/setup/run.sh
```
