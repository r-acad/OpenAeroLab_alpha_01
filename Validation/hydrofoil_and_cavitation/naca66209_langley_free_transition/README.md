# NACA 66-209 in the Langley wind tunnel: drag with predicted transition

**In one sentence:** at 4 degrees the hydrofoil solver gives 11 % more drag than the tunnel, just outside the limit of 10 %; at 5 degrees its place of transition jumps to and fro and there is no result.

## What is tested
Drag at a given lift of a thin smooth section whose flow stays smooth over a good part of the chord, as on many hydrofoils. Near 4 degrees a peak of low pressure grows at the nose. The smooth flow separates there and turns turbulent within a short bubble. The solver has to find that place itself.

## The reference
The low-turbulence pressure tunnel at Langley, printed in 1945. Read from the printed curve, to about 0.0001 in drag and 0.01 in lift. See [the sources](reference/SOURCES.md).

## Our calculation
| | |
|---|---|
| Solver | hydrofoil solver without vapour, Spalart-Allmaras turbulence model |
| Flow | Re 3 million, Mach 0.15, open stream |
| Transition | once turbulent from the nose; once predicted: the e^N rule with N = 9 reads the solver's own wall pressure, transition is moved half way there, and so on |
| Mesh | 448 x 128 cells, outer edge 30 chords away |
| Runs | every flow settled below 2e-9 of the starting imbalance; about five hours in all with 4 threads |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Drag at the same lift, 4 degrees, transition predicted | 0.00797 | 0.00886 | +11.1 % | 10.0 % | **does not agree** |
| Turbulent from the nose, 4 degrees | 0.00802 | 0.00958 | +19.5 % | for information |  |
| Turbulent from the nose, 5 degrees | 0.00904 | 0.0102 | +12.4 % | for information |  |
| Turbulent from the nose, 2 degrees | 0.00549 | 0.00884 | +61.0 % | for information |  |
<!-- end of results -->

Limit: the common one ([list](../../README.md)). Before the runs we expected 6 %.

![Drag, and the place of transition at 5 degrees](results/drag.png)

## What to keep in mind
- **5 degrees has no result.** The flow separates 0.003 chord behind the nose. Given transition there, the solver lets the turbulence grow over the next 0.06 chord, which is too slow to close the bubble; the pressure changes, and the rule now reads 0.06 to 0.09. Given a place further back it reads 0.003 again. In 14 passes the drag went to and fro between 0.0147 and 0.0172; the tunnel has 0.0087.
- **Use the low-speed solver for a smooth section with a pressure peak at the nose.** It can read the wall friction as well, which shows the bubble, and moves transition while the flow develops.
- Turbulent from the nose the drag is 12 to 20 % too high at 4 and 5 degrees and 60 % at 2 degrees. That is the price of leaving the smooth part out, no fault of the turbulence model.
- At 0 and 2 degrees transition was not predicted in this solver.
- No mesh check.
- The panel method on the same section, with more Reynolds numbers and a rough nose: [its page](../../panel_method/naca66209_langley_panel/README.md).
- **Review:** not yet reviewed.

## Repeat it
From the repository's folder, about five hours with 4 threads:

```
bash Validation/hydrofoil_and_cavitation/naca66209_langley_free_transition/setup/run.sh
```
