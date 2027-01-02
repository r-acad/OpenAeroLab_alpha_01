# Sources

There is no outside source. The reference is the difference of two flows of the same solver, settled again after a small change.

| File | What |
|---|---|
| `differences.csv` | the two hydrofoils: middle value of three steps, and how far the three lie apart |
| `moving_transition_differences.csv` | NACA 0012 with calculated transition: bumps of plus and minus 0.0001 chord, each flow with its own transition points |
| `small_mesh_differences.csv` | NACA 0012 on the small mesh: bumps of 0.00001 and 0.000001 chord |

A difference of two flows tests the derivative, not the flow: an error of the solver's equations would stand on both sides.
