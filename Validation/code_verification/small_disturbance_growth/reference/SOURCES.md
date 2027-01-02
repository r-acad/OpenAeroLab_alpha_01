# Sources

There is no outside reference. The prediction comes from the settled flow itself: its equations are linearised exactly, and the small disturbances `q exp(lambda t)` that decay slowest are found (`solvers/low_speed_stability/modes.jl`).

| File | From |
|---|---|
| `prediction.csv` | the slowest mode at 16 degrees, 31 December 2026; decay and frequency converted to what the time scheme shows with its step of 0.5 chord passages |
| `predicted_curve.csv` | the same as a curve, its start fitted to each run |
| `predicted_own_march.csv` | the same mode as a curve at the times of the solver's own march, with the matrix's own decay rate (0.0930), its start fitted to that march |
| `../setup/gaw1.dat` | the GA(W)-1 section, NASA TN D-7428, as the app prepared it for the mesh |
