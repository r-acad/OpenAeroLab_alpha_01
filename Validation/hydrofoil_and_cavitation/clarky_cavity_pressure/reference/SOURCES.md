# Sources

**Hasani Malekshah, E., Wroblewski, W., Majkut, M.: Benchmark experimental study on cavitating flow around Clark-Y 11.7 % hydrofoil at various angles of attack under controlled levels of dissolved air. European Journal of Mechanics B/Fluids 109 (2025) 162-169, <https://doi.org/10.1016/j.euromechflu.2024.10.007>.** Open access, licence CC BY-NC.

| File | From | How |
|---|---|---|
| `pressure.csv` | table 1 (taps), table 3 (pressure coefficients, rows for cavitation number 2.2 at 8 and 10 degrees), pages 164 and 166 | printed numbers; the paper prints minus the coefficient, the sign was turned |
| `../setup/clarky.dat` | the Clark-Y file of the UIUC airfoil coordinates database, downloaded on 27 November 2026 | the 0.0012-chord thick trailing edge was closed by moving each surface in proportion to the distance from the nose |

- Water tunnel of the Silesian University of Technology: chord 70 mm, test chamber 2.7 chords high, 1 chord wide and 10 chords long, the foil's nose 3.2 chords behind the inlet.
- The pressure coefficient is formed with the pressure and the speed at the inlet.
- The paper gives no error for the pressure coefficient, no lift or drag, and does not say from which line of the section the angle is measured. Nothing is said about tripping the boundary layer.
- The paper itself is not in the public folder.
