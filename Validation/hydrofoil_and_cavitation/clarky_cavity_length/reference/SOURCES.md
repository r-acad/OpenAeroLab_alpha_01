# Sources

**Hasani Malekshah, E., Wroblewski, W., Majkut, M.: Benchmark experimental study on cavitating flow around Clark-Y 11.7 % hydrofoil at various angles of attack under controlled levels of dissolved air. European Journal of Mechanics B/Fluids 109 (2025) 162-169, <https://doi.org/10.1016/j.euromechflu.2024.10.007>.** Open access, licence CC BY-NC.

| File | From | How |
|---|---|---|
| `length.csv` | table 4, page 168: largest length over chord against cavitation number over angle (1/rad) | printed numbers; the cavitation number was formed by multiplying with the angle |
| `comparison.csv` | the same, only the points below 0.75 chord where we have a steady flow | |
| `../setup/clarky.dat` | the Clark-Y file of the UIUC airfoil coordinates database, downloaded on 27 November 2026 | the 0.0012-chord thick trailing edge was closed by moving each surface in proportion to the distance from the nose |

- Water tunnel of the Silesian University of Technology: chord 70 mm, test chamber 2.7 chords high, 1 chord wide and 10 chords long, the foil's nose 3.2 chords behind the inlet.
- The cavitation number is formed with the pressure and the speed at the inlet; the paper gives its uncertainty as 0.58 %. Each length is the mean of three series of pictures. Their scatter is not given.
- The paper does not say from which line of the section the angle is measured. Nothing is said about tripping the boundary layer.
- The paper itself is not in the public folder.
