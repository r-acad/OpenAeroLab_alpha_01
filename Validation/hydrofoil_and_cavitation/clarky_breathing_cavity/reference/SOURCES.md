# Sources

**Hasani Malekshah, E., Wroblewski, W., Majkut, M.: Benchmark experimental study on cavitating flow around Clark-Y 11.7 % hydrofoil at various angles of attack under controlled levels of dissolved air. European Journal of Mechanics B/Fluids 109 (2025) 162-169, <https://doi.org/10.1016/j.euromechflu.2024.10.007>.** Open access, licence CC BY-NC.

| File | From | How |
|---|---|---|
| `cycle.csv` | table 4 (largest length), table 5 (Strouhal number), page 168; page 165 (range of inlet pressure and speed), equation 9 (definition) | printed numbers; the cavitation number was formed by multiplying with the angle. The last two columns are ours: see below |
| `length_lines.csv` | the same lengths, doubled as a line for the figure | |
| `../setup/clarky.dat` | the Clark-Y file of the UIUC airfoil coordinates database, downloaded on 27 November 2026 | the 0.0012-chord thick trailing edge was closed by moving each surface in proportion to the distance from the nose |

- Water tunnel of the Silesian University of Technology: chord 70 mm, test chamber 2.7 chords high, 1 chord wide and 10 chords long, the foil's nose 3.2 chords behind the inlet.
- The cavitation number is formed with the pressure and the speed at the inlet. Each length is the mean of three series of pictures; the frequency is the main one in the pressure at a tap near 0.6 of the chord.
- **The paper's Strouhal number uses a fixed speed of 10.5 m/s**, while the speed at the inlet lay between 7 and 10.2 m/s. We work out the inlet speed from the cavitation number, the middle of the given range of inlet pressures (55 kPa; the range 52 to 58 gives 3 % either way), the vapour pressure of 2.065 kPa and a density of 998.57 kg/m3. At 12 degrees this gives 6.9 m/s, a little below the stated range.
- The paper does not say from which line of the section the angle is measured. Nothing is said about tripping the boundary layer.
- The paper itself is not in the public folder.
