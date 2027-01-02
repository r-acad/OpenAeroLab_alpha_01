# Sources

Both programs and the section are ours. Nothing here comes from a measurement.

| File | From | How |
|---|---|---|
| `conditions.csv` | low-speed solver (`solvers/pbcav_s1030`), version of 31 December 2026, Fine mesh, three angles a condition | lowest pressure of each stretch of the wall, a parabola through the three angles, read at the required lift and 0.25 degrees to either side |
| `pressure_3.csv` | the same, condition 3, middle angle | wall pressure of every cell up to 0.995 chord |
| `limit_3.csv` | the cavitation number of condition 3, 0.33, with the opposite sign | for the figure |
| `../setup/condition_1.dat` to `condition_6.dat` | the section's exact curve with the flap at each condition, chord 1 | the outlines both solvers used |

The lifts, speeds and depth of the six conditions are those published for an AC75 yacht: Ng, Yildirim, Youngren, Lamkin, Jonsson and others: Design optimization of America's Cup AC75 hydrofoil sections with flaps. Journal of Sailing Technology 10(1), 2025, 50-73. They were published for other chords; the Reynolds numbers here are for a chord of 0.5 m.
