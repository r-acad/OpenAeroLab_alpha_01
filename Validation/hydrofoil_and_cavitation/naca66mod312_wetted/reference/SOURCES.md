# Sources

**Leroux, J.-B., Astolfi, J. A., Billard, J. Y.: An Experimental Study of Unsteady Partial Cavitation. Journal of Fluids Engineering 126, January 2004, 94-101, <https://doi.org/10.1115/1.1627835>.**

**Leroux, J.-B., Astolfi, J. A., Billard, J. Y.: Etude experimentale des instationnarites et des instabilites des poches de cavitation. 9es Journees de l'Hydrodynamique, Poitiers, March 2003.** Same model, tunnel and speed.

| File | From | How |
|---|---|---|
| `loads.csv` | 6 degrees: 2004 paper, table 2, row without cavity. Other angles: 2003 paper, figure 3a (page 5) | 6 degrees printed; the others read from the figure, error about 0.015 in lift at 3 to 5 degrees, 0.03 at 8 degrees, 0.002 in drag |
| `pressure.csv` | 2003 paper, figure 2b (page 4) | read from the figure, error about 0.03 |
| `../setup/naca66mod312.dat` | 2004 paper, table 1 (the same table stands in the 2003 paper) | scaled to chord 1 |

- Cavitation tunnel of the French Naval Academy, Brest: chord 150 mm, test section 192 mm square (1.28 chords), 5.33 m/s, Re 0.8 million; the foil at mid-height.
- Errors stated by the authors: lift 0.012, drag 0.002, pressure coefficient 0.03, angle 0.2 degrees.
- **The angle is not certain.** The 2004 paper says that the nominal angle was 6 degrees, and that a check by means of the lift gave an effective angle of 6.5 degrees for the pressure tests. The 2003 paper gives 6.33 degrees.
- Values only. The papers themselves are not in the public folder.
