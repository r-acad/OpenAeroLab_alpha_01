# Sources

**ONERA OAT15A. Geometry and data are provided by ONERA.** The ownership of the geometry stays with ONERA. Use the name ONERA OAT15A. Whoever passes these files on must acknowledge ONERA and carry these same conditions (<https://www.aiaa-dpw.org/experiment.html#oat>). They are not covered by the licence of this repository.

**Jacquin, L., Molton, P., Deck, S., Maury, B., Soulevant, D.: Experimental Study of Shock Oscillation over a Transonic Supercritical Profile.** AIAA Journal, volume 47, number 9, September 2009, pages 1985 to 1994, doi 10.2514/1.30190. The paper is not in this folder.

| File | From | How |
|---|---|---|
| `pressures.csv` | the file `Cp.dat` of ONERA's data, <https://dpw.larc.nasa.gov/DPW8/ONERA_OAT15A/Experimental_Data/onera-oat15a.zip>, angles 2.50 and 3.00 | values unchanged, cut at the trailing edge into the two sides |
| `shock.csv` | computed from `pressures.csv` | the place where the upper pressure rises through the sonic value at Mach 0.73, the taps joined by straight lines. The two taps around it are 0.025 of the chord apart. Behind the shock the measured pressure rises slowly, so an error of 0.02 in the pressure coefficient moves this place by about 0.01 of the chord |
| `../setup/onera_oat15a.dat` | the section of the Drag Prediction Workshop, <https://media.githubusercontent.com/media/dpw-committee/aiaa-dpw/main/Geometry/ONERA-OAT15A-090524.zip> | scaled to chord 1, blunt trailing edge 0.5 % of the chord thick |

From the paper (page 1986): tunnel S3Ch, test section 0.78 m by 0.78 m with flexible upper and lower walls that follow the flow, chord 230 mm, span 3.4 chords, Mach number within 0.0001, a strip of grit at 7 % of the chord on both sides, 68 pressure holes. The angle is deduced from the wall adaptation. The shock begins to swing at 3.1 degrees.
