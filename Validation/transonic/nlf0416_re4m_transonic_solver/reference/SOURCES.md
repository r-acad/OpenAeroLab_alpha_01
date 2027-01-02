# Sources

**Somers, D. M.: Design and Experimental Results for a Natural-Laminar-Flow Airfoil for General Aviation Applications. NASA Technical Paper 1861, June 1981.** A report of the United States government, free at <https://ntrs.nasa.gov/citations/19810015487>.

| File | From | How |
|---|---|---|
| `polar.csv` | figure 11(d), page 56 | read from the page image on 24 December 2026; reading error 0.02 in lift, 0.0002 in drag |
| `transition.csv` | figures 9 and 10 | faired curves read from the page image on 8 December 2026; reading error 0.02 of the chord; the microphones stood 0.05 of the chord apart. The two points of the lower side below a lift of 0.6 were read from figure 9(d), page 51, on 1 January 2027 |
| `../setup/nlf0416.dat` | table I, page 18 | the printed coordinates, joined by a smooth curve through all of them |

The tests were made in Langley's low-turbulence pressure tunnel, Mach 0.10, smooth model. The report's corrections for the tunnel walls are in the values.
`polar.csv`, `transition.csv` and the section are those of [the same case with the low-speed solver](../../../low_speed/nlf0416_re4m/README.md), but for these two points. The report is not in this folder; get it at the address above.
