# Sources

**Wentz, W. H., Jr. and Ostowari, C.: Additional Flow Field Studies of the GA(W)-1 Airfoil With 30-Percent Chord Fowler Flap Including Slot-Gap Variations and Cove Shape Modifications. NASA Contractor Report 3687, 1983.** Free at <https://ntrs.nasa.gov/citations/19850021607>.

| File | From | How |
|---|---|---|
| `lift.csv` | figure 7(a) | read by eye from the enlarged page image on 29 December 2026; reading error 0.015 in lift, 0.1 degree |
| `velocity.csv` | figure 22(a), gap 3 %, 5.2 degrees | the same; reading error 0.02; only the points near the wall |
| `flap_separation.csv` | figure 8 (pressures), figures 12 to 14 (velocity pictures) | the report shows the flow on the flap to its end with gaps of 2 and 3 %, and separated from "about mid-flap chord" with 5 % (page 13 of the PDF). Rows `text`: 1 for the end; 0.55 for the middle, which is the middle of the band 0.4 to 0.7 written before the runs. Row `pressures`: in figure 8(b) (page 39 of the PDF), 5.2 degrees, the pressure on the flap turns flat at 0.5 |
| `gap_effect.csv` | `lift.csv` | difference of two values |
| `../setup/outlines_gap*.csv` | figure 42(a) and (d) (pages 124 and 127 of the PDF), slots from figure 5 | the printed coordinates joined by smooth curves; one point missing in the table of the hollow (0.850, 0.0182) was taken from figure 42(c) |

Tests: Reynolds number 2.2 million, Mach 0.13, grit at 5 % of the chord above and 10 % below on the main section, none on the flap, linear corrections for the tunnel walls.
The report is not in the public folder; get it at the address above.
