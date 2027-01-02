# Sources

**Horton, E. A., Racisz, S. F. and Paradiso, N. J.: Investigation of Boundary-Layer Control to Improve the Lift and Drag Characteristics of the NACA 65(2)-415 Airfoil Section with Double Slotted and Plain Flaps. NACA Technical Note 2149, August 1950.** A report of the United States government, free at <https://ntrs.nasa.gov/citations/19930082766>. Langley low-turbulence tunnel.

| File | From | How |
|---|---|---|
| `tn2149_lift.csv` | figures 13(a), 13(b) (smooth, flap 0 and 5 degrees), 14(a), 14(b) (rough), the circles: slots closed, no suction | read off the page images by eye on 11 December 2026, before any calculation with this section; 0.02 in lift, 0.25 degrees |
| `tn2149_drag.csv` | the drag polars of the same figures | 0.02 in lift, 0.0004 in drag |
| `../setup/naca652415.dat` | the report's table of coordinates | as printed |

Rough means grains of 0.28 mm glued over the first 8 % of the chord on both sides, covering 5 to 10 % of that area. The flap is a quarter of the chord long (figure 3 of the report; its summary says 0.30).

A second reading of the same figures, made a day earlier by someone else, differs by up to 0.007 in the lift at 0 degrees.
