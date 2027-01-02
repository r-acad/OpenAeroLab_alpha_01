# Sources

**Ladson, C. L.: Effects of Independent Variation of Mach and Reynolds Numbers on the Low-Speed Aerodynamic Characteristics of the NACA 0012 Airfoil Section. NASA Technical Memorandum 4074, October 1988.** A report of the United States government, free at <https://ntrs.nasa.gov/citations/19880019495>. Langley low-turbulence pressure tunnel; lift and moment from surface pressures, drag from the wake.

| File | From | How |
|---|---|---|
| `ladson.csv`, Re 6 million, strips | NASA's Turbulence Modeling Resource, <https://tmbwg.github.io/turbmodels/NACA0012_validation/CLCD_Ladson_expdata.dat>: the report's tables with grit No. 80, 120 and 180 at 5 % of the chord | numbers unchanged |
| `ladson.csv`, Re 2 and 3.99 million, strips | the report's table IX (grit No. 80, page 19) | copied from the page images on 9 October 2026; the rows from the stall on, 16.02 and 16.15 degrees upward, on 1 January 2027 |
| `ladson.csv`, Re 3.95 million, strips of finer grit | the report's table XI (grit No. 120, page 21) | copied from the page image on 1 January 2027 |
| `ladson.csv`, Re 2 million, free transition, and `ladson_free_rows.csv` | the report's table I (pages 6 and 7) | copied from the page images; the last row, without a drag value, on 1 January 2027 |
| `ladson_moment.csv` | tables I, IX, XI and XIII, the rows near 10 degrees | copied from the page images on 1 October 2026 |

The report corrects its values for the tunnel walls (about 2 %, page 3). It says (page 2) that the turbulence of the stream was not known at the time and had probably risen. Between the three grits the largest lift differs by 1.4 %.

Not used: table I at 4, 6 and 9 million except the rows near 0 and 10 degrees; tables IX, XI and XIII at 9 and 12 million; the tables for other Mach numbers (II to VI, VIII, X, XII, XIV); and table VII, where the grit was wrapped around the whole nose: there the largest lift at 2 and 4 million is only 1.16 and 1.21, and the report puts a loss of about 25 % down to that kind of roughness.
