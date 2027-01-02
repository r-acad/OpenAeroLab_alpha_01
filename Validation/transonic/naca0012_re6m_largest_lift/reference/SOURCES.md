# Sources

**Ladson, C. L.: Effects of Independent Variation of Mach and Reynolds Numbers on the Low-Speed Aerodynamic Characteristics of the NACA 0012 Airfoil Section. NASA Technical Memorandum 4074, October 1988.** A report of the United States government, free at <https://ntrs.nasa.gov/citations/19880019495>.

| File | From | How |
|---|---|---|
| `polar.csv` | NASA's Turbulence Modeling Resource, <https://tmbwg.github.io/turbmodels/NACA0012_validation/CLCD_Ladson_expdata.dat>: the report's tables for Re 6 million, transition fixed with No. 80, 120 and 180 grit | numbers unchanged |
| `largest.csv` | computed from `polar.csv` | the highest lift measured with each grit and its angle; the mean of the three. The angles were about one degree apart, so the true peak may lie a little higher |
| `ten_degrees.csv`, lift and drag | computed from `polar.csv` | straight line between the two measured angles next to 10 degrees |
| `ten_degrees.csv`, moment | the report's tables IX, XI and XIII (printed pages 19, 21 and 23), rows at 10.12, 10.10 and 10.18 degrees | read from the page images on 1 October 2026 |
| `../setup/naca0012_sharp.dat` | formula of the NACA 0012 with closed trailing edge on <https://tmbwg.github.io/turbmodels/naca0012_val.html> | computed at 1,201 points |

The report corrects its values for the tunnel walls (about 2 %, page 3). The scatter between the three grits is 1.4 % in the largest lift and 4 % in the drag at 10 degrees.
