# Sources

**Kermeen, R. W.: Water Tunnel Tests of the NACA 66(1)-012 Hydrofoil in Noncavitating and Cavitating Flows. California Institute of Technology, Hydrodynamics Laboratory, Report 47-7, February 1956.** Free at <https://authors.library.caltech.edu/records/2bx8n-cwc33>.

| File | From | How |
|---|---|---|
| `loads.csv` | appendix, table I, tests without vapour (PDF page 18) | printed numbers, read from the page image on 1 January 2027; repeated angles are repeated measurements |
| `../setup/ordinates.csv` | table I, ordinates of the model (PDF page 4) | printed numbers. `../setup/naca66012.dat` is a cubic spline through them over the square root of the distance from the nose |

- Model: chord 3.30 inches, span 2.90 inches, stainless steel. The values are corrected by the author for the walls and for the drag of the mounting disk; the methods are in report 47-5.
- The slopes of the lift and the comparison with the wind tunnel are on the report's page 5.
- Left out of table I: the set at Re 0.893 million, because this page keeps to three speeds (its lift is nearly the same, its drag at 0 to 2 degrees lower, 0.0051 to 0.0063); the angles above 6 degrees, because the page compares attached flow; the negative angles of this symmetric section, which repeat the positive ones.
- The report also holds lift, drag and moment with vapour. They are not used here.
