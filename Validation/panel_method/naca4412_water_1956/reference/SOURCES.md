# Sources

**Kermeen, R. W.: Water Tunnel Tests of NACA 4412 and Walchner Profile 7 Hydrofoils in Noncavitating and Cavitating Flows. California Institute of Technology, Hydrodynamics Laboratory, Report 47-5, February 1956.** Free at <https://authors.library.caltech.edu/records/stmcp-dcv79>.

| File | From | How |
|---|---|---|
| `loads.csv` | table IA, tests without vapour (PDF page 77) | printed numbers, read from the page image on 1 January 2027; repeated angles are repeated measurements |
| `loads_to_stall.csv`, `largest_lift.csv` | the same table, Re 0.80 million, 0 to 20 degrees and back | printed numbers, read from the page image on 1 January 2027. The top, 1.377 at 15 degrees, was measured twice (1.376) |

- Left out of table IA, because this page keeps to three speeds: the sets at Re 0.55 million and the one at 1.49 million (eight points from -4 to 2 degrees). The drag measured at the highest speed, 0.0096 and 0.0097 at 0 degrees, lies above that at 1.31 million (0.0070 to 0.0087); our drag does not rise with the speed, so the gap would be wider there. Left out as well: angles below -2 degrees and, except for the largest lift, above 5 degrees, because this page compares attached flow at small angles.
- Model: chord 3.00 inches, span 2.90 inches, in a flat-walled working section. The values are corrected by the author for the walls, for blockage and for the drag of the mounting disk.
- `../setup/naca4412.dat` is the exact NACA 4412 with a sharp trailing edge, the same file as in the [low-speed case](../../../low_speed/naca4412_re3m/README.md).
- The report also holds lift, drag and moment with vapour. They are not used here.
