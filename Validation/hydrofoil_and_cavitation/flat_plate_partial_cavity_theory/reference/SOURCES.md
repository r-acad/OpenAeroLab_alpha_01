# Sources

**Acosta, A. J.: A note on partial cavitation of flat plate hydrofoils. California Institute of Technology, Hydrodynamics Laboratory, report E-19.9, 1955.** Free report of the institute.

| File | From | How |
|---|---|---|
| `theory.csv` | equations 9 (length) and 12 (lift) | worked out by us for 3 degrees |
| `theory_at_our_points.csv` | the same | solved for the length at the cavitation numbers of our runs |

With l the length of the sheet in chords, a the angle and s the cavitation number:

- s / (2 a) = (2 - l + 2 sqrt(1 - l)) / sqrt(l (1 - l))
- lift with the sheet over lift without = (1 + 1 / sqrt(1 - l)) / 2

We checked the formulas against a second solution of the same problem (equal to 3e-11) and against figure 3 of the report (within 2.4 %, the accuracy of the drawing). Figure 4 of the report shows a shorter formula, which departs from these at long sheets; we do not use it.

The theory holds for a plate without thickness, a sheet that starts at the sharp edge, small angles, no friction, and water without limits. It loses its meaning above a length of 0.75 chord; the author trusts it up to about half a chord.
