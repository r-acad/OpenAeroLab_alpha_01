### Point commands

XFOIL's `CADD`, `HALF`, `LINS`, the splinter check it runs after `FLAP`, and its cursor commands `ADDP`, `MOVP`, `DELP` by index:

```julia
r = refine_corners(af)                                      # CADD: a point a third of a segment before and after every corner sharper than half the largest
r = refine_corners(af; atol = 5.0, spline = :arclength, xlimits = (0.0, 0.3))   # the angle in degrees, the spline parameter, the x range
r.airfoil; r.added                                          # the new section and the number of points added
h = halve_points(af)                                        # HALF: points 1, 3, 5, ... and the last
l = scale_y_linear(af, 0.0, 1.0, 1.0, 0.5)                  # LINS: y times a factor linear in x/c (1 at the leading edge, 0.5 at the trailing edge)
q = remove_short_segments(af; stol = 0.05)                  # SCHECK: a segment shorter than stol of a neighbour becomes its midpoint; q.airfoil, q.removed
add_point(af, i, x, y); move_point(af, i, x, y); delete_point(af, i)
```

- `refine_corners` is for coordinate files with few points (Eppler and Selig sections): the added points lie on a spline through the file's points, by default with the point count as parameter, as in XFOIL.
- Against the executable on 19 cases (ten corner refinements, four y scalings, five halvings): the same number of points in every case, coordinates within 5e-7 in x and 5e-8 in y (XFOIL's seven printed digits and its single precision), 3851 of 4420 printed coordinates equal.
- `scale_y_linear` multiplies y itself, not the distance from the chord line (as XFOIL does): a section that is not on its chord line is sheared as well.
- XFOIL's `CORN` (a doubled point as a sharp corner) has no counterpart: the package drops repeated points when it reads an outline.
- Derivatives (dual numbers) pass through all of them.

