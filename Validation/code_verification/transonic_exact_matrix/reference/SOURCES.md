# Sources

No publication. The reference is the solver's own set of flow equations: the case asks whether the matrix of derivatives belongs to them. It does not ask whether the equations are right; the other cases do.

The exact value of every difference in the result table is zero. A central difference has an error of its own: it falls with the square of the move, until the rounding of the computer (about 1e-16) divided by the move takes over. So the best agreement to be expected lies near 1e-9, at moves of about 1e-6 to 1e-7.
