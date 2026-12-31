### Mixed-inverse design

XFOIL's `QDES`: a part of the outline is redesigned so that it carries a prescribed surface speed; the rest of the outline is kept.

```julia
m = mixed_inverse(af; alpha = 2.0, mach = 0.0)              # QDES: the session on the section's own nodes; m.cl, m.cm
r = mixed_speed(m)                                          # r.q the prescribed speed at the nodes (over the free-stream speed), r.q_current the present one, r.s, r.x, r.y
set_mixed_segment!(m, 20, 50)                               # MARK: the nodes between which the outline may move (the two end nodes stay)
q = copy(r.q); q[20:50] .*= 1 .+ 0.03 .* sin.(pi .* (0:30) ./ 30) .^ 2   # a new speed on the segment
set_mixed_speed!(m, q)                                      # MODI / a file
smooth_mixed_speed!(m)                                      # SMOO (slope = false: without matching the slopes at the ends, XFOIL's SLOP)
m.cpxx = true                                               # CPXX: also asks for a continuous curvature of the pressure at the two ends
new = mixed_airfoil!(m; iterations = 10)                    # EXEC: the new section (the same number of nodes); m.converged, m.history
restore_mixed_airfoil!(m)                                   # back to the section of before the last EXEC
reset_mixed_speed!(m)                                       # QSET: the prescribed speed becomes the present one
```

- A port of the mixed-inverse part of XFOIL's `xqdes.f` and of its panel influence routine with the geometry sensitivities, in double precision, with XFOIL's tolerances (a node movement of 5e-5 chord, a change of the free parameters of 5e-4). Inviscid; a Mach number acts through the Karman-Tsien correction of the speed, as in XFOIL. Plain numbers only (no derivatives through the session). The section is used on its own nodes: repanel first if they are few.
- The section does not get exactly the speed that was prescribed. Two free parameters (four with `cpxx`) are added to it so that the new part joins the kept part: a constant-plus-linear change along the segment, `m.qdof[1] * (1 - t) + m.qdof[2] * t` with t from 0 to 1 in arc length (with `cpxx` two more terms that decay from each end; with a Mach number the change is in the incompressible speed). They are zero only when the prescribed speed is consistent with the rest of the outline; in the validation cases without `cpxx` they are 0.3 to 4.5 % of the free-stream speed for local changes of 2 to 5 %: a 3 % rise asked on the upper surface of a NACA 4412 (0.037 at its peak) comes with -0.014 to -0.012 along the segment, so the section delivers 0.024 at the peak and loses 0.014 and 0.012 at the two ends, and the speed on the kept part of the outline changes by up to 0.008. Read `mixed_speed(m).q_current` after the design. The parameters are kept from one `mixed_airfoil!` to the next, as in XFOIL; `reset_mixed_speed!` clears them and `restore_mixed_airfoil!` puts back those of before the last call.
- Against the executable on 23 command sequences (four sections; upper and lower surface, near the nose, from the trailing edge, steps, smoothing with and without slope matching, the end constraints, two designs in a row, a Mach number, a coarse section): the designed nodes within 1.2e-5 chord (at most 1.3 % of what a design moves them), the free parameters within 1.8e-4; with the end constraints, or with a segment that ends within two nodes of a sharp trailing edge, within 9.3e-5 and 2.3e-3. These differences are XFOIL's single precision: its own solution leaves a residual of about 1e-6 in the equations, and that residual, put into this code, moves the answers by as much or more.
- The target segment cannot contain the stagnation point (an `ArgumentError`, as XFOIL refuses it). A segment that starts at the trailing-edge node of a section with a closed (sharp) trailing edge has no solution: XFOIL's iteration runs away there and so does this one; `mixed_airfoil!` then puts the section back and throws an `ErrorException`. Start such a segment one node in.
- The iteration converges in two to three steps where XFOIL takes two to ten (its last steps wander at single-precision level).

