### Full-inverse design

XFOIL's `MDES`: the section is mapped to a circle, the surface speed is changed, and the changed speed gives a new section.

```julia
m = full_inverse(af; alpha = 2.0)                           # MDES: the session; m.s, m.q the speed along the outline, m.cl, m.cm
q = copy(m.q); q[i1:i2] .*= 1.03                            # a new speed at the session's 257 points (m.s: 0 upper trailing edge, 1 lower)
set_inverse_speed!(m, q)                                    # MODI / READ; m.q is now the speed the mapping can give
filter_inverse_speed!(m)                                    # FILT: smooths it
symmetric_inverse_speed!(m)                                 # SYMM: removes the camber
set_inverse_te!(m; gap = (0.0, 0.004), angle = 10.0)        # TGAP dx dy, TANG degrees
set_inverse_alpha!(m; alpha = 4.0); set_inverse_alpha!(m; cl = 0.8)   # AQ, CQ (after cl = ... the session holds the lift)
inverse_speed(m; alpha = 6.0)                               # the speed of the present mapping at another incidence, session unchanged
perturb_inverse_coefficient!(m, 3, 0.01 + 0.0im)            # PERT: one mapping coefficient changed
new = inverse_airfoil!(m)                                   # EXEC: the new section, 257 points; m.q, m.cl are now its speed and lift
new = repanel_airfoil(new)                                  # before a viscous analysis (the mapping's points are sparse at the nose)
```

- A port of XFOIL's `xmdes.f` with its tolerances and iteration limits, in double precision. Incompressible, plain numbers only (no derivatives through the session).
- Against the executable on 26 command sequences (round trips, trailing-edge gap and angle, filter, symmetry, coefficient change, speed files, incidence and held lift, on four sections): the 25 designed sections within 2.7e-6 chord at all 257 points, the mapping coefficients within 8.6e-6, the printed lift of the specified speed within 2e-5, the incidence of a held lift within 2e-4 degrees.
- The designed section does not have exactly the speed that was asked: no outline in a free stream has an arbitrary surface speed, and the trailing-edge gap is restored when the section is made. In the validation cases the peak of a 4 to 5 % local change of the speed kept 90 to 93 % of its size after `set_inverse_speed!` and 70 to 81 % in the section; XFOIL does the same. Read `m.q` after `inverse_airfoil!`, change the speed again, and repeat.
- The session's speed and the panel solution (`solve_inviscid_case`) of the same section differ by about 0.002 of the free-stream speed (root mean square; lift within 0.5 %), before and after a design alike, and by more at the two trailing-edge points, where the mapping's speed is zero.
- XFOIL's mixed-inverse design (`QDES`), which changes only a part of the outline, is not here yet.

