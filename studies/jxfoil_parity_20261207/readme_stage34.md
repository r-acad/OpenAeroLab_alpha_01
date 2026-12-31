## Flap hinge moment

XFOIL's `FMOM` (with `FNEW`, which sets the hinge): the moment and the force of the surface pressure on the part of the section behind a hinge line, about a hinge point, from a finished inviscid or viscous result.

```julia
using JXfoil
af = naca4_airfoil(12)
r = solve_coupled_case_viscal(af, 4.0; reynolds = 3e6)
h = hinge_moment(r, 0.75)                       # hinge on the line x = 0.75, at mid-thickness
h.moment, h.fx, h.fy                            # per unit span: moment in units of q c^2, force in units of q c
hinge_moment(r, 0.75; y = 0.01)                 # the hinge point given
hinge_moment(r, 0.75; yt = 0.3)                 # 30 % of the way from the lower surface to the upper

f = deflect_flap(af, 0.75, 10.0)                # with a deflected flap: solve the deflected section and
hinge_moment(solve_inviscid_case(f, 2.0), 0.75; y = flap_hinge(af, 0.75)[2])   # take the moment about the flap's own hinge
```

Notes:

- **Sign.** As in XFOIL: positive anticlockwise with the flow from the left, that is, the air raising the trailing edge. This is the opposite of the pitching moment's sign.
- **The hinge point.** `y` gives its height; without it the hinge sits at the fraction `yt` of the way from the lower surface to the upper on the hinge line (default 0.5). `flap_hinge(af, xhinge; arc, yhinge)` returns the hinge that `deflect_flap` uses with the same keywords. The result also holds the two surface points on the hinge line (`top`, `bottom`).
- **Two sums.** `rule = :xfoil` (default) is XFOIL's own sum, line by line, and gives XFOIL's numbers. It is not the integral over the flap: on each surface the panel that holds the hinge line is counted whole and its part behind the hinge line a second time, and the two cuts from the surface to the hinge point are loaded with the pressure of the neighbouring surface. `rule = :surface` is the integral over the outer surface behind the hinge line, counted once, with no pressure on the cuts. On the 14 comparison cases XFOIL's moment is 1 to 17 % larger than the surface integral where the moment is of ordinary size, and further off where the moment itself is small (difference up to 0.0008 q c^2); the x force of XFOIL's sum is mostly the pressure on the cuts. For the moment of the air load on the flap's outer surface use `rule = :surface`; for XFOIL's number use the default.
- **Mach number.** An inviscid result carries its pressures. A viscous result does not record its Mach number: pass the `mach` it was solved with (a wrong value is refused).
- **Against XFOIL.** 14 cases on three sections and on a section with a flap deflected 10 degrees either way (inviscid and viscous, with a Mach number, strips, and the hinge given by height or by fraction of thickness): moment and both forces equal XFOIL's six printed decimals on 11, and differ in the last digit or two on the other three.
- **Derivatives.** An inviscid result solved on duals gives the hinge moment and forces with their derivatives (checked against central differences to 1e-4). Viscous results are plain numbers, so the viscous hinge moment has no derivative yet.
- **Tests:** in `test/runtests.jl`.

