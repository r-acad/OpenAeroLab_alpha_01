## Geometry tools

XFOIL's `GDES` commands that change or measure a section, and the top-level `INTE`, as functions from an airfoil to an airfoil (or to numbers). Each keeps the points it is given, their number and order, as XFOIL does with its buffer airfoil.

| XFOIL | JXfoil |
|---|---|
| `TSET`, `TFAC` | `set_thickness_camber(af; thickness, camber)`, `scale_thickness_camber(af; tfac, cfac)` |
| `HIGH` | `set_highpoints(af; xthickness, xcamber)` |
| `LERA` | `scale_le_radius(af, rfac; blend)`, `le_radius(af)` |
| `TGAP` | `set_te_gap(af, gap; blend)` |
| `UNIT`, `DERO` | `normalize_airfoil(af)`, `derotate_airfoil(af)`, `chord_angle(af)` |
| `ADEG`, `TRAN`, `SCAL` | `rotate_airfoil(af, degrees)`, `translate_airfoil(af, dx, dy)`, `scale_airfoil(af, factor; yfactor, origin)` |
| `CANG`, `BEND` | `corner_angles(af)`, `bending_properties(af)` |
| the geometry panel | `geometry_parameters(af)`, `thickness_camber(af)` |
| `INTE` | `interpolate_airfoils(af0, af1, frac)` |

```julia
using JXfoil
af = naca4_airfoil(4412)
t = thickness_camber(af)                                   # largest thickness and camber and where: t.thickness, t.xthickness, t.camber, t.xcamber
a = set_thickness_camber(af; thickness = 0.10)             # 10 % thick, camber kept
a = set_highpoints(a; xthickness = 0.35, xcamber = 0.45)   # move the positions of the largest thickness and camber
a = scale_le_radius(a, 1.5; blend = 0.2)                   # leading-edge radius times about 1.5, dying out over 0.2 chord
a = set_te_gap(a, 0.004; blend = 0.3)                      # trailing-edge gap of 0.004 chord
g = geometry_parameters(a)                                 # g.chord, g.area, g.le_radius, g.te_angle, g.thickness, g.camber, ...
b = bending_properties(a)                                  # b.area, b.ixx, b.iyy, b.j and the thin-skin values
m = interpolate_airfoils(af, naca4_airfoil(12), 0.3)       # 70 % of the first section, 30 % of the second
```

Notes:

- **Against XFOIL.** 37 cases on four sections (one with a deflected flap), single commands and chains, are compared with the executable: with XFOIL's own tolerance (`tol = 1e-5`, next note) 407 of the 425 numbers XFOIL prints are equal to its digits and the coordinates agree to 6e-7 chord in x and 2.5e-6 in y. The rest is XFOIL's single precision: run on single-precision points, the same functions give its saved y coordinates to 8e-8 (four cases checked).
- **`tol`: the default is not XFOIL's.** Thickness and camber are changed by moving each point with the point opposite it on the other surface, found by Newton's method. XFOIL stops that search at 1e-5 of the outline's length, for some points before a step and for some after one. The ten to twenty points nearest the leading edge, where the surface is steep, are left uneven by 1e-5 to 4e-5 chord from one point to the next. JXfoil's default (`tol = 1e-12`) finds the opposite point to rounding; `tol = 1e-5` on any of these functions reproduces XFOIL.
- **Two measures of thickness and camber, as in XFOIL.** `thickness_camber` measures along y at equal x from the leftmost point, on splined distributions (what `TSET` and `HIGH` print and use); `geometry_parameters` measures normal to the chord line, over the outline's points only (what XFOIL prints after every change). `set_thickness_camber` takes its factors from the first and scales by the second, so a requested camber is met to about 1 % (0.0298 for 0.03 on the NACA 4412), a requested thickness to about 1e-5. A section without camber cannot be given one this way (XFOIL asks; JXfoil refuses).
- **`set_te_gap` on a sharp edge** opens it to `gap` times the cosine of half the trailing-edge angle (0.978 `gap` for an edge of 24 degrees): XFOIL takes the direction of the gap from the two surfaces' tangents without making it a unit vector. Kept. An edge that already has a gap is set exactly.
- **`set_highpoints`** is for a section whose chord line is along x (XFOIL warns beyond one degree); `derotate_airfoil` first if it is not.
- **Derivatives.** Every function accepts dual numbers in its arguments and in the airfoil's coordinates; derivatives of coordinates, area, radius and inertias with respect to the commands' arguments agree with central differences to 1e-7 at the default tolerance.
- **Tests:** in `test/runtests.jl`.

