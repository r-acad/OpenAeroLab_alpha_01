### NACA 5-digit sections and repanelling

XFOIL's `NACA 23012` and its `PANE` / `PPAR` commands:

```julia
a = xfoil_naca5_airfoil(23012)                             # first three digits 210 ... 250 (XFOIL's five camber lines), then the thickness in percent
r = repanel_airfoil(af)                                    # 160 points placed by XFOIL's panelling on the outline of af
r = repanel_airfoil(af; npan = 200, cterat = 0.3)          # PPAR's N and T; also cvpar (P), ctrrat (R), xsref1/xsref2 (XT), xpref1/xpref2 (XB)
```

- `xfoil_naca5_airfoil` follows XFOIL, which adds the thickness along y instead of normal to the camber line; `xfoil_naca4_airfoil` (already here) is its 4-digit sibling.
- `repanel_airfoil` puts the new points on the spline through the points of `af`. Against the executable, on 18 cases (eight 5-digit sections; four loaded sections repanelled with the defaults and six with changed settings), the points lie on XFOIL's outline to 1e-7 chord and sit along it within 1e-5 chord of XFOIL's: its panelling iteration stops at 1e-3 and runs in single precision. The 4-digit generator that was already in the package shows the same on three control sections.
- Plain numbers only: the panelling iterates in Float64, so derivatives do not pass through it.

