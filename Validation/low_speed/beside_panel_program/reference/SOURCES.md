# Sources

All numbers in `reference/` come from this repository's own panel method, `third_party/JXfoil`, run on 1 January 2027 with [`setup/panel_method.jl`](../setup/panel_method.jl). Its boundary-layer equations are those of XFOIL (Drela, M.: XFOIL: An Analysis and Design System for Low Reynolds Number Airfoils, 1989), by default with [three published changes](../../../panel_method/largest_lift_twelve_sections/reference/SOURCES.md).

| File | How |
|---|---|
| `transition.csv` | natural transition, Ncrit 9 |
| `drag.csv` | strips at 1 % of the chord above and at 1 or 3 % below |
| `drag_at_our_lift.csv` | `drag.csv` read at our lift and at our angle, on straight lines |
| `../setup/naca0012.dat` | the formula of the section as NASA's page gives it, with a closed trailing edge |
