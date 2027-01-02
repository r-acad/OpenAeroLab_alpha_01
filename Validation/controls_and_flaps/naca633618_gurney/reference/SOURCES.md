# Sources

**Alber, J., Manolesos, M., Weinzierl-Dlugosch, G., Fischer, J., Schönmeier, A., Nayeri, C. N., Paschereit, C. O., Twele, J., Fortmann, J., Melani, P. F. and Bianchini, A.: Experimental investigation of mini Gurney flaps in combination with vortex generators for improved wind turbine blade performance. Wind Energy Science 7, 943-965, 2022.** <https://doi.org/10.5194/wes-7-943-2022>. Licence: Creative Commons Attribution 4.0.

| File | From | How |
|---|---|---|
| `polars.csv` | figure 8, tripped curves; the same figure is drawn with lines and not as an image in the preprint (figure 13, <https://doi.org/10.5194/wes-2021-124>) | positions of the drawn symbols taken from the preprint's file, so the reading error is negligible; checked against table 6 |
| `without_flap.csv`, `gain.csv` | `polars.csv` | values at 0, 4 and 8 degrees on straight lines between the points, and their differences |
| `../setup/naca633618.dat` | public coordinates of the section | trailing edge opened to 0.17 % of the chord, as the paper gives it |

`allowed_cl` and `allowed_cd` in `gain.csv` are our limits, not values of the paper. They join twice the measurement's uncertainty and a share for the tunnel (6 % of the gain in lift, 11 % of the added drag).
Tests: Re 1.5 million, tripped with zigzag tape near the nose, angles already corrected for the tunnel by the authors.
