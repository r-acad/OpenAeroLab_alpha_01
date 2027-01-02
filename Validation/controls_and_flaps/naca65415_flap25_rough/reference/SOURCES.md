# Sources

**Horton, E. A., Racisz, S. F. and Paradiso, N. J.: Investigation of Boundary-Layer Control to Improve the Lift and Drag Characteristics of the NACA 65(2)-415 Airfoil Section With Double Slotted and Plain Flaps. NACA Technical Note 2149, 1950.** Free at <https://ntrs.nasa.gov/citations/19930082766>.

| File | From | How |
|---|---|---|
| `lift.csv` | figure 14 (parts a, c, d, e), grains of 0.011 inch on the nose; circles: slot sealed, no suction | read by eye from enlarged page images; reading error 0.02 in lift, 0.5 degree at the largest lift; nothing changed |
| `largest.csv`, `change.csv` | `lift.csv` | highest measured points and differences |
| `../setup/naca65415.dat` | the printed coordinates of the section | smooth curve through them, within 0.000012 of the chord |
| `../setup/naca65415_flap*.dat` | the same section, its last quarter turned about a hinge on the lower surface at 0.75 (figure 3(a)) | the flap's nose is a circle about the hinge |

Tests: Langley two-dimensional low-turbulence pressure tunnel, Re 2.2 million. We use only the curves without suction.
The report is not in the public folder; get it at the address above.
