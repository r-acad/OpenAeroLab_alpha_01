# Sources

**Wentz, W. H., Jr., Seetharam, H. C. and Fiscko, K. A.: Force and Pressure Tests of the GA(W)-1 Airfoil With a 20% Aileron and Pressure Tests With a 30% Fowler Flap. NASA Contractor Report 2833, 1977.** Free at <https://ntrs.nasa.gov/citations/19770018139>.

**McGhee, R. J. and Beasley, W. D.: Low-Speed Aerodynamic Characteristics of a 17-Percent-Thick Airfoil Section Designed for General Aviation Applications. NASA Technical Note D-7428, 1973.** Free at <https://ntrs.nasa.gov/citations/19740003708>.

| File | From | How |
|---|---|---|
| `lift.csv` | CR-2833, figure 2(a) | read from the page image; reading error 0.02 in lift, 0.1 degree; nothing changed |
| `largest.csv`, `change.csv`, `effect_at_0.csv` | `lift.csv` | highest measured points and differences; straight lines between points at 0 degrees |
| `lift_second_tunnel.csv`, `largest_second_tunnel.csv` | TN D-7428, figure 14(a) (page 44 of the PDF), squares: grit, Re about 2.0 million | read by eye from the enlarged page; reading error 0.015 in lift |
| `wall_correction.csv` | TN D-7428, figure 8(a) (page 27 of the PDF): the polar at Re about 6 million, Mach 0.15, grit at 8 % of the chord, without (circles) and with (squares) the usual correction for the tunnel walls | read by machine on 1 January 2027 from the page at 400 points an inch; error about 0.01 in lift and 0.05 degrees; the same file as in [the case without an aileron](../../../low_speed/gaw1_re2m/README.md) |
| `lift_second_tunnel_corrected.csv`, `largest_second_tunnel_corrected.csv` | `lift_second_tunnel.csv` and `wall_correction.csv` | lift times 0.978, angle plus -0.074 + 0.157 times the printed lift; the uncertainty of the factor is about 0.01 |
| `../setup/gaw1.dat` | TN D-7428, table I | coordinates measured on NASA's model, smoothed by at most 0.00027 of the chord; trailing edge 0.0071 thick, kept |

Tests at Wichita: Re 2.2 million, Mach 0.13, grit at 5 % of the chord on both sides, slot closed with tape on the lower side, lift from a balance. The report does not say whether the lift was corrected for the tunnel walls; the sister report from the same tunnel (NASA CR-2443) applies the usual corrections.
Tests at NASA: Re about 2.0 million, Mach 0.15, grit at 8 % of the chord, lift from pressures at mid-span; the report says that wall corrections, about 2 % of the coefficients, were not applied, and its figure 8 (page 27 of the PDF) shows that they lower the lift.
The aileron: its nose is a circle about the hinge, radius 0.0344 of the chord, centre at 0.80 (figure 1(a) of CR-2833).
The reports are not in the public folder; get them at the addresses above.
