# Sources

**McGhee, R. J.; Beasley, W. D.: Low-Speed Aerodynamic Characteristics of a 17-Percent-Thick Airfoil Section Designed for General Aviation Applications. NASA TN D-7428, December 1973.** Free at <https://ntrs.nasa.gov/citations/19740003708>.

**Wentz, W. H., Jr.; Seetharam, H. C.; Fiscko, K. A.: Force and Pressure Tests of the GA(W)-1 Airfoil with a 20% Aileron and Pressure Tests with a 30% Fowler Flap. NASA CR-2833, June 1977.** Free at <https://ntrs.nasa.gov/citations/19770018139>.

Both are reports of the United States government.

| File | From | How |
|---|---|---|
| `lift.csv`, tunnel `nasa` | TN D-7428, figure 14(a), squares: No. 80 grit at 8 % of the chord, Re about 2.0 million, Mach 0.15 | read by eye from the enlarged page on 30 December 2026; reading error 0.015 in lift. Values as printed, not corrected for the walls |
| `wall_correction.csv` | TN D-7428, figure 8(a), page 24: the polar at Re about 6 million, Mach 0.15, grit at 8 % of the chord, without (circles) and with (squares) the usual correction for the tunnel walls. The text says that it amounts to about 2 % of the measured coefficients and has not been applied to the data | read by machine on 1 January 2027 from the page at 400 points an inch: a ring and a square fitted to the marks; error about 0.01 in lift and 0.05 degrees |
| `lift_wall_corrected.csv`, `largest_wall_corrected.csv` | `lift.csv`, tunnel `nasa`, and `wall_correction.csv` | lift times 0.978, angle plus -0.074 + 0.157 times the printed lift; the uncertainty of the factor is about 0.01 |
| `lift.csv`, tunnel `wichita` | CR-2833, figure 2(a), aileron at 0, Re 2.2 million, Mach 0.13 | read from the page image in December 2026; reading error 0.02 in lift, 0.1 degree |
| `../setup/gaw1.dat` | TN D-7428, table I (measured on NASA's model) | smoothed by at most 0.00027 of the chord; the trailing edge, 0.0071 of the chord thick, is kept |

**Griffin and others: the stall correction.** arXiv 2610.33268, 2026, <https://arxiv.org/abs/2610.33268>. Only its constant is used here.
