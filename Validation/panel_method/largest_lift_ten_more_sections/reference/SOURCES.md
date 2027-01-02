# Sources

**Abbott, I. H., von Doenhoff, A. E. and Stivers, L. S.: Summary of Airfoil Data. NACA Report 824, 1945.** Free at <https://ntrs.nasa.gov/citations/19930090976>. Langley low-turbulence tunnels.

**McGhee, R. J. and Beasley, W. D.: Low-Speed Aerodynamic Characteristics of a 17-Percent-Thick Airfoil Section Designed for General Aviation Applications. NASA TN D-7428, December 1973.** Free at <https://ntrs.nasa.gov/citations/19740003708>. Langley low-turbulence pressure tunnel, figure 10(a), smooth model, Mach 0.15.

Both are reports of the United States government.

| File | From | How, error |
|---|---|---|
| `measured.csv` | the section charts of Report 824, smooth surface; figure 10(a) of TN D-7428 | read off the charts by the reviewer on 1 January 2027, before any calculation on these sections: about 0.02 in lift, 0.0001 in the smallest drag. The values of TN D-7428 are as printed, without the report's correction for the tunnel walls (page 7 and figure 8). The rows "with the report's wall correction" use the reading of figure 8 in [`wall_correction.csv`](../../../low_speed/gaw1_re2m/reference/wall_correction.csv) of the low-speed case: lift times 0.978, angle higher by -0.074 + 0.157 times the printed lift, in degrees. Figure 8(a) is for about 6 million; we use the same correction at all three Reynolds numbers |
| `drag_at_lift.csv` | the same charts, points at middle and high lift | the same; 0.0003 in drag |
| `measured.csv`, DU 91-W2-250 | Timmer, W. A. and van Rooij, R. P. J. O. M., Summary of the Delft University Wind Turbine Dedicated Airfoils, Journal of Solar Energy Engineering 125 (4), 2003, pages 488 to 496 | as quoted in the documentation of the program NFoil; the article was not at hand |

The sections in `setup/`:

| Section | Coordinates |
|---|---|
| NACA 0006, 1408, 1410, 2424, 4424, 23024 | from their numbers, by the package |
| NACA 64(1)-212, 64(2)-415, 65(2)-415 | UIUC Airfoil Coordinates Database, <https://m-selig.ae.illinois.edu/ads/coord_database.html>, 51 points |
| NACA 63(3)-418 | Papi, F., Melani, P. F. and Bianchini, A., High-Reynolds Wind Turbine Airfoil Database, 2025, <https://doi.org/10.5281/zenodo.17639964>, licence CC BY 4.0, 201 points |
| GA(W)-1 | TN D-7428, table I, smoothed as in [another case](../../../low_speed/gaw1_re2m/reference/SOURCES.md); the blunt trailing edge is kept |

The default equations and their sources: [the twelve sections](../../largest_lift_twelve_sections/reference/SOURCES.md).
