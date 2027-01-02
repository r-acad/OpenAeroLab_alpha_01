# Sources

**Abbott, I. H., von Doenhoff, A. E. and Stivers, L. S.: Summary of Airfoil Data. NACA Report 824, 1945.** Free at <https://ntrs.nasa.gov/citations/19930090976>. Langley low-turbulence tunnels; lift from the pressures on the tunnel's floor and ceiling, drag from the wake. The report calls the stream's turbulence "only a few hundredths of 1 percent".

| File | From | How, error |
|---|---|---|
| `tr824.csv` | the section charts of the twelve sections, smooth surface | read off the charts on 28 December 2026, before any calculation: about 0.02 in lift, 0.0001 in drag |
| `seven_sections.csv` | the reports below | largest lift with its angle, free transition; 0.005 to 0.02 in lift |
| `drag_with_strips.csv` | the reports below, except NACA 0012 and DU 97-W-300 | read off the charts on 28 December 2026 without sight of any calculation: 0.003 to 0.01 in lift, 0.0001 in drag or better |

The seven sections with which the equations were chosen:

- NLF(1)-0416: Somers, D. M., NASA TP-1861, 1981, figures 11(d) and 19(b), <https://ntrs.nasa.gov/citations/19810015487>
- NACA 4412: NACA Report 824, page 141
- NACA 0012: Ladson, C. L., NASA TM 4074, 1988, tables, <https://ntrs.nasa.gov/citations/19880019495>
- S814: Somers, D. M., NREL/SR-440-6919, 1997, figures 12(c) and 13(c)
- S805: Somers, D. M., NREL/SR-440-6917, 1997, figures 15(c) and 17(c)
- NACA 63(3)-618: Alber, J. et al., Wind Energy Science 7, 2022, figures 8(a) and 8(c), pages 943 to 965
- DU 97-W-300: measurements at Delft, Re 1.5 million

The default equations are XFOIL's with three published changes:

- the equilibrium locus with A = 6.75 and B = 0.83 (XFOIL: 6.7 and 0.75) and a correction of the drag read at the wake's end: Ramanujam, G., Ozdemir, H. and Hoeijmakers, H. W. M., Improving Airfoil Drag Prediction, Journal of Aircraft 53 (6), 2016, pages 1844 to 1852, taken as the program NFoil gives them; the article itself was not at hand;
- the shear-lag function K = 4.625 - 0.975 tanh(0.8 Hk - 4.48) in place of XFOIL's constant 5.6: equation 3.7 of Turrini, M., Koodly Ravishankara, A., Fritz, E. and Boorsma, K., Slender Longer Aerodynamic Blade Enabler (SLABE) - Final Report, TNO 2025 R12861, 19 January 2026, <https://publications.tno.nl/publication/34645553/eJ5MrsFW/TNO-2025-R12861.pdf>.

The set is not the program RFOIL and was never compared with it. RFOIL's original shear-lag function is another one: equation 3.6 of the same report, from van Rooij, R. P. J. O. M., Modification of the boundary layer calculation in RFOIL for improved airfoil stall prediction, report IW-96087R, Delft University of Technology, 1996. In the tables and commands the set has the name `rfoil`, because our program's keyword has it.
