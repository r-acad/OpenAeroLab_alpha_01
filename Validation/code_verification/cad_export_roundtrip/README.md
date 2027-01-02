# Sections written as CAD files and read back

**In one sentence:** the curve in a STEP or IGES file written by Airfoil Lab lies within 0.0000000000006 mm of the section's own curve on a chord of one metre, in all eight files tested.

## What is tested
A section that has been designed goes to the workshop as a CAD file. This case asks whether the file holds the very curve of the program, not a copy made of many short lines.

## The reference
The section's own curve: control points and knots as the program keeps them. See [the sources](reference/SOURCES.md).

## Our calculation
| | |
|---|---|
| Program | Airfoil Lab's export, version of 10 December 2026; the export has not changed since |
| Sections | NACA 4412 with a closed trailing edge, NACA 65(2)-415 with an open edge of 4 mm |
| Files | each as STEP and IGES, as a curve and as a body of 500 mm span |
| Reading | OpenCascade: 20,001 points on the curve in the file against the section's curve, and the other way round. One file also with a few lines of our own, without a CAD library |

## Result
<!-- results: written by tools/validation.jl, do not edit -->
| Quantity | Reference | Ours | Difference | Allowed | |
|---|---|---|---|---|---|
| Distance of the curve in the file from the section's curve, worst of 8 files | see figure | see figure | +5.56e-13 mm (largest of 8 points) | 1.00e-06 mm | agrees |
| The other way round | see figure | see figure | +3.42e-13 mm (largest of 8 points) | 1.00e-06 mm | agrees |
| One file read without a CAD library | 0 mm | 5.70e-13 mm | +5.70e-13 mm (largest of 1 points) | 1.00e-06 mm | agrees |
| Length of the curve, from its points | see figure | see figure | +6.35e-07 % (largest of 8 points) | 0.000100 % | agrees |
| Areas of the body's faces, worst | see figure | see figure | +0.0840 per cent (largest of 4 of 8 points) | 0.200 per cent | agrees |
| Volume of the body, worst | see figure | see figure | -0.0190 per cent (largest of 2 of 8 points) | 0.200 per cent | agrees |
<!-- end of results -->

Limits: written before the files were made.

![The curve and the file](results/curve.png)

## What to keep in mind
- **By the letter of the rules, the four files of the NACA 65(2)-415 missed one check at first.** OpenCascade's own function for the length of a curve gave 2043.69 mm; the right length is 2046.48 mm. With the wrong length the checking script did not recognise the curve and measured nothing. The length was then taken from points of the curve. An independent reviewer read the files with a program of their own, found them exact, and found the fault in the library's length function.
- The test is about the export. How well the curve fits the table of a NACA section is another matter: the NACA 4412 here lies within 0.23 mm of its 161 points, the NACA 65(2)-415 within 0.87 mm of its 57 points, on a metre.
- One CAD library was used. No commercial CAD program has been tried.
- Four files of a third section, which is not public, were tested in the same way and are left out.
- **Review:** on 1 January 2027 an independent reviewer read this page against its tables and read the set-up.

## Repeat it
Load a section in Airfoil Lab, open the designer, fit a curve and export it as STEP or IGES. The scripts of this test are `studies/jxfoil_battery_20261211/cad_export.jl` and `cad_roundtrip.jl`; the second needs the Julia package Gmsh, which is not part of this project. Two of the files are in `results/`, each as `.stp` and `.igs`: open them in any CAD program.
